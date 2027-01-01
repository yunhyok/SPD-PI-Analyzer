"""Parallel rail extraction, frequency projection and multiport AC solves."""

from __future__ import annotations

from collections import defaultdict
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from contextlib import ExitStack
from dataclasses import replace
from time import perf_counter

import numpy as np
import psutil
import shapely as sh
from scipy import sparse
from scipy.sparse.linalg import splu
from threadpoolctl import threadpool_limits

from . import ground, reference
from .adapt import MODES
from .cuda import MAX_N, Cuda, CudaError
from .fields import coupling
from .geometry import plan
from .mesh import spacing
from .reduce import coefficients, prepare

# Taps up to which the coupling between planes is solved as a dense system. It does not follow the device.
DENSE = 256


def _cpu(a, b):
    try:
        x = np.linalg.solve(a, b)
    except np.linalg.LinAlgError as exc:
        raise ValueError("특이 행렬 · 포트 및 소자 연결을 확인하세요.") from exc
    if not np.isfinite(x).all():
        raise ValueError("주파수 해석 중 유한하지 않은 값이 발생했습니다.")
    return x


def _share(n):
    """Systems of order n that one thread assembles and factorizes at a time, 64 MiB at most.

    It depends on n alone. The same systems then share a product whatever the thread count,
    so that the rounding of a result does not depend on it.
    """
    return max(1, min((64 * 1024**2) // (16 * n * n), 1024, max(8, 2**26 // n**3)))


def _matrices(coefficients, stamps):
    """Complex system matrices from the real stamps, without a complex copy of the stamps."""
    flat = stamps.reshape(len(stamps), -1)
    a = np.empty((len(coefficients), flat.shape[1]), complex)
    a.real = coefficients.real @ flat
    a.imag = coefficients.imag @ flat
    return a.reshape(len(a), *stamps.shape[1:])


class Engine:
    def __init__(self, stack, backend, workers, warnings, check=None):
        self.gpu = None
        self.device = "CPU"
        self.warnings = warnings
        self.count = self.gpu_count = 0
        self.threads = workers
        self.check = check
        self.pool = stack.enter_context(ThreadPoolExecutor(workers))
        # Part of the systems that goes to the device, by the binary size of their order. The threads
        # solve the rest at the same time. A device that was asked for takes all it can hold.
        self.split = defaultdict(lambda: 1.0 if backend == "cuda" else 0.5)
        if backend != "cpu":
            try:
                self.gpu = stack.enter_context(Cuda())
                self.device = self.gpu.name
            except (CudaError, OSError) as exc:
                if backend == "cuda":
                    raise ValueError(f"CUDA를 시작할 수 없습니다 · {exc}") from exc
                self.warnings.append(f"자동 선택 · CPU 사용 · {exc}")

    def solve(self, a, b, reduced=None, left=None):
        """X of AX=B per frequency, or `left` X. With `reduced`, A is its stamps weighted by `a`."""
        n, k = b.shape[-2:]
        count, size = len(a), n.bit_length()
        self.count += count
        x = np.empty((count, n if left is None else len(left), k), complex)
        began = perf_counter()

        def host(first, stop):
            """The threads solve these systems, a share at a time, as many at once as fit in memory."""
            share = _share(n)
            starts = range(first, stop, share)
            queue = iter(starts)

            def work():
                for i in queue:
                    if self.check:
                        self.check()
                    s = slice(i, min(i + share, stop))
                    if reduced is None:
                        y = _cpu(a[s], b[s])
                    else:
                        y = _cpu(_matrices(a[s], reduced), np.broadcast_to(b, (s.stop - i, n, k)))
                    x[s] = y if left is None else left @ y
                return perf_counter() - began

            workers = min(len(starts), _batch(n, self.threads) // share)
            return [self.pool.submit(work) for _ in range(workers)]

        cut = round(count * self.split[size]) if self.gpu and max(k, n) <= MAX_N else 0
        tasks = host(cut, count)
        spent = 0.0
        if cut:
            try:
                if reduced is None:
                    y = self.gpu.solve(a[:cut], b[:cut])
                else:
                    y = self.gpu.solve_reduced(a[:cut], reduced, b, self.check)
                x[:cut] = y if left is None else left @ y
                self.gpu_count += cut
                spent = perf_counter() - began
            except CudaError as exc:
                self.warnings.append(f"CUDA 계산 검증 실패 · 해당 구간 CPU 재계산 · {exc}")
                tasks += host(0, cut)
        ended = [task.result() for task in tasks]
        if spent and ended:
            # Next time the device and the threads shall need the same time.
            device, threads = cut / spent, (count - cut) / max(ended)
            self.split[size] = device / (device + threads)
        return x


def _batch(n, threads):
    """Systems of order n per CPU batch: a share for every thread, within a quarter of free memory."""
    share = _share(n)
    # A system in flight is its matrix, the real product it is built from and a LAPACK copy.
    room = int(psutil.virtual_memory().available * 0.25) // (40 * n * n * share)
    return share * max(1, min(threads, room))


def _blocks(count, step):
    for i in range(0, count, step):
        yield slice(i, min(i + step, count))


def _response(engine, system, check):
    drive = system.drive
    n, k = drive.shape
    z = np.empty((len(system.coefficients), k, k), complex)
    if engine.gpu and max(n, k) <= MAX_N:
        # The device assembles the matrices itself. Only its solutions take host memory. A block with
        # one solution that fails its check is computed again on the CPU, so it has at most 1,024.
        step = max(1, min(1024, int(psutil.virtual_memory().available * 0.25) // (16 * n * k)))
    else:
        step = _batch(n, engine.threads)
    for block in _blocks(len(z), step):
        check()
        z[block] = engine.solve(system.coefficients[block], drive, system.stamps, drive.T)
    return z


def _couple(tt, tp, row, col, values, engine):
    """Inter-plane electric and magnetic coupling currents, and their part of the system."""
    rows, cols, blocks = tt
    nt = tp.shape[1]
    if not nt:
        return tp, 0.0
    if nt <= DENSE:
        shape = (len(tp), nt, nt)
        y = np.zeros(shape, complex)
        y[:, row, col] = y[:, col, row] = values
        ztt = np.zeros(shape, complex)
        ztt[:, rows, cols] = blocks
        x = engine.solve(np.eye(nt) - y @ ztt, y @ tp)
        return x, tp.transpose(0, 2, 1) @ x
    eye = sparse.eye(nt, format="csc")

    def close(k):
        y = sparse.csr_matrix((values[k], (row, col)), shape=(nt, nt))
        y = y + y.T
        ztt = sparse.csc_matrix((blocks[k], (rows, cols)), shape=(nt, nt))
        try:
            x = splu((eye - y @ ztt).tocsc()).solve(y @ tp[k])
        except RuntimeError as exc:
            raise ValueError("층간 결합 행렬 확인 필요") from exc
        return x, tp[k].T @ x

    engine.count += len(tp)
    x, part = zip(*engine.pool.map(close, range(len(tp))))
    return np.stack(x), np.stack(part)


def _interface(local, pairs, modes, nports, hz, engine, update, ground, sinks=None):
    """Close power-plane modes, then eliminate the shared GND voltage unknowns.

    `sinks` takes the currents that every port drives into the contacts of the GND network.
    """
    taps = {t: i for i, t in enumerate(t for _, names, _, _ in local for t in names)}
    nt = len(taps)
    ng = ground.drive.shape[1] if ground is not None else 0
    row, col, values = coupling(modes, pairs, taps, hz)
    rr, cc, tt, systems = [], [], [], []
    first = 0
    for ports, names, response, shunts in local:
        p = np.asarray(ports)
        t = np.array([taps[x] for x in names], int)
        end = len(p) + len(t)
        if len(t):
            rr.extend(np.repeat(t, len(t)))
            cc.extend(np.tile(t, len(t)))
            tt.append(response[:, len(p) : end, len(p) : end].reshape(len(hz), -1))
        systems.append((p, t, response, slice(first, first + len(shunts))))
        first += len(shunts)
    tt = np.hstack(tt) if tt else np.empty((len(hz), 0))
    rr, cc = np.array(rr, int), np.array(cc, int)
    z = np.empty((len(hz), nports, nports), complex)
    size = nports + ng
    step = max(
        1, min(128, (128 * 1024**2) // (16 * (size * size + nt * (size + (nt if nt <= DENSE else 0)))))
    )

    def fill(first, out, tp):
        """Currents of the frequencies from `first` on, as many as `out` and `tp` hold."""
        part = slice(first, first + len(out))
        if ng:
            # N is the physical current sink at the port's negative terminal.
            out[:, nports:, :nports] = -ground.drive[:nports].T
            out[:, nports:, nports:] = -_matrices(ground.coefficients[part], ground.stamps)
        for p, t, response, span in systems:
            r = response[part]
            n = len(p)
            m = n + len(t)
            out[:, p[:, None], p] = r[:, :n, :n]
            tp[:, t[:, None], p] = r[:, n:m, :n]
            if not ng or span.start == span.stop:
                continue
            h = ground.drive[nports + span.start : nports + span.stop]
            y = ground.shunts[part, span]
            by = y[:, :, None] * h
            mapped = r[:, :, m:] @ by
            out[:, nports:, p] += mapped[:, :n].transpose(0, 2, 1)
            tp[:, t, nports:] = mapped[:, n:m]
            out[:, nports:, nports:] += by.transpose(0, 2, 1) @ (mapped[:, m:] - h)

    for start in range(0, len(hz), step):
        stop = min(len(hz), start + step)
        update(86 + int(9 * start / len(hz)), f"전원면·GND 연립 풀이 · {stop}/{len(hz)}")
        block = slice(start, stop)
        out = np.zeros((stop - start, size, size), complex)
        tp = np.zeros((stop - start, nt, size), complex)
        shares = list(_blocks(stop - start, _share(size)))
        firsts = [start + s.start for s in shares]
        list(engine.pool.map(fill, firsts, [out[s] for s in shares], [tp[s] for s in shares]))
        x, part = _couple((rr, cc, tt[block]), tp, row, col, values[block], engine)
        out += part
        z[block] = out[:, :nports, :nports]
        if ng:
            current = out[:, nports:, :nports]
            v = engine.solve(-out[:, nports:, nports:], current)
            z[block] += current.transpose(0, 2, 1) @ v
        if sinks is None:
            continue
        sinks[block, :nports] = -np.eye(nports)
        tap = x[:, :, :nports] + x[:, :, nports:] @ v
        for p, t, response, span in systems:
            r = response[block]
            n = len(p)
            m = n + len(t)
            y = ground.shunts[block, span, None]
            lift = y * (ground.drive[nports + span.start : nports + span.stop] @ v)
            rise = r[:, m:, n:m] @ tap[:, t] + r[:, m:, m:] @ lift
            rise[:, :, p] += r[:, m:, :n]
            sinks[block, nports + span.start : nports + span.stop] = y * rise - lift
    return z


def _assemble(local, pairs, modes, nports, hz, z0, engine, update, ground=None):
    z = _interface(local, pairs, modes, nports, hz, engine, update, ground)
    s = np.empty_like(z)
    eye = np.eye(nports) * z0
    for block in _blocks(len(hz), _batch(nports, engine.threads)):
        update(95 + int(4 * block.start / len(hz)), f"S 변환 · {block.stop}/{len(hz)}")
        z[block] = 0.5 * (z[block] + z[block].transpose(0, 2, 1))
        s[block] = engine.solve(z[block] + eye, z[block] - eye)
    if not np.isfinite(s).all() or not np.isfinite(z).all():
        raise ValueError("해석 결과가 유한하지 않습니다. 도체 및 포트 연결을 확인하세요.")
    return z, s


def _settle(network, local, hz, models, rails, pairs, modes, n, engine, update, check):
    """Reduce the GND network, and extend the model until the port impedance no longer moves with it.

    Its two metrics miss the resonances between GND planes, and a return pattern that they leave out
    can matter to a port. Exact voltages of the port currents at one frequency settle both there.
    """
    model = reference.reduce_network(network, local, hz, models, check, engine.pool)
    if not len(model.drive.T):
        return model
    # Half of the places by ratio and half by distance, however coarse or dense the sweep is.
    watch = np.unique(np.r_[np.geomspace(hz[0], hz[-1], 50), np.linspace(hz[0], hz[-1], 50)])
    tones, watched = rails(watch)
    shunts, coeff = reference.tables(network, [b for *_, items in local for b in items], watch, tones)

    def response(part, sinks=None):
        return _interface(
            [(ports, names, z[part], items) for ports, names, z, items in watched],
            pairs,
            modes,
            n,
            watch[part],
            engine,
            lambda *_: check(),
            replace(model, shunts=shunts[part], coefficients=coeff[part]),
            sinks,
        )

    before = response(slice(None))
    k = abs(watch - watch[[0, -1]].mean()).argmin()
    change = np.inf
    for step in range(reference.ADDED):
        # The added fields stay within a quarter of the free memory.
        if 64 * network.size * n > psutil.virtual_memory().available:
            break
        sinks = np.empty((1, len(model.drive), n), complex)
        response(slice(k, k + 1), sinks)
        known = model
        model = reference.extend(network, known, coeff[k], sinks[0], check, engine.pool)
        if model is known:
            break
        after = response(slice(None))
        scale = np.sqrt(abs(np.einsum("fii->fi", after)))
        bound = scale[:, :, None] * scale[:, None, :]
        moved = np.divide(abs(after - before), bound, out=np.zeros(bound.shape), where=bound > 0)
        moved = moved.max(axis=(1, 2))
        # At the newest place this is the exact error of the model before.
        change = moved.max()
        update(min(85, 76 + step), f"GND 축소 모델 보강 {step + 1}회 · 임피던스 변화 {100 * change:.2f}%")
        # shortcut: a model of more than 1536 unknowns grows no further, for the time and the memory
        # it takes (128 ports with 458 capacitors need 1,250); revisit when a real board gets there
        if change < reference.SETTLED or len(model.drive.T) > 1536:
            break
        before = after
        # The new fields explain what moved next to them. Go where they do not.
        moved[max(0, k - 2) : k + 3] = 0.0
        k = moved.argmax()
    if change >= reference.SETTLED:
        network.warnings.add(
            "GND 축소 모델 미수렴 · 평면 공진이 많은 대역의 오차 가능 · 주파수 범위 분할 또는 가용 메모리 확보 권장"
        )
    return replace(model, trial=())


def _narrow(z):
    """Sweep indices of self-impedance maxima with a neighbour more than 5 % below them.

    Between samples this close, a single resonance peaks less than 1 % above the reading.
    """
    mag = abs(np.diagonal(z, axis1=1, axis2=2))
    top = (mag[1:-1] > mag[:-2]) & (mag[1:-1] >= mag[2:])
    return 1 + np.flatnonzero((top & (np.minimum(mag[:-2], mag[2:]) < 0.95 * mag[1:-1])).any(axis=1))


# Expected mesh vertices of all rails below which no worker process is started.
# shortcut: below it workers saved one to two of five to ten seconds on four cores under Linux, measure
# what it takes to start one under Windows before lowering this
SMALL = 30000


def _expected(job, max_hz):
    """Mesh vertices and drives of a rail group, from its shapes before they are meshed.

    Over 27 runs of 24 synthetic boards it gave 0.67 to 1.6 times the true vertices, and 0.91 to 1.19
    times in all but three.
    """
    pins = sum(len(port.positive) for port in job.ports.values())
    vertices, drives = 0, len(job.ports)
    for net in job.nets.values():
        vertices += 2 * len(net.nodes)
        for sheet in net.sheets:
            parts = sh.get_parts(sheet.shape)
            grid = sh.area(parts) / (0.87 * spacing(job.layers[sheet.layer], max_hz) ** 2)
            # An opening is graded by about 90 vertices. perforate() opens this many of the small ones.
            holes = sh.get_num_interior_rings(parts).sum()
            holes += min(len(sheet.apertures), max(32, min(400, 8 * pins)))
            vertices += grid.clip(300, 35000).sum() + 90 * holes
            # A coupled sheet has five taps at most, and each is a drive as a port is.
            drives += 5 * bool(sheet.contacts)
    return vertices, drives


def _worker(vertices, drives, mesh, threads):
    """Bytes that one rail group may take in a worker process.

    Most of it is the snapshots and their working copies, 36 columns for each drive, and at least as
    many as the snapshot check may add. Fitted from above to the high-water marks of the largest rail
    group of 24 synthetic boards, up to 70,000 vertices and 48 ports: 1.04 to 3 times what was taken.
    """
    # shortcut: 'adaptive' is budgeted at 1.5 times the cells, more than any large board took, although
    # it may grow to the cap of 'fine' (four times), take the cap for both when a board refines that far
    vertices *= 1.0 if MODES[mesh] is None else 1.5 if mesh == "adaptive" else 4.0
    snapshots = 3.4 * 8 * vertices * max(500, 36 * drives)
    # Every further thread holds its own factors and stamp blocks.
    return 275 * 1024**2 + snapshots + (threads - 1) * (125 * 1024**2 + 4700 * vertices)


def solve(layout, circuit, hz, z0, backend, cpus, update, check, pool=None, mesh="adaptive", peaks=False):
    warnings = list(layout.warnings)
    jobs, pairs = plan(layout, circuit)
    available = psutil.virtual_memory().available
    n = len(circuit.ports)
    if 32 * len(hz) * n**2 > available * 0.40:
        raise ValueError("결과 행렬에 필요한 메모리가 부족합니다. 해석점 수를 줄여 주세요.")
    expected = [_expected(job, hz[-1]) for job in jobs]

    def taken(count, threads):
        """Memory of the largest rail groups, which may be in work at the same time."""
        return sum(sorted(_worker(*rail, mesh, threads) for rail in expected)[-count:])

    # Processes come first, because they also share the steps that run on one thread.
    count = min(cpus, len(jobs), 61)
    while count and taken(count, 1) > 0.55 * available:
        count -= 1
    if not count or sum(vertices for vertices, _ in expected) < SMALL:
        pool = None
    count = count if pool else 1
    # Cores left over by the rail groups in flight factorize their frequency samples, as many as the
    # memory allows. The rest of it is for the GND, which is meshed at the same time.
    threads = cpus // count
    while threads > 1 and taken(count, threads) > 0.7 * available:
        threads -= 1
    if jobs[0].reference:
        warnings.append("GND 분포 전압 해석 · 귀환 비아가 확인되지 않는 구간의 간격은 추정값")
        warnings.append(
            "2.5D 삼각형 메시 · 미세 홀 경계 및 국부 전류 집중 근사 · 층간 결합은 저차 공간 모드 적용"
        )
    local = []
    modes = []
    before = after = cells = boundaries = subgrid = 0
    refinements, systems = [], []
    network = ref_model = reference_task = None

    def poll():
        """An error in a worker ends the analysis at once, also while another rail is solved here."""
        check()
        for task in (*pending, reference_task):
            if task and task.done():
                task.result()

    with threadpool_limits(limits=1, user_api="blas"), ExitStack() as stack:
        engine = Engine(stack, backend, cpus, warnings, poll)
        models = {k: model.impedance(hz) for k, model in circuit.models.items()}
        # Rail models are built and checked on a fixed grid of the band, so that they hold between the
        # requested points too and do not depend on how many there are. Its steps contain every sample.
        band = np.union1d(np.geomspace(hz[0], hz[-1], 121), np.linspace(hz[0], hz[-1], 241))
        loads = {k: model.impedance(band) for k, model in circuit.models.items()}

        def swept(system, hz, models):
            """A reduced rail holds at any frequency of the band."""
            system = replace(system, coefficients=coefficients(system.law, hz, models))
            return system.ports, system.taps, _response(engine, system, check), system.bridges

        def rails(fresh):
            tones = {k: model.impedance(fresh) for k, model in circuit.models.items()}
            return tones, [swept(system, fresh, tones) for system in systems]

        update(28, f"회로 추출 · {count}개 프로세스 · {engine.device}")
        queue = iter(jobs)
        pending = set()

        def note(label, percent):
            def report(step, count, change):
                text = f"{label} 메시 적응 {step}회 · 삼각형 {count:,}개"
                if change is not None:
                    text += f" · 변화 {100 * change:.1f}% (목표 {100 * MODES[mesh][0]:g}%)"
                update(percent(), text)

            return report

        def submit():
            task = next(queue, None)
            if task:
                pending.add(pool.submit(prepare, task, band, loads, MODES[mesh], threads))

        if pool and jobs[0].reference:
            # On every core, although the rails hold them too: the GND may well take longer than they do.
            reference_task = pool.submit(
                ground.build, layout, circuit, jobs[0].reference, hz[-1], MODES[mesh], cpus
            )
        # A rail at a time stays in this process, which can tell how its mesh comes along.
        for _ in range(count if count > 1 else 0):
            submit()
        try:
            while len(local) < len(jobs):
                poll()
                if count > 1:
                    completed, _ = wait(pending, timeout=0.2, return_when=FIRST_COMPLETED)
                    if not completed:
                        continue
                    finished = completed.pop()
                    pending.remove(finished)
                    system = finished.result()
                    submit()
                else:
                    task = next(queue)
                    system = prepare(
                        task,
                        band,
                        loads,
                        MODES[mesh],
                        threads,
                        poll,
                        note(task.name, lambda: 30 + int(43 * len(local) / len(jobs))),
                    )
                update(
                    30 + int(43 * len(local) / len(jobs)),
                    f"주파수 응답 · {len(local) + 1}/{len(jobs)} 회로 · {engine.device}",
                )
                before += system.size
                after += len(system.drive)
                cells += system.cells
                boundaries += system.boundaries
                subgrid += system.subgrid
                refinements.append(system.refinement)
                warnings.extend(sorted(system.warnings))
                modes.extend(system.modes)
                local.append(swept(system, hz, models))
                if peaks or jobs[0].reference:
                    systems.append(system)
        finally:
            for future in pending:
                future.cancel()
        local.sort(key=lambda item: min(item[0]))
        systems.sort(key=lambda system: min(system.ports))
        if jobs[0].reference:
            update(73, "GND 메시 및 비아 연결")
            if pool:
                while not reference_task.done():
                    check()
                    wait([reference_task], timeout=0.25)
                network = reference_task.result()
            else:
                network = ground.build(
                    layout,
                    circuit,
                    jobs[0].reference,
                    hz[-1],
                    MODES[mesh],
                    cpus,
                    check,
                    note("GND", lambda: 74),
                )
            boundaries += network.boundaries
            subgrid += network.subgrid
            update(75, f"GND 전압 분포 계산 · {network.cells:,}개 삼각형")
            ref_model = _settle(network, local, hz, models, rails, pairs, modes, n, engine, update, check)
            warnings.extend(sorted(network.warnings))
        z, s = _assemble(local, pairs, modes, n, hz, z0, engine, update, ref_model)
        # A peak costs a few more solves of the reduced systems.
        requested = len(hz)
        for _ in range(8 if peaks else 0):
            at = _narrow(z)
            fresh = np.setdiff1d(np.sqrt(hz[np.r_[at - 1, at]] * hz[np.r_[at, at + 1]]), hz)
            fresh = fresh[: 10001 - len(hz)]
            if not len(fresh):
                break
            update(99, f"공진 피크 보강 · 주파수 {len(hz) - requested + len(fresh):,}개 추가")
            tones, again = rails(fresh)
            ref = ref_model and reference.ReturnModel(
                ref_model.drive,
                *reference.tables(network, [b for *_, items in local for b in items], fresh, tones),
                ref_model.stamps,
            )
            more = _assemble(again, pairs, modes, n, fresh, z0, engine, lambda *_: check(), ref)
            order = np.argsort(np.r_[hz, fresh], kind="stable")
            hz = np.r_[hz, fresh][order]
            z, s = (np.concatenate(pair)[order] for pair in zip((z, s), more))
        if narrow := len(_narrow(z)):
            warnings.append(
                f"공진 피크 {narrow:,}개가 해석점 간격보다 좁음 · 피크 값이 실제보다 낮게 읽힐 수 있음"
                " · 해석점 수 확대 권장"
            )
    refinement = ()
    if MODES[mesh]:

        def summary(label, rows):
            changes = [change for _, change, _, _ in rows if change is not None]
            return (
                f"{label} 세분화 {max(row[0] for row in rows)}회 · 시작 삼각형 {sum(row[2] for row in rows):,}개"
                f" · 마지막 변화 {f'{100 * max(changes):.2f}%' if changes else '측정 없음'}"
            )

        target = f"{100 * MODES[mesh][0]:g}%"
        refinement = (
            f"적응형 메시 · 목표 변화 {target} · {summary('전원면', refinements)}"
            + (f" · {summary('GND', [network.refinement])}" if network else ""),
        )
        if not all(row[3] for row in (*refinements, *([network.refinement] if network else ()))):
            warnings.append(
                f"적응형 메시 · 목표 변화 {target}에서 안정되기 전에 세분화 한도 도달 · 결과 확인 필요"
            )
    # The device is named only when it solved something. A failed start or check leaves the CPU.
    device = engine.device if engine.gpu_count else "CPU"
    details = (
        f"활성 소자 {len(circuit.parts):,}개 · 모델 {len(models):,}개 · 도체층 {len(layout.layers)}개",
        f"전원면 삼각형 {cells:,}개 · 결합 평면 쌍 {len(pairs):,}개 · 회로 자유도 {before:,} → {after:,}",
        *(
            (
                f"GND 삼각형 {network.cells:,}개 · 자유도 {network.size:,} → {ref_model.drive.shape[1]:,}",
                f"미세 홀 경계 {boundaries:,}개 · 국부 전류 집중 근사 {subgrid:,}개",
            )
            if network
            else ()
        ),
        *refinement,
        *(
            (f"공진 피크 보강 · 주파수 {len(hz) - requested:,}개 추가 · 총 {len(hz):,}개",)
            if len(hz) > requested
            else ()
        ),
        f"CPU 추출 {count}개 프로세스 · 프로세스당 스레드 {threads}개 · 풀이 스레드 {cpus}개 · {device}",
        *((f"CUDA로 계산한 선형계 {engine.gpu_count:,}/{engine.count:,}개",) if engine.gpu_count else ()),
    )
    return hz, z, s, tuple(dict.fromkeys(warnings)), details
