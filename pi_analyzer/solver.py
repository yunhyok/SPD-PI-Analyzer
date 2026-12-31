"""Parallel rail extraction, frequency projection and multiport AC solves."""

from __future__ import annotations

from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from contextlib import ExitStack

import numpy as np
import psutil
from scipy import sparse
from scipy.sparse.linalg import splu
from threadpoolctl import threadpool_limits

from .cuda import MAX_N, Cuda, CudaError
from .fields import coupling
from .geometry import plan
from .reduce import prepare


def _cpu(a, b):
    try:
        x = np.linalg.solve(a, b)
    except np.linalg.LinAlgError as exc:
        raise ValueError("특이 행렬 · 포트 및 소자 연결을 확인하세요.") from exc
    if not np.isfinite(x).all():
        raise ValueError("주파수 해석 중 유한하지 않은 값이 발생했습니다.")
    return x


class Engine:
    def __init__(self, stack, backend, workers, warnings):
        self.gpu = None
        self.device = "CPU"
        self.warnings = warnings
        self.gpu_count = 0
        self.threads = workers
        self.pool = stack.enter_context(ThreadPoolExecutor(workers))
        if backend != "cpu":
            try:
                self.gpu = stack.enter_context(Cuda())
                self.device = self.gpu.name
            except (CudaError, OSError) as exc:
                if backend == "cuda":
                    raise ValueError(f"CUDA를 시작할 수 없습니다 · {exc}") from exc
                self.warnings.append(f"자동 선택 · CPU 사용 · {exc}")

    def solve(self, a, b, reduced=None):
        n, k = b.shape[-2:]
        if self.gpu and max(k, n) <= MAX_N:
            try:
                if reduced is None:
                    x = self.gpu.solve(a, b)
                else:
                    x = self.gpu.solve_reduced(a, reduced, b)
                self.gpu_count += len(a)
                return x
            except CudaError as exc:
                self.warnings.append(f"CUDA 계산 검증 실패 · 해당 구간 CPU 재계산 · {exc}")
        if reduced is not None:
            a = (a @ reduced.reshape(len(reduced), -1)).reshape(len(a), n, n)
            b = np.broadcast_to(b, (len(a), n, k))
        if n < 12 or len(a) < 4 or self.threads == 1:
            return _cpu(a, b)
        step = max(4, -(-len(a) // self.threads))
        slices = [slice(i, i + step) for i in range(0, len(a), step)]
        return np.concatenate(list(self.pool.map(lambda s: _cpu(a[s], b[s]), slices)))


def _blocks(count, n):
    step = max(1, min(1024, (64 * 1024**2) // (16 * n * n)))
    for i in range(0, count, step):
        yield slice(i, min(i + step, count))


def _response(engine, system, check):
    drive = system.drive
    z = np.empty((len(system.coefficients), drive.shape[1], drive.shape[1]), complex)
    for block in _blocks(len(z), len(drive)):
        check()
        x = engine.solve(system.coefficients[block], drive, system.stamps)
        z[block] = drive.T @ x
    return z


def _interface(local, pairs, modes, nports, hz, engine, update):
    """Solve (I - Y Ztt) It = Y Ztp Ip at the interfaces, leaving internal nodes local."""
    taps = {name: i for i, name in enumerate(t for _, names, _ in local for t in names)}
    nt = len(taps)
    z = np.zeros((len(hz), nports, nports), complex)
    row, col, values = coupling(modes, pairs, taps, hz)
    rr, cc, tt, ii, jj, tp = [], [], [], [], [], []
    for ports, names, response in local:
        n = len(ports)
        z[:, np.array(ports)[:, None], ports] = response[:, :n, :n]
        if not names:
            continue
        idx = [taps[t] for t in names]
        rr.extend(np.repeat(idx, len(idx)))
        cc.extend(np.tile(idx, len(idx)))
        tt.append(response[:, n:, n:].reshape(len(hz), -1))
        ii.extend(np.repeat(idx, n))
        jj.extend(np.tile(ports, len(idx)))
        tp.append(response[:, n:, :n].reshape(len(hz), -1))
    if not nt:
        return z
    ports = (np.array(ii), np.array(jj))
    self_block = (np.array(rr), np.array(cc))
    tt = np.hstack(tt)
    tp = np.hstack(tp)
    if nt <= MAX_N:
        for block in _blocks(len(hz), nt + nports):
            update(86 + int(9 * block.start / len(hz)), f"평면 결합 · {block.stop}/{len(hz)}")
            shape = (block.stop - block.start, nt, nt)
            y = np.zeros(shape, complex)
            y[:, row, col] = y[:, col, row] = values[block]
            ztt = np.zeros(shape, complex)
            ztt[:, self_block[0], self_block[1]] = tt[block]
            ztp = np.zeros((*shape[:2], nports), complex)
            ztp[:, ports[0], ports[1]] = tp[block]
            x = engine.solve(np.eye(nt) - y @ ztt, y @ ztp)
            z[block] += ztp.transpose(0, 2, 1) @ x
    else:
        # Large layouts have few overlapping neighbours per rail. Keep this fill sparse.
        shape = (nt, nt)
        eye = sparse.eye(nt, format="csc")

        def close(k):
            y = sparse.csr_matrix((values[k], (row, col)), shape=shape)
            y = y + y.T
            ztt = sparse.csc_matrix((tt[k], self_block), shape=shape)
            ztp = sparse.csr_matrix((tp[k], ports), shape=(nt, nports))
            try:
                result = splu((eye - y @ ztt).tocsc()).solve((y @ ztp).toarray())
            except RuntimeError as exc:
                raise ValueError(f"층간 결합 행렬 확인 필요 · {hz[k]:g} Hz") from exc
            z[k] += ztp.T @ result

        step = max(1, min(engine.threads, 16))
        for first in range(0, len(hz), step):
            end = min(first + step, len(hz))
            update(86 + int(9 * first / len(hz)), f"평면 결합 · {end}/{len(hz)}")
            list(engine.pool.map(close, range(first, end)))
    return z


def _assemble(local, pairs, modes, nports, hz, z0, engine, update):
    z = _interface(local, pairs, modes, nports, hz, engine, update)
    s = np.empty_like(z)
    eye = np.eye(nports) * z0
    for block in _blocks(len(hz), nports):
        update(95 + int(4 * block.start / len(hz)), f"S 변환 · {block.stop}/{len(hz)}")
        z[block] = 0.5 * (z[block] + z[block].transpose(0, 2, 1))
        s[block] = engine.solve(z[block] + eye, z[block] - eye)
    if not np.isfinite(s).all() or not np.isfinite(z).all():
        raise ValueError("해석 결과가 유한하지 않습니다. 도체 및 포트 연결을 확인하세요.")
    return z, s


def solve(layout, circuit, hz, z0, backend, cpus, update, check, pool=None):
    warnings = list(layout.warnings)
    jobs, pairs = plan(layout, circuit)
    available = psutil.virtual_memory().available
    n = len(circuit.ports)
    if 32 * len(hz) * n**2 > available * 0.40:
        raise ValueError("결과 행렬에 필요한 메모리가 부족합니다. 해석점 수를 줄여 주세요.")
    largest = max(sum(len(net.nodes) for net in j.nets.values()) for j in jobs)
    memory_workers = max(1, int(available * 0.55 / (220 * 1024**2 + largest * 10500)))
    count = min(cpus, len(jobs), memory_workers, 61)
    if pool is None or sum(len(net.nodes) for job in jobs for net in job.nets.values()) < 1500:
        count = 1
    if jobs[0].reference:
        warnings.append("기준면 등전위 근사 · 짧은 비아 및 귀환 비아를 찾지 못한 구간은 간격 추정")
        warnings.append(
            "2.5D 삼각형 메시 · 미세 홀은 면적률, 층간 결합은 중첩 영역의 저차 공간 모드 적용"
        )
    local = []
    modes = []
    before = after = cells = 0
    with threadpool_limits(limits=1, user_api="blas"), ExitStack() as stack:
        engine = Engine(stack, backend, cpus, warnings)
        models = {k: model.impedance(hz) for k, model in circuit.models.items()}
        update(28, f"회로 추출 · {count}개 프로세스 · {engine.device}")
        if count == 1:
            pool = None
        queue = iter(jobs)
        pending = set()

        def submit():
            task = next(queue, None)
            if task:
                pending.add(pool.submit(prepare, task, hz, models))

        if pool:
            for _ in range(count):
                submit()
        try:
            while len(local) < len(jobs):
                check()
                if pool:
                    completed, _ = wait(pending, timeout=0.2, return_when=FIRST_COMPLETED)
                    if not completed:
                        continue
                    finished = completed.pop()
                    pending.remove(finished)
                    system = finished.result()
                    submit()
                else:
                    system = prepare(next(queue), hz, models)
                update(
                    30 + int(55 * len(local) / len(jobs)),
                    f"주파수 응답 · {len(local) + 1}/{len(jobs)} 회로 · {engine.device}",
                )
                before += system.size
                after += len(system.drive)
                cells += system.cells
                warnings.extend(sorted(system.warnings))
                modes.extend(system.modes)
                local.append((system.ports, system.taps, _response(engine, system, check)))
        finally:
            for future in pending:
                future.cancel()
        z, s = _assemble(local, pairs, modes, n, hz, z0, engine, update)
    details = (
        f"활성 소자 {len(circuit.parts):,}개 · 모델 {len(models):,}개 · 도체층 {len(layout.layers)}개",
        f"삼각형 {cells:,}개 · 결합 평면 쌍 {len(pairs):,}개 · 회로 자유도 {before:,} → {after:,}",
        f"CPU 추출 {count}개 프로세스 · 스레드 상한 {cpus}개 · {engine.device}",
        f"CUDA로 계산한 선형계 {engine.gpu_count:,}개",
    )
    return z, s, tuple(dict.fromkeys(warnings)), details
