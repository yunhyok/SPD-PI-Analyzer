"""Parallel rail extraction, frequency projection and multiport AC solves."""

from __future__ import annotations

from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from contextlib import ExitStack

import numpy as np
import psutil
from threadpoolctl import threadpool_limits

from .cuda import MAX_N, Cuda, CudaError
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


def _assemble(local, pairs, nports, hz, z0, engine, update):
    """Eliminate the coupled sheet interfaces, then convert the entire open-circuit Z matrix."""
    taps = {name: i for i, name in enumerate(sorted(t for _, names, _ in local for t in names))}
    n = nports + len(taps)
    c = np.zeros((len(taps), len(taps)), complex)
    for (a, b), value in pairs.items():
        if a not in taps or b not in taps:
            raise ValueError("결합 평면의 연결된 노드가 없습니다. 평면과 비아를 확인하세요.")
        c[taps[a], taps[b]] = c[taps[b], taps[a]] = value
    z = np.empty((len(hz), nports, nports), complex)
    s = np.empty_like(z)
    eye = np.eye(nports) * z0
    for block in _blocks(len(hz), n):
        update(86 + int(13 * block.start / len(hz)), f"포트 결합 및 S 변환 · {block.stop}/{len(hz)}")
        mat = np.zeros((block.stop - block.start, n, n), complex)
        for ports, names, response in local:
            idx = np.asarray(ports + [nports + taps[t] for t in names])
            mat[:, idx[:, None], idx] = response[block]
        impedance = mat[:, :nports, :nports]
        if taps:
            # Off-diagonal displacement currents compensate the grounded self stamps in each rail.
            y = (2j * np.pi * hz[block, None, None]) * c
            cross = mat[:, nports:, :nports]
            A = np.eye(len(taps)) - mat[:, nports:, nports:] @ y
            impedance += np.swapaxes(cross, 1, 2) @ y @ engine.solve(A, cross)
        z[block] = 0.5 * (impedance + impedance.transpose(0, 2, 1))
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
        warnings.append("기준면 등전위 근사 · 기준 비아와 배선 귀환 간격은 추정값 사용")
        warnings.append(
            "평면 격자와 인접층 중첩 근사 · 미세 홀은 면적률, 층간 결합은 평면별 평균 전압 적용"
        )
    local = []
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
                local.append((system.ports, system.taps, _response(engine, system, check)))
        finally:
            for future in pending:
                future.cancel()
        z, s = _assemble(local, pairs, n, hz, z0, engine, update)
    details = (
        f"활성 소자 {len(circuit.parts):,}개 · 모델 {len(models):,}개 · 도체층 {len(layout.layers)}개",
        f"평면 셀 {cells:,}개 · 결합 평면 쌍 {len(pairs):,}개 · 회로 자유도 {before:,} → {after:,}",
        f"CPU 추출 {count}개 프로세스 · 스레드 상한 {cpus}개 · {engine.device}",
        f"CUDA로 계산한 선형계 {engine.gpu_count:,}개",
    )
    return z, s, tuple(dict.fromkeys(warnings)), details
