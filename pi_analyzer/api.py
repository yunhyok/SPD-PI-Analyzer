"""Application boundary. No external solver or precomputed network is consulted."""

from __future__ import annotations

import multiprocessing
import os
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import psutil

from . import __version__
from .adapt import MODES
from .circuits import read_circuits
from .layout import read_layout
from .reduce import watch
from .solver import solve

# Where Windows refuses new files, Python 3.12 tries two billion names before it fails. Later ones try 20.
tempfile.TMP_MAX = 20


@dataclass(frozen=True)
class Info:
    names: tuple[str, ...]
    start_hz: float
    stop_hz: float
    points: int
    z0: float
    warnings: tuple[str, ...]
    logarithmic: bool = True


@dataclass(frozen=True)
class Result:
    names: tuple[str, ...]
    frequencies: np.ndarray
    z: np.ndarray
    s: np.ndarray
    z0: float
    warnings: tuple[str, ...]
    details: tuple[str, ...]


def demo_path():
    return Path(__file__).resolve().parent.parent / "examples" / "demo.spd"


def inspect_spd(path):
    c = read_circuits(Path(path))
    warnings = list(c.warnings)
    if c.points > 10001:
        warnings.append(f"SPD 해석점 {c.points:,}개 · 최대 10,001개로 설정")
    if c.stop_hz > 1e12 or not 0.001 <= c.z0 <= 1e4:
        raise ValueError("SPD 주파수 또는 기준 임피던스가 지원 범위를 벗어났습니다.")
    return Info(
        tuple(p.name for p in c.ports),
        c.start_hz,
        c.stop_hz,
        min(c.points, 10001),
        c.z0,
        tuple(warnings),
        c.logarithmic,
    )


def _validate(hz, z0):
    if (
        hz.ndim != 1
        or not 2 <= len(hz) <= 10001
        or not (np.isfinite(hz).all() and 0 < hz[0] < hz[-1] <= 1e12 and np.all(np.diff(hz) > 0))
    ):
        raise ValueError("0 Hz 초과 1 THz 이하, 오름차순 2~10,001개 주파수가 필요합니다.")
    if not 0.001 <= z0 <= 10000.0:
        raise ValueError("기준 임피던스 허용 범위 · 0.001 ~ 10,000 Ω")


def _cpu_seconds():
    """CPU time of this process, under None, and of each live worker of a pool."""
    used = {None: time.process_time()}
    for worker in multiprocessing.active_children():
        try:
            used[worker] = sum(psutil.Process(worker.pid).cpu_times()[:2])
        except psutil.Error:
            pass
    return used


def _spent(before):
    """CPU seconds since `before`. Workers of an earlier analysis that are still ending are left out."""
    now = _cpu_seconds()
    return now[None] - before[None] + sum(now[p] for p in now.keys() - before.keys())


def _usage(wall, cpu, pooled):
    """Wall time, busy cores and the high-water mark that the operating system keeps for this process."""
    if sys.platform == "win32":
        peak = psutil.Process().memory_info().peak_wset
    else:
        import resource

        # Kilobytes on Linux, bytes on macOS.
        peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        peak *= 1 if sys.platform == "darwin" else 1024
    return (
        f"사용 자원 · {wall:,.1f}초 · 평균 {cpu / max(wall, 1e-9):.1f}코어"
        f"{' (작업 프로세스 포함)' if pooled else ''}"
        f" · 주 프로세스 최대 메모리 {peak / 1024**2:,.0f} MiB (프로그램 시작 이후 최고치)"
    )


def analyze(
    path,
    frequencies,
    *,
    z0=None,
    backend="auto",
    workers=0,
    mesh="adaptive",
    peaks=False,
    progress=lambda percent, text: None,
    cancelled=lambda: False,
):
    """Multiport Z and S of the power network in `path`.

    `mesh` is "uniform" (the 0.3 mesh and contact rule), "adaptive" or "fine". With `peaks`,
    frequencies are added where a resonance peak is narrower than the spacing of
    `frequencies`, so `Result.frequencies` can hold more points than were asked for.
    """
    began, cpu = time.perf_counter(), _cpu_seconds()

    def check():
        if cancelled():
            raise InterruptedError("해석을 취소했습니다.")

    def update(percent, text):
        check()
        progress(percent, text)

    path = Path(path).resolve()
    hz = np.array(frequencies, dtype=float, copy=True)
    if backend not in ("auto", "cpu", "cuda") or not isinstance(workers, int) or not 0 <= workers <= 128:
        raise ValueError("연산 장치 또는 CPU 작업 수 확인 필요")
    if mesh not in MODES:
        raise ValueError("메시 방식 확인 필요 · uniform, adaptive, fine")
    update(1, "회로 및 포트 읽기")
    stamp = path.stat()
    c = read_circuits(path)
    z0 = c.z0 if z0 is None else float(z0)
    _validate(hz, z0)
    update(5, "도면 읽기")
    cpus = workers or psutil.cpu_count(logical=False) or os.cpu_count() or 1
    limit = min(cpus, 61, max(1, psutil.virtual_memory().available // (512 * 1024**2)))
    pool, done = None, False
    if limit > 1:
        # Creating the pool starts no process. Workers appear with the first task.
        context = multiprocessing.get_context()
        # An Event has a lock that a worker killed in its poll would keep, and setting it would hang.
        halt = context.Semaphore(0)
        # Left to itself the program meshes the GND next to the rail groups, in a process of its own.
        size = limit if workers else min(61, limit + 1)
        pool = ProcessPoolExecutor(size, mp_context=context, initializer=watch, initargs=(halt,))
    try:
        # Parsing shapes in workers pays only for a large file.
        board = read_layout(path, c, update, pool if stamp.st_size > 8 * 1024**2 else None)
        update(27, "평면 정전용량 및 결합 추출")
        hz, z, s, warnings, details = solve(
            board, c, hz, z0, backend, cpus, update, check, pool, mesh, peaks
        )
        # The workers are still alive here, so their CPU time can be read.
        pooled = bool(_cpu_seconds().keys() - cpu.keys())
        cpu = _spent(cpu)
        done = True
    except (KeyError, IndexError) as exc:
        raise ValueError(f"필수 도체 정보 누락 · {exc}") from exc
    finally:
        if pool is not None:
            # After a cancel or an error nothing waits for the workers. They stop at their next
            # poll, which a meshing step can delay by seconds. Except where workers are forked:
            # the next ones would copy the locks of a pool that is still ending, and could hang.
            if not done:
                halt.release()
            pool.shutdown(wait=done or context.get_start_method() == "fork", cancel_futures=True)
    after = path.stat()
    if (stamp.st_ino, stamp.st_size, stamp.st_mtime_ns) != (
        after.st_ino,
        after.st_size,
        after.st_mtime_ns,
    ):
        raise ValueError("해석 도중 SPD가 변경되었습니다. 다시 열어 주세요.")
    update(100, "완료")
    at = next(i for i, line in enumerate(details) if line.startswith("CPU 추출"))
    details = (*details[:at], _usage(time.perf_counter() - began, cpu, pooled), *details[at:])
    return Result(tuple(p.name for p in c.ports), hz, z, s, z0, c.warnings + warnings, details)


def write_touchstone(path, result):
    """Touchstone 1.x, full S/RI, common real reference. Replace only after a successful write."""
    path = Path(path)
    n = len(result.names)
    hz, s = result.frequencies, result.s
    if not n or path.suffix.lower() != f".s{n}p":
        raise ValueError(f"포트 수에 맞는 .s{n}p 확장자가 필요합니다.")
    _validate(hz, result.z0)
    if s.shape != (len(hz), n, n) or not np.isfinite(s).all():
        raise ValueError("S 행렬 크기 또는 값 확인 필요")
    tmp = None
    try:
        with tempfile.NamedTemporaryFile(
            "w", prefix=".pi-", dir=path.parent, delete=False, encoding="ascii", errors="backslashreplace"
        ) as f:
            tmp = Path(f.name)
            f.write(
                f"! SPD PI Analyzer {__version__} | 2.5D power/ground mesh and distributed RLC approximation\n"
            )
            for i, name in enumerate(result.names, 1):
                f.write(f"! Port[{i}] = {' '.join(name.split())}\n")
            f.write(f"# Hz S RI R {result.z0:.16g}\n")
            for frequency, matrix in zip(hz, s):
                rows = matrix.T.reshape(1, 4) if n == 2 else matrix
                f.write(f"{frequency:.17g}")
                for row in rows:
                    for j in range(0, len(row), 4):
                        f.write("".join(f" {v.real:.16e} {v.imag:.16e}" for v in row[j : j + 4]) + "\n")
        os.replace(tmp, path)
    finally:
        if tmp is not None:
            tmp.unlink(missing_ok=True)
