"""Use of cores and memory: results must not depend on it, and the bounds must hold."""

import multiprocessing
import os
import re
import time
from concurrent.futures.process import BrokenProcessPool
from contextlib import ExitStack
from types import SimpleNamespace

import numpy as np
import pytest
from threadpoolctl import threadpool_info, threadpool_limits

from pi_analyzer import api, reduce, solver
from pi_analyzer.api import analyze, demo_path
from pi_analyzer.circuits import read_circuits
from pi_analyzer.geometry import extract, plan
from pi_analyzer.layout import read_layout
from pi_analyzer.reduce import halted, prepare, span, watch
from pi_analyzer.solver import Engine, _batch, _expected, _response, _share, _worker


@pytest.mark.parametrize("rows,cols", [(5000, 40), (4860, 40), (30, 40)])
def test_blockwise_basis_matches_the_direct_svd_on_any_thread_count(rows, cols):
    rng = np.random.default_rng(3)
    rank = min(rows, cols)
    u = np.linalg.qr(rng.normal(size=(rows, rank)))[0]
    v = np.linalg.qr(rng.normal(size=(cols, rank)))[0]
    # A clear gap at the cut of 1e-12, so that both decompositions keep the same directions.
    values = np.r_[np.logspace(0, -9, rank - 8), np.logspace(-14, -15, 8)]
    a = (u * values) @ v.T
    basis = span(a)
    assert basis.shape == (rows, rank - 8)
    assert abs(basis.T @ basis - np.eye(rank - 8)).max() < 1e-13
    direct = np.linalg.svd(a, full_matrices=False)[0][:, : rank - 8]
    # Singular vectors at 1e-9 are known to 1e-7 only. The basis holds them and all of the matrix.
    assert abs(basis @ (basis.T @ direct) - direct).max() < 1e-6
    assert np.linalg.norm(a - basis @ (basis.T @ a), 2) < 1e-13
    assert np.array_equal(span(a, 3), basis)
    with pytest.raises(InterruptedError):
        span(a, 2, lambda: (_ for _ in ()).throw(InterruptedError))


def test_worker_initializer_keeps_blas_on_one_thread():
    with threadpool_limits(limits=2, user_api="blas"):
        watch(None)
        assert {lib["num_threads"] for lib in threadpool_info() if lib["user_api"] == "blas"} == {1}


def test_frequency_solves_are_the_same_on_any_thread_count_and_memory(monkeypatch):
    rng = np.random.default_rng(11)
    n, k, groups, count = 40, 5, 6, 2500
    m = rng.normal(size=(groups, n, n))
    system = SimpleNamespace(
        stamps=m @ m.transpose(0, 2, 1) + np.eye(n),
        coefficients=rng.uniform(0.1, 2, (count, groups)) + 1j * rng.normal(size=(count, groups)),
        drive=rng.normal(size=(n, k)),
    )
    assert count > 2 * _share(n)

    def response(threads):
        with ExitStack() as stack:
            return _response(Engine(stack, "cpu", threads, []), system, lambda: None)

    one = response(1)
    assert np.array_equal(response(4), one)
    matrices = np.einsum("fg,gij->fij", system.coefficients, system.stamps)
    np.testing.assert_allclose(one, system.drive.T @ np.linalg.solve(matrices, system.drive), rtol=1e-9)
    assert _batch(n, 4) == 4 * _share(n)
    monkeypatch.setattr(solver.psutil, "virtual_memory", lambda: SimpleNamespace(available=64 * 1024**2))
    assert _batch(n, 4) == _share(n)
    assert np.array_equal(response(4), one)


def test_a_thread_holds_64_mib_of_matrices_at_most():
    for n in (1, 12, 96, 249, 751, 1448, 5000):
        assert _share(n) == 1 or 16 * n * n * _share(n) <= 64 * 1024**2


def test_worker_memory_model_covers_measured_rail_groups():
    # Expected vertices, drives, mesh mode, threads and the peak of the worker in MiB.
    for vertices, drives, mesh, threads, peak in (
        (13933, 8, "uniform", 1, 395),
        (13933, 8, "uniform", 4, 876),
        (13933, 8, "adaptive", 4, 893),
        (15774, 29, "uniform", 1, 589),
        (62701, 4, "uniform", 1, 857),
        (53257, 32, "uniform", 1, 1799),
        (73961, 48, "uniform", 1, 2951),
        (50861, 32, "adaptive", 2, 2257),
    ):
        assert 1 < _worker(vertices, drives, mesh, threads) / (peak * 1024**2) < 1.5


def test_mesh_size_is_known_before_meshing():
    circuit = read_circuits(demo_path())
    jobs, _ = plan(read_layout(demo_path(), circuit, lambda *_: None), circuit)
    for job in jobs:
        vertices, drives = _expected(job, 20e9)
        assert 0.6 < vertices / len(extract(job, 20e9).parent) < 1.7
        assert drives == len(job.ports) + 5


def test_small_board_leaves_the_pool_unused_and_reports_its_resources():
    seen = []
    hz = np.geomspace(1e5, 1e9, 31)
    result = analyze(
        demo_path(),
        hz,
        backend="cpu",
        workers=2,
        progress=lambda _, text: seen.append(len(multiprocessing.active_children())),
    )
    assert seen and not any(seen) and not multiprocessing.active_children()
    at = [i for i, line in enumerate(result.details) if line.startswith("사용 자원")]
    assert len(at) == 1 and result.details[at[0] + 1].startswith("CPU 추출 1개 프로세스")
    assert not any(line.startswith("CUDA로 계산한") for line in result.details)
    line = result.details[at[0]]
    cores, peak = re.search(
        r"초 · 평균 ([\d.]+)코어 · 주 프로세스 최대 메모리 ([\d,]+) MiB", line
    ).groups()
    assert 0 < float(cores) <= 2.5 and int(peak.replace(",", "")) > 10 and "작업 프로세스" not in line


def test_cpu_time_of_a_worker_that_has_ended_is_not_taken_off():
    before = api._cpu_seconds()
    before["worker of a cancelled analysis"] = 100.0
    assert 0 <= api._spent(before) < 1


@pytest.fixture
def path(tmp_path, monkeypatch):
    """A copy of the demo, which gets worker processes although it is too small to need them."""
    monkeypatch.setattr(solver, "SMALL", 0)
    path = tmp_path / "demo.spd"
    path.write_bytes(demo_path().read_bytes())
    return path


def ended():
    """Nothing waits for the workers of a cancelled or failed analysis. They end at their next poll."""
    for _ in range(600):
        if not multiprocessing.active_children():
            return True
        time.sleep(0.05)
    return False


def busy(path, check=halted):
    """A part of an analysis that takes a minute unless it is stopped."""
    path.with_suffix(".busy").touch()
    for _ in range(1200):
        check()
        time.sleep(0.05)


def fail(path):
    """Fails as soon as another part is busy."""
    while not path.with_suffix(".busy").exists():
        halted()
        time.sleep(0.01)
    raise MemoryError("injected")


# Stand-ins for prepare() and ground.build(). A worker imports them by name.
def fail_one_rail(job, *_):
    (fail if job.name == "VIO" else busy)(job.path)


def fail_last_rail(job, *args):
    return fail(job.path) if job.name == "VIO" else prepare(job, *args)


def run_both_rails(job, *_):
    busy(job.path)


def run_rail_here(job, band, loads, mode, threads, check, note):
    busy(job.path, check)


def fail_ground(layout, *_):
    fail(layout.path)


def room_for_one_rail(monkeypatch):
    """One of two rail groups fits in 55 % of the free memory, and its second thread in 70 %."""
    monkeypatch.setattr(solver, "_worker", lambda *rail: 400 * 1024**2 * rail[-1])
    monkeypatch.setattr(
        solver.psutil, "virtual_memory", lambda: SimpleNamespace(available=1200 * 1024**2)
    )


@pytest.mark.parametrize("rails", [fail_one_rail, fail_last_rail, run_both_rails, run_rail_here])
def test_an_error_in_a_worker_ends_the_analysis_while_another_rail_runs(path, monkeypatch, rails):
    monkeypatch.setattr(solver, "prepare", rails)
    if rails is fail_last_rail:
        # The main process is busy with the response of the first rail.
        monkeypatch.setattr(solver, "_response", lambda engine, *_: busy(path, engine.check))
    if rails in (run_both_rails, run_rail_here):
        monkeypatch.setattr(solver.ground, "build", fail_ground)
    if rails is run_rail_here:
        room_for_one_rail(monkeypatch)
    began = time.monotonic()
    with pytest.raises(MemoryError, match="^injected$"):
        analyze(path, np.geomspace(1e5, 1e9, 31), backend="cpu", workers=3, mesh="uniform")
    # A pool that is still ending could hang the forked workers of the next one.
    if multiprocessing.get_start_method() == "fork":
        assert not multiprocessing.active_children()
    assert time.monotonic() - began < 30 and ended()


def die_in_the_poll(job, *_):
    if job.name == "VIO":
        # What an Event holds while it is read. A semaphore holds nothing.
        getattr(reduce._halt, "_cond", reduce._halt).acquire(False)
        os._exit(1)
    busy(job.path)


def test_a_worker_that_dies_while_it_polls_does_not_hang_the_analysis(path, monkeypatch):
    monkeypatch.setattr(solver, "prepare", die_in_the_poll)
    with pytest.raises(BrokenProcessPool):
        analyze(path, np.geomspace(1e5, 1e9, 31), backend="cpu", workers=3, mesh="uniform")


def test_rail_groups_of_a_small_file_run_in_worker_processes(path, monkeypatch):
    assert path.stat().st_size < 1024**2
    hz = np.geomspace(1e5, 1e9, 31)
    serial = analyze(path, hz, backend="cpu", workers=1, mesh="uniform")
    pooled = analyze(path, hz, backend="cpu", workers=2, mesh="uniform")
    assert any(line.startswith("CPU 추출 2개 프로세스") for line in pooled.details)
    assert any(line.startswith("사용 자원") and "작업 프로세스 포함" in line for line in pooled.details)
    np.testing.assert_allclose(pooled.z, serial.z, rtol=1e-9)
    seen = []
    with pytest.raises(InterruptedError):
        analyze(
            path,
            hz,
            backend="cpu",
            workers=2,
            mesh="uniform",
            progress=lambda _, text: seen.append(text),
            cancelled=lambda: any("회로 추출" in text for text in seen),
        )
    assert ended()
    room_for_one_rail(monkeypatch)
    short = analyze(path, hz, backend="cpu", workers=4, mesh="uniform")
    assert any(line.startswith("CPU 추출 1개 프로세스 · 프로세스당 스레드 2개") for line in short.details)
    # The GND still has a process of its own.
    assert any(line.startswith("사용 자원") and "작업 프로세스 포함" in line for line in short.details)
    np.testing.assert_allclose(short.z, serial.z, rtol=1e-9)
