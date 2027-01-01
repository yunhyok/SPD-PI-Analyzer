"""CPU-only packaging checks plus numerical tests on CUDA-capable Windows hosts.

Every device test also runs against `Driver`, an emulation of the driver library in numpy. That
checks the host side of cuda.py (buffer layout, batch sizes, launch grids, error paths). It says
nothing about the kernels on a device or about real launch times.
"""

import ctypes as ct
import re
import time
from contextlib import ExitStack, contextmanager
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from pi_analyzer import cuda, solver
from pi_analyzer.api import analyze, demo_path

MIB = 1024**2


def _score(z):
    return abs(z.real) + abs(z.imag)


def _eliminate(a, b):
    """The elimination of solve.cu on device views (f,n,n) and (f,n,k), X left in b."""
    count, n, _ = a.shape
    each = np.arange(count)
    alive = np.ones(count, bool)
    smallest, largest = np.full(count, np.inf), np.zeros(count)
    for p in range(n):
        score = _score(a[:, p:, p])
        # A NaN never wins the pivot search of the kernel.
        score[np.isnan(score)] = 0
        index = score.argmax(axis=1)
        best = score[each, index]
        smallest, largest = np.fmin(smallest, best), np.fmax(largest, best)
        lost = alive & ~(smallest > n * 2.220446049250313e-16 * largest)
        b.real[lost, 0, 0] = np.nan
        alive &= ~lost
        s = np.flatnonzero(alive)
        row = p + index[s]
        col = a[s, p:, p]
        inv = 1 / a[s, row, p]
        col[np.arange(len(s)), row - p] = col[:, 0]
        top = a[s, row, p + 1 :] * inv[:, None]
        a[s, row, p + 1 :] = a[s, p, p + 1 :]
        a[s, p, p + 1 :] = top
        rhs = b[s, row] * inv[:, None]
        b[s, row] = b[s, p]
        b[s, p] = rhs
        a[s, p + 1 :, p + 1 :] -= col[:, 1:, None] * top[:, None, :]
        b[s, p + 1 :] -= col[:, 1:, None] * rhs[:, None, :]
    s = np.flatnonzero(alive)
    for p in range(n - 1, 0, -1):
        b[s, :p] -= a[s, :p, p, None] * b[s, p, None, :]


class Driver:
    """Stands in for nvcuda.dll. Device memory is one numpy buffer, the kernels follow solve.cu."""

    BASE = 1 << 20

    def __init__(self, free=8 * 1024**3):
        self.free = free  # bytes that the device reports and hands out
        self.refuse = 0  # allocations still to fail, whatever their size
        self.cost = 0.0  # seconds that a solve launch takes per system, on `now`
        self.now = 0.0
        self.size = 0
        self.memory = None
        self.allocations, self.launches = [], []

    def cuInit(self, _flags):
        return 0

    def cuDeviceGetCount(self, count):
        count._obj.value = 1
        return 0

    def cuDeviceGet(self, device, index):
        device._obj.value = index
        return 0

    def cuDeviceGetAttribute(self, value, attribute, _device):
        value._obj.value = {75: 8, 76: 6, 16: 28}[attribute]
        return 0

    def cuDeviceGetName(self, name, _size, _device):
        name.value = b"Emulated device"
        return 0

    def cuCtxCreate_v2(self, context, _flags, _device):
        context._obj.value = 1
        return 0

    def cuCtxDestroy_v2(self, _context):
        self.size, self.memory = 0, None
        return 0

    def cuModuleLoadData(self, module, _image):
        module._obj.value = 1
        return 0

    def cuModuleGetFunction(self, function, _module, name):
        function._obj.value = (b"assemble", b"solve", b"verify").index(name) + 1
        return 0

    def cuGetErrorName(self, status, name):
        name._obj.value = b"CUDA_ERROR_OUT_OF_MEMORY" if status == 2 else b"CUDA_ERROR_UNKNOWN"
        return 0

    def cuMemGetInfo_v2(self, free, total):
        free._obj.value, total._obj.value = self.free - self.size, self.free
        return 0

    def cuMemAlloc_v2(self, pointer, size):
        self.allocations.append(size.value)
        if self.refuse or size.value > self.free:
            self.refuse = max(0, self.refuse - 1)
            return 2
        # Pages appear with the first access, so a test may reserve more than the host has.
        self.size, self.memory = size.value, None
        pointer._obj.value = self.BASE
        return 0

    def cuMemFree_v2(self, _pointer):
        self.size, self.memory = 0, None
        return 0

    def _bytes(self, address, size):
        offset = address - self.BASE
        assert 0 <= offset and offset + size <= self.size, "access outside the device allocation"
        if self.memory is None:
            # Fresh device memory is not zero. All ones read as NaN.
            self.memory = np.full(self.size, 0xFF, np.uint8)
        return self.memory[offset : offset + size]

    def cuMemcpyHtoD_v2(self, address, host, size):
        self._bytes(address.value, size.value)[:] = np.frombuffer(
            ct.string_at(host.value, size.value), np.uint8
        )
        return 0

    def cuMemcpyDtoH_v2(self, host, address, size):
        target = ct.addressof(host._obj) if hasattr(host, "_obj") else host.value
        ct.memmove(target, self._bytes(address.value, size.value).ctypes.data, size.value)
        return 0

    def cuMemcpyDtoD_v2(self, target, source, size):
        self._bytes(target.value, size.value)[:] = self._bytes(source.value, size.value)
        return 0

    def cuMemsetD32_v2(self, address, value, count):
        self._bytes(address.value, 4 * count.value).view(np.uint32)[:] = value
        return 0

    def cuLaunchKernel(self, kernel, blocks, _y, _z, threads, _by, _bz, _shared, _stream, values, _extra):
        name = ("assemble", "solve", "verify")[kernel.value - 1]
        self.launches.append((name, blocks, threads))
        pointers = [ct.c_uint64.from_address(v).value for v in values]
        numbers = [ct.c_int.from_address(v).value for v in values]
        reach = blocks * threads  # threads past the grid do not exist

        def view(address, dtype, *shape):
            return (
                self._bytes(address, int(np.prod(shape)) * np.dtype(dtype).itemsize)
                .view(dtype)
                .reshape(shape)
            )

        with np.errstate(all="ignore"):
            if name == "assemble":
                groups, n, k, count = numbers[4:]
                out = view(pointers[0], complex, count * n * (n + k))
                matrices = view(pointers[1], complex, count, groups) @ view(
                    pointers[2], float, groups, n * n
                )
                out[: count * n * n][:reach] = matrices.ravel()[:reach]
                out[count * n * n :][:reach] = np.tile(view(pointers[3], float, n * k), count)[:reach]
            elif name == "solve":
                n, k = numbers[2:]
                # Whole warps share the rows, and any number of them serves every order.
                assert blocks <= 65535 and threads % 32 == 0
                self.now += self.cost * blocks
                _eliminate(
                    view(pointers[0], complex, blocks, n, n), view(pointers[1], complex, blocks, n, k)
                )
            else:
                n, k, count = numbers[3:6]
                a = view(pointers[0], complex, count, n, n)
                b, x = (view(address, complex, count, n, k) for address in pointers[1:3])
                scale = _score(a).sum(axis=2)[:, :, None] * np.fmax.reduce(_score(x), axis=1)[
                    :, None
                ] + _score(b)
                wrong = ~(np.isfinite(scale) & (_score(b - a @ x) <= 1e-10 * scale))
                if wrong.ravel()[:reach].any():
                    view(pointers[6], np.uint32, 1)[:] = 1
        return 0


@contextmanager
def emulation(driver):
    """Let cuda.Cuda open the emulated driver. Keep it short: the platform name is patched globally."""
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(cuda.sys, "platform", "win32")
        patch.setattr(cuda.ct, "WinDLL", lambda *_, **__: driver, raising=False)
        yield


@contextmanager
def emulated(**options):
    driver = Driver(**options)
    device = cuda.Cuda()
    with emulation(driver):
        device.__enter__()
    try:
        yield device, driver
    finally:
        device.close()


def test_bundled_ptx():
    ptx = Path(cuda.__file__).with_name("solve.ptx").read_bytes()
    assert all(b".entry " + name + b"(" in ptx for name in (b"assemble", b"solve", b"verify"))
    # The pivot column, the pivot row and its right-hand sides in shared memory, 16 bytes per entry.
    assert ptx.count(b"[%d];" % (16 * cuda.MAX_N)) == 3


def test_cuda_unavailable(monkeypatch):
    monkeypatch.setattr(cuda.sys, "platform", "linux")
    with pytest.raises(cuda.CudaError), cuda.Cuda():
        pytest.fail("Unsupported platform opened a CUDA context")


@pytest.fixture(scope="module", params=["device", "emulation"])
def gpu(request):
    if request.param == "emulation":
        with emulated() as (device, _):
            yield device
        return
    device = cuda.Cuda()
    try:
        device.__enter__()
    except cuda.CudaError as exc:
        if any(name in str(exc) for name in ("cuModuleLoadData", "cuModuleGetFunction")):
            raise
        pytest.skip(str(exc))
    try:
        yield device
    finally:
        device.close()


@pytest.mark.parametrize(
    "n,k",
    [(1, 1), (7, 3), (11, 256), (24, 24), (65, 5), (128, 128), (256, 1), (256, 256)]
    # More columns or right-hand sides than a block has threads.
    + [(300, 32), (33, 512), (512, 1)],
)
def test_batched_solve_with_pivoting(gpu, n, k):
    rng = np.random.default_rng(n * 257 + k)
    size = (3, n, n)
    a = (rng.normal(size=size) + 1j * rng.normal(size=size)).transpose(0, 2, 1)
    if n > 1:
        a[:, 0, 0] = 0
    x = rng.normal(size=(3, n, k)) + 1j * rng.normal(size=(3, n, k))
    b = a @ x
    original = a.copy(), b.copy()
    np.testing.assert_allclose(gpu.solve(a, b), x, atol=1e-10, rtol=1e-10)
    np.testing.assert_array_equal(a, original[0])
    np.testing.assert_array_equal(b, original[1])


def test_chunked_solve_and_reused_storage(gpu, monkeypatch):
    a = np.broadcast_to(np.array([[0, -1j], [2, 3]], dtype=complex), (17, 2, 2))
    b = (1 + 1j) * np.arange(17 * 4).reshape(17, 2, 2)
    monkeypatch.setattr(gpu, "budget", 2 * 3 * 16 * 8)
    np.testing.assert_allclose(gpu.solve(a, b), np.linalg.solve(a, b), atol=1e-12)


@pytest.mark.parametrize(
    "n,k,groups", [(1, 1, 1), (8, 173, 6), (9, 3, 7), (24, 2, 11), (64, 4, 16), (93, 1, 5)]
)
def test_reduced_circuit_assembly_and_chunking(gpu, monkeypatch, n, k, groups):
    rng = np.random.default_rng(660)
    coefficients = (rng.uniform(0.1, 2, (groups, 13)) + 1j * rng.normal(size=(groups, 13))).T
    drive = rng.normal(size=(k, n)).T
    m = rng.normal(size=(groups, n, n))
    stamps = m @ m.transpose(0, 2, 1) + np.eye(n)
    # Keep at most four frequencies in scratch, with non-16-byte input lengths for odd n,k.
    inputs = coefficients.nbytes + drive.nbytes + stamps.nbytes
    monkeypatch.setattr(gpu, "budget", ((inputs + 15) & ~15) + 4 * 2 * 16 * n * (n + k))
    launches = []
    actual = gpu.solve_reduced(coefficients, stamps, drive, lambda: launches.append(1))
    assert len(launches) == 4
    matrices = np.einsum("fg,gij->fij", coefficients, stamps)
    np.testing.assert_allclose(actual, np.linalg.solve(matrices, drive), rtol=1e-11, atol=1e-12)
    with pytest.raises(cuda.CudaError):
        gpu.solve_reduced(coefficients, stamps[:-1], drive)

    def stop():
        raise InterruptedError

    with pytest.raises(InterruptedError):
        gpu.solve_reduced(coefficients, stamps, drive, stop)


def test_invalid_input_and_singular_system(gpu):
    eye = np.eye(3, dtype=complex)[None, ...]
    oversized = np.eye(cuda.MAX_N + 1, dtype=complex)[None, ...]
    for invalid in (eye.real, eye[0], eye[:0], eye[:, :2], oversized, eye * np.nan, eye * 0):
        with pytest.raises(cuda.CudaError):
            gpu.solve(invalid, invalid)
    with pytest.raises(cuda.CudaError):
        gpu.solve(eye, eye[:, :, :0])
    rank_one = np.full((1, 3, 3), 1 + 3j)
    with pytest.raises(cuda.CudaError):
        gpu.solve(rank_one, rank_one)
    np.testing.assert_array_equal(gpu.solve(eye, eye), eye)


def test_grounded_network_with_quiet_nodes(gpu):
    # The branches connect to the same source but only one draws current per RHS.
    y = np.array([0.001 + 0.03j, 43 - 19j, 7 + 3j])
    a = np.zeros((4, 4), dtype=complex)
    a[0, 0] = y.sum() + 1e-4j
    a[1:, 1:] = np.diag(y)
    a[0, 1:] = a[1:, 0] = -y
    b = np.vstack((-np.ones(3), np.eye(3))).astype(complex)
    x = gpu.solve(a[None], b[None])[0]
    np.testing.assert_allclose(x[1:] - x[0], np.diag(1 / y), atol=1e-10)


def test_residual_rejects_wrong_off_diagonal(gpu, monkeypatch):
    launch = gpu._launch

    def bypass_solver(kernel, *args):
        if kernel is not gpu.kernel:
            launch(kernel, *args)

    # Skipping elimination leaves a finite identity as X, with correct diagonal in AX.
    monkeypatch.setattr(gpu, "_launch", bypass_solver)
    b = np.eye(4, dtype=complex)[None, ...]
    a = b.copy()
    a[0, 2, 1] = 0.001j
    with pytest.raises(cuda.CudaError, match="잔차"):
        gpu.solve(a, b)


@pytest.mark.parametrize(
    "free,budget", [(10240 * MIB, 6144 * MIB), (1024 * MIB, 512 * MIB), (600 * MIB, 256 * MIB)]
)
def test_scratch_budget_follows_free_device_memory(free, budget):
    with emulated(free=free) as (gpu, _):
        assert gpu.budget == budget


def test_launch_keeps_to_the_grid_and_to_32_bit_indices():
    with emulated(free=2**41) as (gpu, driver):
        a = np.full((70000, 1, 1), 2 + 0j)
        b = np.arange(70000, dtype=complex).reshape(-1, 1, 1)
        np.testing.assert_array_equal(gpu.solve(a, b), b / 2)
        assert [blocks for name, blocks, _ in driver.launches if name == "solve"] == [65535, 4465]
        # 68 GiB of scratch would fit this budget, but the kernels count entries in an int.
        step, first = gpu._reserve(10**6, 256, 256)
        assert step == (2**31 - 128) // (256 * 512) < 65535 and first == 64
        # Per byte the largest systems take twice the time, so that their first launch has half the bytes.
        assert gpu._reserve(10**6, 512, 512) == ((2**31 - 128) // (512 * 1024), 8)


def test_out_of_memory_halves_the_scratch_and_then_gives_up(monkeypatch):
    monkeypatch.setattr(cuda, "_BATCH_BYTES", 64 * 1024)
    rng = np.random.default_rng(5)
    a = rng.normal(size=(600, 8, 8)) + 1j * rng.normal(size=(600, 8, 8))
    b = rng.normal(size=(600, 8, 2)) + 0j
    with emulated() as (gpu, driver):
        gpu.budget = MIB
        driver.refuse = 2
        np.testing.assert_allclose(gpu.solve(a, b), np.linalg.solve(a, b), rtol=1e-9, atol=1e-12)
        assert gpu.budget == MIB // 4 and driver.allocations == [1047044, 522244, 261124]
        driver.refuse = 99
        wide = np.concatenate((b, b, b, b), axis=2)
        with pytest.raises(cuda.CudaError, match="OUT_OF_MEMORY"):
            gpu.solve(a, wide)
        assert gpu.budget == 2 * cuda._BATCH_BYTES and not gpu.capacity
        driver.refuse = 0
        np.testing.assert_allclose(gpu.solve(a, wide), np.linalg.solve(a, wide), rtol=1e-9, atol=1e-12)


def test_engine_recomputes_on_the_cpu_when_the_device_is_out_of_memory():
    rng = np.random.default_rng(6)
    a = rng.normal(size=(40, 6, 6)) + 1j * rng.normal(size=(40, 6, 6))
    b = rng.normal(size=(40, 6, 3)) + 0j
    driver = Driver()
    driver.refuse = 99
    warnings = []
    with ExitStack() as stack:
        with emulation(driver):
            engine = solver.Engine(stack, "cuda", 2, warnings)
        assert engine.device == "Emulated device"
        np.testing.assert_allclose(engine.solve(a, b), np.linalg.solve(a, b))
        assert not engine.gpu_count and engine.count == 40 and "OUT_OF_MEMORY" in warnings[0]
        driver.refuse = 0
        np.testing.assert_allclose(engine.solve(a, b), np.linalg.solve(a, b), rtol=1e-9, atol=1e-12)
        assert engine.gpu_count == 40 and engine.count == 80


def test_a_lost_device_leaves_the_results_of_the_cpu():
    # After a launch timeout every driver call returns that error, also the one that closes the context.
    a = np.broadcast_to(np.array([[0, -1j], [2, 3]], dtype=complex), (40, 2, 2))
    b = (1 + 1j) * np.arange(40 * 4).reshape(40, 2, 2)
    driver = Driver()
    warnings = []
    with ExitStack() as stack:
        with emulation(driver):
            engine = solver.Engine(stack, "cuda", 2, warnings)
        for name in ("cuMemAlloc_v2", "cuCtxDestroy_v2"):
            setattr(driver, name, lambda *_: 702)
        x = engine.solve(a, b)
    np.testing.assert_array_equal(x, np.linalg.solve(a, b))
    assert not engine.gpu_count and len(warnings) == 1


def test_device_and_threads_share_the_systems_by_their_speed(monkeypatch):
    rng = np.random.default_rng(8)
    a = rng.normal(size=(400, 24, 24)) + 1j * rng.normal(size=(400, 24, 24))
    b = rng.normal(size=(400, 24, 3)) + 0j
    exact = np.linalg.solve(a, b)
    monkeypatch.setattr(solver, "_share", lambda n: 8)
    driver, pace = Driver(), {"cpu": 0.0}
    launch, host = driver.cuLaunchKernel, solver._cpu

    def launched(kernel, blocks, *rest):
        if kernel.value == 2:
            time.sleep(pace["device"] * blocks)
        return launch(kernel, blocks, *rest)

    def solved(a, b):
        time.sleep(pace["cpu"] * len(a))
        return host(a, b)

    monkeypatch.setattr(driver, "cuLaunchKernel", launched)
    monkeypatch.setattr(solver, "_cpu", solved)
    with ExitStack() as stack:
        with emulation(driver):
            engine = solver.Engine(stack, "auto", 2, [])
        # Seconds per system. Two threads work at a time.
        for pace["device"], pace["cpu"], low, high in ((2e-3, 1e-3, 10, 190), (1e-4, 4e-3, 210, 400)):
            engine.split.clear()
            before = engine.gpu_count
            np.testing.assert_allclose(engine.solve(a, b), exact, rtol=1e-9, atol=1e-12)
            assert engine.gpu_count - before == 200
            np.testing.assert_allclose(engine.solve(a, b), exact, rtol=1e-9, atol=1e-12)
            assert low < engine.gpu_count - before - 200 < high  # 80 and 360 without the real solves
        # A single system is not worth a launch, and a failed part is solved by the threads.
        engine.split.clear()
        before = engine.gpu_count
        engine.solve(a[:1], b[:1])
        driver.refuse, engine.gpu.budget = 99, 2 * cuda._BATCH_BYTES
        wide = np.broadcast_to(a @ np.ones((24, 200)), (400, 24, 200))
        np.testing.assert_allclose(engine.solve(a, wide), np.ones((400, 24, 200)), rtol=1e-9)
        assert engine.gpu_count == before and "CPU 재계산" in engine.warnings[0]


def test_a_rejected_frequency_sends_only_its_block_to_the_cpu():
    # The last pivot of the last matrix is within the rounding of a matrix of order 8.
    weights = np.ones((1500, 2), complex)
    weights[-1, 1] = 1e-16
    last = np.diag(np.eye(8)[-1])
    system = SimpleNamespace(
        coefficients=weights, stamps=np.stack((np.eye(8) - last, last)), drive=np.eye(8)[:, :2]
    )
    warnings, polls = [], []
    with ExitStack() as stack:
        with emulation(Driver()):
            engine = solver.Engine(stack, "cuda", 2, warnings, lambda: polls.append(None))
        z = solver._response(engine, system, lambda: None)
    np.testing.assert_allclose(z, np.broadcast_to(np.eye(2), (1500, 2, 2)))
    assert engine.gpu_count == 1024 and engine.count == 1500 and len(warnings) == 1
    # Once per launch, and once per share of the block that the CPU computes again.
    assert len(polls) >= 2


def test_launch_size_follows_the_time_a_launch_takes(monkeypatch):
    # 256 bytes of scratch per system: the first launch takes 64 of them.
    monkeypatch.setattr(cuda, "_BATCH_BYTES", 32 * 256)
    a = np.broadcast_to(np.array([[0, -1j], [2, 3]], dtype=complex), (4000, 2, 2))
    b = (1 + 1j) * np.arange(4000 * 4).reshape(4000, 2, 2)
    with emulated() as (gpu, driver):
        monkeypatch.setattr(cuda, "perf_counter", lambda: driver.now)

        def sizes():
            return [blocks for name, blocks, _ in driver.launches if name == "solve"]

        driver.cost = 1 / 8192
        gpu.solve(a, b)
        # Doubled while a launch stays under 0.1 s: 1,024 systems take 0.125 s.
        assert sizes() == [64, 128, 256, 512, 1024, 1024, 992]
        driver.launches.clear()
        driver.cost = 1 / 128
        np.testing.assert_allclose(gpu.solve(a, b), np.linalg.solve(a, b), atol=1e-9)
        # 64 systems take 0.5 s, so the next launches take 0.25 s each.
        assert sizes()[:2] == [64, 32] and set(sizes()[1:]) == {32}


def test_analysis_on_the_emulated_device_matches_the_cpu(monkeypatch):
    driver = Driver()
    enter = cuda.Cuda.__enter__

    def opened(self):
        with emulation(driver):
            return enter(self)

    monkeypatch.setattr(cuda.Cuda, "__enter__", opened)
    hz = np.geomspace(1e5, 1e9, 31)
    device = analyze(demo_path(), hz, backend="cuda")
    host = analyze(demo_path(), hz, backend="cpu")
    np.testing.assert_allclose(device.z, host.z, rtol=1e-8, atol=1e-12 * abs(host.z).max())
    assert not any("CUDA" in text for text in device.warnings)
    assert device.details[-2].endswith("Emulated device")
    assert host.details[-1].startswith("CPU 추출") and host.details[-1].endswith("· CPU")
    assert {name for name, *_ in driver.launches} == {"assemble", "solve", "verify"}

    def systems(result):
        line = re.fullmatch(r"CUDA로 계산한 선형계 ([\d,]+)/([\d,]+)개", result.details[-1])
        return [int(text.replace(",", "")) for text in line.groups()]

    done, total = systems(device)
    assert done == total >= 5 * len(hz)
    # Left to itself the program gives the threads a part of them.
    both = analyze(demo_path(), hz)
    np.testing.assert_allclose(both.z, host.z, rtol=1e-8, atol=1e-12 * abs(host.z).max())
    assert 0 < systems(both)[0] < systems(both)[1] == total
    # A device for three unknowns solves the S conversion alone. The sparse plane coupling counts too.
    monkeypatch.setattr(solver, "MAX_N", 3)
    monkeypatch.setattr(solver, "DENSE", 3)
    assert systems(analyze(demo_path(), hz, backend="cuda")) == [len(hz), total]
