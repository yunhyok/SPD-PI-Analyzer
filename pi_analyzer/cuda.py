"""Batched complex128 solves via the Windows CUDA driver and bundled PTX."""

import ctypes as ct
import sys
from contextlib import suppress
from pathlib import Path
from threading import get_ident
from time import perf_counter

import numpy as np

MAX_N = 512  # length of the shared arrays in solve.cu
_BATCH_BYTES = 128 * 1024**2


class CudaError(RuntimeError):
    """Caller can retry on the CPU without reassembling the original matrices."""

    status = 0  # CUresult of the driver call that failed


class Cuda:
    """Keep the private device context on one thread for the full sweep."""

    def __init__(self):
        self.context = ct.c_void_p()
        self.assemble = ct.c_void_p()
        self.kernel = ct.c_void_p()
        self.verify = ct.c_void_p()
        self.buffer = ct.c_uint64()
        self.capacity = 0

    def _call(self, name, *args):
        try:
            status = getattr(self.lib, name)(*args)
        except (AttributeError, OSError, ct.ArgumentError) as exc:
            raise CudaError(f"CUDA {name} 호출 실패") from exc
        if status:
            reason = ct.c_char_p()
            self.lib.cuGetErrorName(status, ct.byref(reason))
            label = reason.value.decode(errors="replace") if reason.value else str(status)
            error = CudaError(f"{name} · {label}")
            error.status = status
            raise error

    def __enter__(self):
        if self.context:
            raise CudaError("CUDA 컨텍스트 중복 사용")
        if sys.platform != "win32":
            raise CudaError("Windows NVIDIA 드라이버 필요")
        try:
            self.lib = ct.WinDLL("nvcuda.dll", winmode=0x800)  # System32 only
            ptx = Path(__file__).with_name("solve.ptx").read_bytes()
        except OSError as exc:
            raise CudaError("NVIDIA 드라이버 또는 solve.ptx 없음") from exc
        self._call("cuInit", 0)
        count = ct.c_int()
        self._call("cuDeviceGetCount", ct.byref(count))
        candidates = []
        for i in range(count.value):
            device, major, minor, sms = (ct.c_int() for _ in range(4))
            self._call("cuDeviceGet", ct.byref(device), i)
            for value, attribute in ((major, 75), (minor, 76), (sms, 16)):
                self._call("cuDeviceGetAttribute", ct.byref(value), attribute, device)
            if (major.value, minor.value) >= (7, 5):
                candidates.append((sms.value, device.value))
        if not candidates:
            raise CudaError("CUDA 연산 능력 7.5 이상 GPU 없음")
        index = max(candidates)[1]
        name = ct.create_string_buffer(256)
        self._call("cuDeviceGetName", name, len(name), index)
        self.name = name.value.decode(errors="replace")
        self.owner = get_ident()
        self._call("cuCtxCreate_v2", ct.byref(self.context), 0, index)
        try:
            module = ct.c_void_p()
            self._call("cuModuleLoadData", ct.byref(module), ptx)
            self._call("cuModuleGetFunction", ct.byref(self.assemble), module, b"assemble")
            self._call("cuModuleGetFunction", ct.byref(self.kernel), module, b"solve")
            self._call("cuModuleGetFunction", ct.byref(self.verify), module, b"verify")
            free, total = ct.c_size_t(), ct.c_size_t()
            self._call("cuMemGetInfo_v2", ct.byref(free), ct.byref(total))
        except CudaError:
            self.close()
            raise
        # Most of the free device memory, less a reserve for the desktop, never under the old fixed size.
        self.budget = max(2 * _BATCH_BYTES, min(free.value * 6 // 10, free.value - 512 * 1024**2))
        return self

    def close(self):
        if self.context:
            # Destroying this context releases its module and scratch buffer too.
            context, self.context = self.context, ct.c_void_p()
            self.capacity = 0
            # After a launch that timed out every call returns its error, this one too. The CPU has solved
            # those systems again, so the results must not get lost here.
            with suppress(CudaError):
                self._call("cuCtxDestroy_v2", context)

    def __exit__(self, *_):
        self.close()

    def _reserve(self, count, n, k, extra=0):
        """Systems that one launch may hold, and how many of them the first launch takes."""
        if not self.context or self.owner != get_ident():
            raise CudaError("현재 스레드에 활성 CUDA 컨텍스트 없음")
        # Untouched A/B, elimination scratch A/B and one verification flag.
        per_matrix = 2 * 16 * n * (n + k)
        while True:
            # A launch has one block per system, and the kernels index its entries with 32-bit integers.
            step = min(count, 65535, (self.budget - extra) // per_matrix, (2**31 - 128) // (n * (n + k)))
            if step <= 0:
                raise CudaError("CUDA 작업 메모리 한도 초과")
            size = extra + step * per_matrix + 4
            if size <= self.capacity:
                break
            if self.capacity:
                self._call("cuMemFree_v2", self.buffer)
                self.capacity = 0
            try:
                self._call("cuMemAlloc_v2", ct.byref(self.buffer), ct.c_size_t(size))
            except CudaError as exc:
                # Another program took the memory in between. Halve the request, down to the old size.
                if exc.status != 2 or self.budget <= 2 * _BATCH_BYTES:
                    raise
                self.budget = max(2 * _BATCH_BYTES, self.budget // 2)
            else:
                self.capacity = size
                break
        # Nothing is timed yet, and the time per byte grows with the order. 256 MiB of systems with
        # n = k = 512 would keep a slow device busy for the two seconds of the display watchdog.
        first = 2 * _BATCH_BYTES * 512 // max(512, n + k)
        return step, min(step, max(1, (first - extra) // per_matrix))

    def _paced(self, count, step, size, check=None):
        """Slices of the systems, one launch each. A launch grows while quick and shrinks once slow."""
        start = 0
        while start < count:
            if check:
                check()
            block = slice(start, min(count, start + size))
            began = perf_counter()
            yield block
            elapsed = perf_counter() - began
            start = block.stop
            # The display watchdog of Windows resets a device that stays busy for two seconds.
            if elapsed > 0.25:
                size = max(1, int(size * 0.25 / elapsed))
            elif elapsed < 0.1:
                size = min(step, 2 * size)

    def _upload(self, address, array):
        data = np.ascontiguousarray(array)
        self._call("cuMemcpyHtoD_v2", address, ct.c_void_p(data.ctypes.data), ct.c_size_t(data.nbytes))

    def solve(self, a: np.ndarray, b: np.ndarray) -> np.ndarray:
        """Solve AX=B for batches (f,n,n) and (f,n,k), with 1 ≤ n,k ≤ MAX_N."""
        if not (
            all(isinstance(v, np.ndarray) and v.ndim == 3 and v.dtype == np.complex128 for v in (a, b))
            and a.shape[:2] == b.shape[:2]
            and len(a)
            and 1 <= b.shape[2] <= MAX_N
            and 1 <= a.shape[1] == a.shape[2] <= MAX_N
        ):
            raise CudaError(f"CUDA 입력 오류 · complex128, 최대 {MAX_N}차 정방 행렬 필요")
        n, k = b.shape[1:]
        result = np.empty(b.shape, dtype=np.complex128)
        for block in self._paced(len(a), *self._reserve(len(a), n, k)):
            self._upload(self.buffer, a[block])
            self._upload(ct.c_uint64(self.buffer.value + a[block].nbytes), b[block])
            self._solve(self.buffer, result[block])
        return result

    def solve_reduced(
        self, coefficients: np.ndarray, stamps: np.ndarray, drive: np.ndarray, check=None
    ) -> np.ndarray:
        """Solve (sum_g coefficients[f,g] * stamps[g]) X[f] = drive directly on device.

        `check` runs before every launch and may raise to stop a long sweep.
        """
        if not (
            isinstance(coefficients, np.ndarray)
            and coefficients.dtype == np.complex128
            and coefficients.ndim == 2
            and len(coefficients)
            and isinstance(stamps, np.ndarray)
            and stamps.dtype == np.float64
            and stamps.ndim == 3
            and isinstance(drive, np.ndarray)
            and drive.dtype == np.float64
            and drive.ndim == 2
            and 0 < coefficients.shape[1] == len(stamps)
            and 1 <= drive.shape[1] <= MAX_N
            and 1 <= drive.shape[0] == stamps.shape[1] == stamps.shape[2] <= MAX_N
        ):
            raise CudaError("CUDA 축소 회로의 계수, 소자 행렬, 입력 전류 확인 필요")
        count, groups = coefficients.shape
        n, k = drive.shape
        # Align the double2 workspace after the two real-valued inputs.
        extra = (coefficients.nbytes + stamps.nbytes + drive.nbytes + 15) & ~15
        pace = self._reserve(count, n, k, extra)
        matrices = ct.c_uint64(self.buffer.value + coefficients.nbytes)
        current = ct.c_uint64(matrices.value + stamps.nbytes)
        primary = ct.c_uint64(self.buffer.value + extra)
        self._upload(self.buffer, coefficients)
        self._upload(matrices, stamps)
        self._upload(current, drive)
        result = np.empty((count, n, k), dtype=np.complex128)
        for block in self._paced(count, *pace, check):
            x = result[block]
            weights = ct.c_uint64(self.buffer.value + block.start * groups * 16)
            self._launch(
                self.assemble,
                (len(x) * n * max(n, k) + 127) // 128,
                128,
                primary,
                weights,
                matrices,
                current,
                ct.c_int(groups),
                ct.c_int(n),
                ct.c_int(k),
                ct.c_int(len(x)),
            )
            self._solve(primary, x)
        return result

    def _launch(self, kernel, blocks, threads, *values):
        args = (ct.c_void_p * len(values))(*(ct.addressof(v) for v in values))
        self._call("cuLaunchKernel", kernel, blocks, 1, 1, threads, 1, 1, 0, None, args, None)

    def _solve(self, primary, x):
        matrix_bytes = len(x) * x.shape[1] ** 2 * 16
        size = matrix_bytes + x.nbytes
        rhs = ct.c_uint64(primary.value + matrix_bytes)
        work = ct.c_uint64(primary.value + size)
        output = ct.c_uint64(rhs.value + size)
        flag = ct.c_uint64(work.value + size)
        self._call("cuMemcpyDtoD_v2", work, primary, ct.c_size_t(size))
        self._call("cuMemsetD32_v2", flag, 0, ct.c_size_t(1))
        count, n, k = map(ct.c_int, x.shape)
        threads = 128 if max(n.value, k.value) <= 64 else 256
        self._launch(self.kernel, len(x), threads, work, output, n, k)
        self._launch(self.verify, (x.size + 127) // 128, 128, primary, rhs, output, n, k, count, flag)
        failed = ct.c_int()
        self._call("cuMemcpyDtoH_v2", ct.byref(failed), flag, ct.c_size_t(4))
        if failed.value:
            raise CudaError("CUDA 수치 특이행렬 또는 잔차 검증 실패")
        self._call("cuMemcpyDtoH_v2", ct.c_void_p(x.ctypes.data), output, ct.c_size_t(x.nbytes))
