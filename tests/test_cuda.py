"""CPU-only packaging checks plus numerical tests on CUDA-capable Windows hosts."""

from pathlib import Path

import numpy as np
import pytest

from pi_analyzer import cuda


def test_bundled_ptx():
    ptx = Path(cuda.__file__).with_name("solve.ptx").read_bytes()
    assert all(b".entry " + name + b"(" in ptx for name in (b"assemble", b"solve", b"verify"))


def test_cuda_unavailable(monkeypatch):
    monkeypatch.setattr(cuda.sys, "platform", "linux")
    with pytest.raises(cuda.CudaError), cuda.Cuda():
        pytest.fail("Unsupported platform opened a CUDA context")


@pytest.fixture(scope="module")
def gpu():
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
    "n,k", [(1, 1), (7, 3), (11, 256), (24, 24), (65, 5), (128, 128), (256, 1), (256, 256)]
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
    monkeypatch.setattr(cuda, "_BATCH_BYTES", 3 * 16 * 8)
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
    monkeypatch.setattr(cuda, "_BATCH_BYTES", (inputs + 15) // 2 + 4 * 16 * n * (n + k))
    actual = gpu.solve_reduced(coefficients, stamps, drive)
    matrices = np.einsum("fg,gij->fij", coefficients, stamps)
    np.testing.assert_allclose(actual, np.linalg.solve(matrices, drive), rtol=1e-11, atol=1e-12)
    with pytest.raises(cuda.CudaError):
        gpu.solve_reduced(coefficients, stamps[:-1], drive)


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
