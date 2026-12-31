"""Rebuild solve.ptx using nvidia-cuda-nvrtc-cu12==12.0.140 on Windows."""

import ctypes as ct
import os
from pathlib import Path

from nvidia import cuda_nvrtc

source = Path(__file__).resolve().parents[1] / "pi_analyzer" / "solve.cu"
folder = Path(cuda_nvrtc.__file__).parent / "bin"


def check(status):
    if status:
        raise RuntimeError(f"NVRTC error {status}")


with os.add_dll_directory(str(folder)):
    builtins = ct.CDLL(str(folder / "nvrtc-builtins64_120.dll"))
    nvrtc = ct.CDLL(str(folder / "nvrtc64_120_0.dll"))
    program = ct.c_void_p()
    check(nvrtc.nvrtcCreateProgram(ct.byref(program), source.read_bytes(), b"solve.cu", 0, None, None))
    try:
        options = (ct.c_char_p * 2)(b"--gpu-architecture=compute_75", b"--std=c++14")
        status = nvrtc.nvrtcCompileProgram(program, len(options), options)
        size = ct.c_size_t()
        if status:
            check(nvrtc.nvrtcGetProgramLogSize(program, ct.byref(size)))
            log = ct.create_string_buffer(size.value)
            check(nvrtc.nvrtcGetProgramLog(program, log))
            raise RuntimeError(log.value.decode())
        check(nvrtc.nvrtcGetPTXSize(program, ct.byref(size)))
        ptx = ct.create_string_buffer(size.value)
        check(nvrtc.nvrtcGetPTX(program, ptx))
        source.with_suffix(".ptx").write_bytes(ptx.value)
    finally:
        check(nvrtc.nvrtcDestroyProgram(ct.byref(program)))
