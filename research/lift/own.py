"""Boards that were not used while lift was written, against the exact modal solutions: python research/lift/own.py SETS TREE [TREE ..]   (SETS like 1,2,7; 3 processes)
A tree may carry constants: TREE:module.NAME=value. References are cached in own/."""
import os, sys, tempfile, time
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from pathlib import Path
HERE = Path(__file__).resolve().parent
M = str(HERE / "modal")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1"); os.environ.setdefault("OMP_NUM_THREADS", "1")
sys.dont_write_bytecode = True
import numpy as np
CWD = os.environ.setdefault("OWN_CWD", os.getcwd())

def module(k):
    sys.path.insert(0, M); os.chdir(M)
    return __import__(f"own{k}")

def exact(args):
    k, name = args
    path = HERE / "own" / f"exact_{k}_{name}.npz"
    if not path.exists():
        m = module(k); import mk
        r = getattr(m, "ref", mk.reference)(m.B[name], m.hz)
        np.savez(path, z=r, hz=m.hz)
    d = np.load(path)
    return d["hz"], d["z"]

def prog(args):
    k, name, spec = args
    tree, *sets = spec.split(":")
    m = module(k); import mk
    sys.path.insert(0, os.path.abspath(os.path.join(CWD, tree)))
    import importlib
    from pi_analyzer.api import analyze
    for s in sets:
        where, value = s.split("="); mod, const = where.rsplit(".", 1)
        setattr(importlib.import_module("pi_analyzer." + mod), const, float(value) if "." in value or "e" in value else int(value))
    path = Path(tempfile.mkdtemp()) / "b.spd"
    path.write_text(mk.spd(m.B[name]), encoding="ascii")
    t = time.time()
    try:
        r = analyze(path, m.hz, backend="cpu", workers=1, mesh=os.environ.get("MESH", "adaptive"))
    except Exception as exc:
        return f"{type(exc).__name__} {exc}"[:150], 0
    return r.z, time.time() - t

if __name__ == "__main__":
    only = os.environ.get("ONLY", "").split(",") if os.environ.get("ONLY") else None
    todo = [(k, name) for k in sys.argv[1].split(",") for name in module(k).B if only is None or name in only]
    from mk import meas
    with ProcessPoolExecutor(3, mp_context=get_context("spawn"), max_tasks_per_child=1) as pool:
        refs = dict(zip(todo, pool.map(exact, todo)))
        jobs = [(k, name, t) for k, name in todo for t in sys.argv[2:]]
        got = dict(zip(jobs, pool.map(prog, jobs)))
    for k, name in todo:
        hz, r = refs[k, name]; m = meas(r, r, hz)
        print(f"{name:18s} exact {'':92s} R {m[1][0]:7.3f} L {m[1][1]:7.1f}")
        for t in sys.argv[2:]:
            z, sec = got[k, name, t]; label = os.path.basename(t)[:12]
            if isinstance(z, str): print(f"{'':12s} {label:5s} {z}"); continue
            m = meas(z, r, hz); s = "  ".join(" ".join(f"{a:6.2f}/{p:5.0f}" for a, p in m[0][i:i + 4]) for i in (0, 4))
            print(f"{'':12s} {label:5s} {s}  R {m[1][0]:7.3f} L {m[1][1]:7.1f}  {sec:.1f} s")
