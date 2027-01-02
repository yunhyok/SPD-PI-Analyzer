"""Synthetic boards with many vias, ports and capacitors: time, memory, rounds of the GND reduction, passivity.

    python research/shared/gen_spd.py boards base8 p96                     boards of 98 to 912 vias (VARIANTS there)
    python research/shared/gen_board.py --out boards/l8r2p16.spd --layers SGPPGPPGS --rails 2 --ports 16 --seed 3
    python research/shared/gen_board.py --out boards/r8p160.spd --rails 8 --ports 160 --seed 5        3000 vias
    python research/lift/syn.py TREE OUTDIR BOARD.spd ..                   env PROCS (3), MESH, POINTS (41), LOW (1e3)
    python research/lift/syn.py compare OUTDIR OUTDIR                      change of |Zii| from the first to the second
"""
import os, resource, sys, time
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1"); os.environ.setdefault("OMP_NUM_THREADS", "1")
sys.dont_write_bytecode = True
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from pathlib import Path
import numpy as np

def one(args):
    tree, out, path = args
    sys.path.insert(0, tree)
    from pi_analyzer.api import analyze
    hz = np.geomspace(float(os.environ.get("LOW", "1e3")), 2e9, int(os.environ.get("POINTS", "41")))
    t = time.time(); rounds = []
    def note(_, text, *more):
        if "보강" in text: rounds.append(text.split("변화")[-1].strip())
    name = Path(path).stem
    try:
        r = analyze(path, hz, backend="cpu", workers=1, mesh=os.environ.get("MESH", "adaptive"), progress=note)
    except Exception as exc:
        return f"{name:18s} {type(exc).__name__}: {str(exc)[:150]}"
    seconds = time.time() - t
    top = np.linalg.svd(r.s, compute_uv=False)[:, 0].max()
    np.savez(f"{out}/{name}.npz", hz=hz, z=r.z, seconds=seconds)
    usual = "주파수 설정 없음", "GND 분포 전압", "2.5D 삼각형", "공진 피크"
    odd = "; ".join(w[:60] for w in r.warnings if not w.startswith(usual))
    gb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**20
    return f"{name:10s} {seconds:6.1f} s {gb:5.2f} GB  {r.z.shape[1]:3d} ports  largest singular value of S {top:.9f}  rounds {' '.join(rounds)}  {odd}".rstrip()

if __name__ == "__main__":
    if sys.argv[1] == "compare":
        print("|Zii| of the second against the first, %: median (P90) in 1k-0.1M, 0.1-10 MHz, 10-100 MHz, 0.1-1 GHz, 1-2 GHz")
        for p in sorted(Path(sys.argv[2]).glob("*.npz")):
            q = Path(sys.argv[3]) / p.name
            if not q.exists(): continue
            a, b = np.load(p), np.load(q); hz = a["hz"]
            d = 100 * abs(abs(np.einsum("fii->fi", b["z"])) / abs(np.einsum("fii->fi", a["z"])) - 1)
            cells = []
            for lo, hi in ((0, 1e5), (1e5, 1e7), (1e7, 1e8), (1e8, 1e9), (1e9, 1e12)):
                part = d[(hz >= lo) & (hz < hi)]
                cells.append(f"{np.median(part):6.1f} ({np.percentile(part, 90):6.1f})" if part.size else " " * 15)
            print(f"{p.stem:10s}", "  ".join(cells), f"  {float(a['seconds']):.1f} -> {float(b['seconds']):.1f} s")
    else:
        tree, out = os.path.abspath(sys.argv[1]), sys.argv[2]; os.makedirs(out, exist_ok=True)
        # A fresh process per board, so that its peak memory is its own.
        with ProcessPoolExecutor(int(os.environ.get("PROCS", "3")), mp_context=get_context("spawn"), max_tasks_per_child=1) as pool:
            for line in pool.map(one, [(tree, out, p) for p in sys.argv[3:]]): print(line, flush=True)
