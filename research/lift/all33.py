"""All 33 boards of one tree against the exact references: python all33.py TREE OUTDIR [NAME ..]   (3 processes)
python all33.py table OUTDIR [OUTDIR ..]   one line per board: open and closed (or matrix) median/P90 in the four bands
"""
import os, sys, tempfile, time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1"); os.environ.setdefault("OMP_NUM_THREADS", "1")
sys.dont_write_bytecode = True
REPO = Path(__file__).resolve().parents[1]
REFS2 = str(REPO / "lift" / "refs2")
sys.path[:0] = [REFS2, f"{REPO}/multilayer", f"{REPO}/lift"]
import numpy as np
import bench, bench2, boards2, cases
from cases2 import TODO2

OLD = bench.todo()

def board(name):
    return OLD[name]() if name in OLD else TODO2[name]()

def ref(name):
    return bench.ref(name) if name in OLD else bench2.ref(name)

def one(args):
    tree, out, name = args
    sys.path.insert(0, tree)
    from pi_analyzer.api import analyze
    hz = ref(name)[0]
    path = Path(tempfile.mkdtemp()) / "b.spd"
    path.write_text(boards2.spd(board(name)))
    t = time.time()
    try:
        r = analyze(path, hz, backend="cpu", workers=1, mesh=os.environ.get("MESH", "adaptive"))
    except Exception as exc:
        return f"{name}: {type(exc).__name__} {exc}"
    usual = "주파수 설정 없음", "GND 분포 전압 해석", "2.5D 삼각형 메시", "공진 피크"
    odd = [w for w in r.warnings if not w.startswith(usual)]
    np.savez(f"{out}/{name}.npz", hz=hz, z=r.z, seconds=time.time() - t)
    return f"{name} {time.time() - t:.1f} s {'; '.join(odd)}"

if __name__ == "__main__":
    if sys.argv[1] == "table":
        for out in sys.argv[2:]:
            print("==", out)
            for name in [*OLD, *TODO2]:
                p = f"{out}/{name}.npz"
                if not os.path.exists(p): continue
                hz, r = ref(name)
                looped = bench2.one_net(board(name))
                row, ((ra, la), (rb, lb)) = bench2.cells(np.load(p)["z"], r, hz, looped)
                part = [" ".join(f"{m:6.2f}/{q:6.1f}" for m, q in row[k:k + 4]) for k in (0, 4)]
                print(f"{name:7s} open {part[0]}  {'closed' if looped else 'matrix'} {part[1]}  R {ra:6.3f}({rb:6.3f}) L {la:6.1f}({lb:6.1f})")
    else:
        tree, out = os.path.abspath(sys.argv[1]), sys.argv[2]
        os.makedirs(out, exist_ok=True)
        names = sys.argv[3:] or [*OLD, *TODO2]
        with ProcessPoolExecutor(3) as pool:
            for line in pool.map(one, [(tree, out, n) for n in names]):
                print(line, flush=True)
