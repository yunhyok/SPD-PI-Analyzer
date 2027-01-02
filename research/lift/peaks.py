"""Resonance positions of a board: exact and program on a dense sweep. python peaks.py NAME f0 f1 n TREE [TREE..] (GHz)"""
import os, sys, time
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1"); os.environ.setdefault("OMP_NUM_THREADS", "1")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import multiprocessing
import all33, numpy as np, tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
name, f0, f1, n, *trees = sys.argv[1:]
hz = np.linspace(float(f0), float(f1), int(n)) * 1e9
CACHE = Path(tempfile.gettempdir()) / "lift_peaks"; CACHE.mkdir(exist_ok=True)
def exact(part):
    from exact2 import Model
    return Model(all33.board(name), all33.cases.H).solve(part)
def prog(tree):
    """TREE[:SCALE of the pitch][:module.NAME=value..]"""
    tree, *labels = tree.split(":")
    sys.path.insert(0, os.path.abspath(tree))
    import importlib
    from pi_analyzer.api import analyze
    from pi_analyzer import mesh as M
    import boards2
    for label in labels:
        if "=" in label:
            (mod, name_), value = label.split("=")[0].rsplit(".", 1), eval(label.split("=")[1])
            m = importlib.import_module("pi_analyzer." + mod)
            assert hasattr(m, name_), label
            setattr(m, name_, value)
        elif label:
            M.spacing = lambda *a, old=M.spacing, s=float(label): old(*a) * s
    path = Path(tempfile.mkdtemp()) / "b.spd"; path.write_text(boards2.spd(all33.board(name)))
    full = np.unique(np.r_[np.geomspace(1e5, 3e9, 61), hz])
    z = analyze(path, full, backend="cpu", workers=1, mesh=os.environ.get("MESH", "adaptive")).z
    return z[np.searchsorted(full, hz)]
if __name__ == "__main__":
    f = CACHE / f"{name}_{f0}_{f1}_{n}.npy"
    # One process per tree: the package of a tree stays loaded in its worker.
    with ProcessPoolExecutor(3, mp_context=multiprocessing.get_context('spawn'), max_tasks_per_child=1) as pool:
        if not f.exists():
            np.save(f, np.concatenate(list(pool.map(exact, np.array_split(hz, 3)))))
        r = np.load(f)
        zs = list(pool.map(prog, trees))
    for label, z in (("exact", r), *zip(trees, zs)):
        out = []
        for p in range(z.shape[1]):
            a = abs(z[:, p, p]); k = [i for i in range(1, len(a) - 1) if a[i] > a[i - 1] and a[i] > a[i + 1]]
            for i in k:
                y = np.log(a[i - 1:i + 2]); d = 0.5 * (y[0] - y[2]) / (y[0] - 2 * y[1] + y[2])
                out.append(f"P{p+1} {(hz[i] + d * (hz[1] - hz[0]))/1e6:8.2f} MHz {a[i]:7.3f}")
        print(f"{os.path.basename(label):8s}", "; ".join(out))
