"""Reproducibility of a settled run: the same board, the start grid shifted by fractions of its pitch.

python exp_noise2.py board[,..] [passes=8]

Nothing but the phase of the start grid of mesh.triangulate changes (same outline, contacts, pitch, loop, rule).
Every shift is a complete run of the program's loop with the band response of every pass (rail.run, cached as
out/r_<board>_n<k>.npz; shift 0 is the program's own grid phase 0.5, 0.5 and equals `cur`).
Analysis: ana_noise2.py.
"""
import inspect
import sys

import h
import rail
from h import mesh

SHIFTS = [(0.5, 0.5), (0.2, 0.5), (0.5, 0.2), (0.8, 0.35), (0.35, 0.8)]


def shifted(shift):
    src = inspect.getsource(h.TRI0)
    a = "np.arange(xmin + h / 2, xmax, h), np.arange(ymin + h / 2, ymax, h)"
    assert a in src
    src = src.replace(a, f"np.arange(xmin + h * {shift[0]}, xmax, h), np.arange(ymin + h * {shift[1]}, ymax, h)")
    ns = dict(mesh.__dict__)
    exec(compile(src, "<shifted triangulate>", "exec"), ns)
    return ns["triangulate"]


if __name__ == "__main__":
    passes = int(sys.argv[2]) if len(sys.argv) > 2 else 8
    for name in sys.argv[1].split(","):
        case = h.load(name)
        for k, shift in enumerate(SHIFTS):
            mesh.triangulate = shifted(shift)
            try:
                d = rail.run(case, f"n{k}", passes=passes, budget=None)
            finally:
                mesh.triangulate = h.TRI0
            r = case.jobs[0].name
            print(f"{name:9s} shift {shift} cells {int(d[f'cells_{r}'][0])}->{int(d[f'cells_{r}'][-1])} changes% " + " ".join("-" if c != c else f"{100 * c:.2f}" for c in d[f"change_{r}"]), flush=True)
