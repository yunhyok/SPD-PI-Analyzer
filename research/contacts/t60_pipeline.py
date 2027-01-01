"""Pipeline level: api.analyze on small boards (vb.py of the earlier verifier), candidates inside the repository code.

  a   v0.4.0 as it is
  b1  lands meshed as rings of n tied vertices (harness.ringed around pi_analyzer.mesh.triangulate), wells() off
  b2  the same rings with wells() on
  ref every land resolved by 48 vertices per ring, graded by 13 % (vh.rings), wells() off, uniform mesh at scale 0.5 / 0.25
The reference shares the 2.5D model and the solver with the candidates; only the contact model and the mesh differ.
Port values: R = Re Z_ii at 100 kHz, L = Im Z_ii / (2 pi f) at 200 MHz (above the capacitors, below the plane resonances).
usage: python t60_pipeline.py board [board ...]
"""
import sys
import time

import numpy as np

import harness  # puts base/ first on sys.path
import vb
import vh

HZ = np.array([1e5, 2e8])


class Runner(vh.Runner):
    spec = None

    def _tri(self, polygon, pitch, contacts, seeds=None, clear=None):
        if self.spec is None or clear is None or not len(contacts):
            return super()._tri(polygon, pitch, contacts, seeds, clear)
        clear = np.broadcast_to(np.asarray(clear, float), (len(contacts),))
        return harness.ringed(polygon, pitch * self.scale, np.asarray(contacts, float), seeds, clear, self.spec, tri=vh.TRI)


def values(r):
    z = np.einsum("fii->fi", r.z)
    return z[0].real * 1e3, z[1].imag / (2 * np.pi * HZ[1]) * 1e12  # mOhm, pH


run = Runner()
for name in sys.argv[1:]:
    text, _ = vb.ALL[name]()
    path = vh.write(name, text)
    rows = []
    once = (1.0, 0)  # a refinable graph without refinement passes: wells() and the land radii, on the first mesh
    for label, spec, wells_off, mode, scale in (
        ("ref 0.25", None, True, once, 0.25), ("ref 0.5", None, True, once, 0.5),
        ("a uniform (v0.3.0 rule)", None, False, "uniform", 1.0), ("a first mesh", None, False, once, 1.0),
        ("a adaptive", None, False, "adaptive", 1.0), ("a fine", None, False, "fine", 1.0),
        ("b1 n=8 first mesh", (8, 2.0, 0), True, once, 1.0), ("b1 n=8 adaptive", (8, 2.0, 0), True, "adaptive", 1.0), ("b1 n=8 fine", (8, 2.0, 0), True, "fine", 1.0),
        ("b2 n=8 first mesh", (8, 2.0, 0), False, once, 1.0), ("b2 n=8 adaptive", (8, 2.0, 0), False, "adaptive", 1.0), ("b2 n=8 fine", (8, 2.0, 0), False, "fine", 1.0),
        ("b2 n=8+ring adaptive", (8, 2.0, 1), False, "adaptive", 1.0),
    ):
        run.spec = spec
        t = time.perf_counter()
        try:
            r = run.run(path, HZ, mode if isinstance(mode, str) else None, scale, None if isinstance(mode, str) else mode, rings=wells_off)
        except Exception as exc:
            print(f"{name:9s} {label:22s} failed: {type(exc).__name__} {str(exc)[:120]}")
            continue
        rows.append((label, *values(r), vh.cells(r), vh.passes(r), vh.told(r), time.perf_counter() - t))
    ref_r, ref_l = rows[0][1], rows[0][2]
    print(f"{name}: ports {len(ref_r)}; reference R [mOhm] {np.round(ref_r, 3)}  L [pH] {np.round(ref_l, 1)}")
    for label, res, ind, cells, passes, told, seconds in rows:
        er, el = 100 * (res / ref_r - 1), 100 * (ind / ref_l - 1)
        print(f"  {label:24s} R % " + " ".join(f"{x:+6.2f}" for x in er) + "   L % " + " ".join(f"{x:+6.2f}" for x in el)
              + f"   | dR uOhm " + " ".join(f"{1e3*x:+6.1f}" for x in res - ref_r) + "  dL pH " + " ".join(f"{x:+6.2f}" for x in ind - ref_l)
              + f"  | cells {cells[0]}+{cells[1]} passes {passes}{' (tolerance not reached)' if told else ''} {seconds:.1f} s")
    sys.stdout.flush()
