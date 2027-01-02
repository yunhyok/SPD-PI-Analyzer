"""Dispersion of P1 on the program's own triangulation: resonance frequencies of a closed rectangle (Neumann).

python disp.py [a_mm=40] [b_mm=20] [top_GHz=6] [er=4]

Mesh: pi_analyzer.mesh.triangulate at the program's start pitch lambda/36 at the top frequency (mesh.spacing), and at
half of it. Generalised eigenproblem K u = k^2 M u with M = lumped (the program), consistent, and their mean.
Exact: k^2 = (m pi / a)^2 + (n pi / b)^2. Printed: relative FREQUENCY error of every mode below the top frequency,
against the 1D estimates -(kh)^2/24 (lumped), +(kh)^2/24 (consistent), and the fitted coefficient c in  df/f = c (kh)^2.
This is outside the track's subject (it belongs to the element track); it only quantifies what the stop rule cannot see.
"""
import sys
import numpy as np
import shapely
from scipy.sparse.linalg import eigsh
import h
from h import mesh
from dual import forms

a, b = (float(sys.argv[1]) if len(sys.argv) > 1 else 40.0) * 1e-3, (float(sys.argv[2]) if len(sys.argv) > 2 else 20.0) * 1e-3
top, er = (float(sys.argv[3]) if len(sys.argv) > 3 else 6.0) * 1e9, float(sys.argv[4]) if len(sys.argv) > 4 else 4.0
c0 = 299792458.0
pitch0 = min(2e-3, c0 / (36 * top * np.sqrt(er)))  # mesh.spacing: lambda/36 at the top frequency, at most 2 mm
exact = sorted((np.hypot(m * np.pi / a, n * np.pi / b), m, n) for m in range(0, 40) for n in range(0, 40) if m + n)
ktop = 2 * np.pi * top * np.sqrt(er) / c0
exact = [e for e in exact if e[0] <= ktop * 1.0001]
print(f"rectangle {a*1e3:g} x {b*1e3:g} mm, er {er:g}, top {top/1e9:g} GHz: start pitch of the program {pitch0*1e6:.1f} um = lambda/{2*np.pi/(ktop*pitch0):.1f}; {len(exact)} modes below the top frequency")
for scale in (1.0, 0.5):
    pitch = pitch0 * scale
    points, faces = mesh.triangulate(shapely.box(0, 0, a, b), pitch, np.empty((0, 2)))[:2]
    K, M, L = forms(points, faces)
    u, v = points[faces[:, 1]] - points[faces[:, 0]], points[faces[:, 2]] - points[faces[:, 0]]
    edge = np.sqrt(2 * np.mean(0.5 * abs(u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0])))
    print(f"\npitch x{scale:g}: {len(points)} points {len(faces)} faces, asked pitch {pitch*1e6:.1f} um, real h = sqrt(2 * mean face area) = {edge*1e6:.1f} um = lambda/{2*np.pi/(ktop*edge):.1f}")
    res = {}
    for label, mass in (("lumped", L), ("consistent", M), ("mean", (0.5 * (L + M)).tocsc())):
        val = eigsh(K, k=len(exact) + 1, M=mass, sigma=-1.0, which="LM")[0]
        res[label] = np.sqrt(np.sort(val)[1:])
    # h of the fit = the real leg of the grid triangles: triangulate caps the grid at 30,000 points (mesh.py:28).
    kh2 = np.array([(e[0] * edge) ** 2 for e in exact])
    print("   mode (m,n)   f exact GHz   (kh)^2/24 %  | df/f %: lumped  consistent     mean")
    for i, e in enumerate(exact):
        if i < 6 or i >= len(exact) - 6:
            f = e[0] * c0 / (2 * np.pi * np.sqrt(er))
            print(f"   ({e[1]:2d},{e[2]:2d})      {f/1e9:8.4f}     {100*kh2[i]/24:8.4f}    |        " + "  ".join(f"{100*(res[k][i]/e[0]-1):9.4f}" for k in ("lumped", "consistent", "mean")))
        elif i == 6:
            print("   ...")
    for k in ("lumped", "consistent", "mean"):
        d = res[k] / np.array([e[0] for e in exact]) - 1
        coef = np.sum(d * kh2) / np.sum(kh2 * kh2)
        print(f"   {k:10s}: df/f = {coef:+.4f} (kh)^2 (1D: lumped -1/24 = -0.0417, consistent +0.0417); worst |df/f| below the top {100*abs(d).max():.4f} %, at the top mode {100*d[-1]:+.4f} %")
