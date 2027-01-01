"""Why do both quadratic elements show a 4-5 % error on the jittered mesh at N = 20 and N = 8 in expG?"""
import sys
from math import pi, sqrt

import numpy as np
from scipy.sparse.linalg import eigsh

HERE = "/tmp/claude-0/s/861341289722/scratchpad/research/element"
sys.path.insert(0, HERE)
sys.path.insert(0, "/tmp/claude-0/s/861341289722/scratchpad/literature/dl/x_skfem")
from skfem import Basis, ElementTriP1, ElementTriP2, MeshTri  # noqa: E402
from skfem.models.poisson import laplace, mass  # noqa: E402

import expD  # noqa: E402
from expD import A, B, EPS, ER, FX, MU  # noqa: E402

for n in (36, 20, 12, 8):
    rng = np.random.default_rng(7)
    for label, points, faces in expD.meshes(n / 2, rng):
        if not label.startswith("jitter"):
            continue
        p, q, r = points[faces[:, 0]], points[faces[:, 1]], points[faces[:, 2]]
        area = 0.5 * ((q[:, 0] - p[:, 0]) * (r[:, 1] - p[:, 1]) - (q[:, 1] - p[:, 1]) * (r[:, 0] - p[:, 0]))
        used = np.unique(faces).size
        outside = ((points[:, 0] < -1e-12) | (points[:, 0] > A + 1e-12) | (points[:, 1] < -1e-12) | (points[:, 1] > B + 1e-12)).sum()
        mesh = MeshTri(points.T.copy(), np.ascontiguousarray(faces.T))
        out = []
        for element in (ElementTriP1(), ElementTriP2()):
            basis = Basis(mesh, element)
            k, m = laplace.assemble(basis), mass.assemble(basis)
            scale = k.shape[0] / m.sum()
            values = eigsh(k.tocsc(), k=len(FX) + 1, M=(m * scale).tocsc(), sigma=-1e-6, which="LM", return_eigenvectors=False)
            found = np.sqrt(np.abs(np.sort(values)[1:]) * scale) / (2 * pi * sqrt(MU * EPS * ER))
            error = 100 * (found / FX - 1)
            worst = int(np.argmax(abs(error)))
            out.append(f"{type(element).__name__}: max {abs(error).max():.4f} % at mode {worst} (exact {FX[worst] / 1e9:.4f} GHz, next exact {FX[min(worst + 1, len(FX) - 1)] / 1e9:.4f}, found {found[worst] / 1e9:.4f})")
        print(f"N {n}: points {len(points)}, used by triangles {used}, outside the plate {outside}, total area / plate {abs(area).sum() / (A * B):.6f}, "
              f"smallest area / median {abs(area).min() / np.median(abs(area)):.2e}\n     " + "\n     ".join(out))
        gaps = np.diff(FX) / FX[:-1] * 100
        print(f"     exact spectrum: smallest gap between neighbours {gaps.min():.4f} % (modes {int(np.argmin(gaps))}, {int(np.argmin(gaps)) + 1}); 40th mode {FX[-1] / 1e9:.4f} GHz")
