"""Validation 1: closed cavity (PEC plates, magnetic side walls) against the analytic series."""
import json, sys
import numpy as np
from boards import cavity
from cavity import cavity_z
from fem3d import solve

order = int(sys.argv[1]) if len(sys.argv) > 1 else 2
plane = float(sys.argv[2]) if len(sys.argv) > 2 else 1.5
b = cavity(True)
f = np.unique(np.r_[np.geomspace(0.05, 6.0, 121), np.linspace(2.3, 2.7, 81), np.linspace(3.6, 3.9, 61)])
z, info = solve(b, f, order=order, h={"plane": plane, "rim": plane, "port": 0.15})
p = b["ports"][0]
za = cavity_z(f * 1e9, 30e-3, 20e-3, 0.1e-3, b["er"], b["tand"], [(p["x"] * 1e-3, p["y"] * 1e-3, p["wx"] * 1e-3, p["wy"] * 1e-3)], terms=1500)[:, 0, 0]
zf = z[:, 0, 0]
rel = abs(zf - za) / abs(za)
mag = abs(abs(zf) / abs(za) - 1)
i1 = np.argmax(np.where((f > 2.3) & (f < 2.7), abs(zf), 0)); j1 = np.argmax(np.where((f > 2.3) & (f < 2.7), abs(za), 0))
print(f"order {order} plane h {plane}: dofs {info['dofs']} tets {info['tets']}  |Z| err median {np.median(mag):.2e} max {mag.max():.2e}  complex err median {np.median(rel):.2e} max {rel.max():.2e}")
print(f"  peak(1,0): FEM {f[i1]:.4f} GHz |Z|={abs(zf[i1]):.3f}   series {f[j1]:.4f} GHz |Z|={abs(za[j1]):.3f};  low-f C: FEM {-1/(2*np.pi*f[0]*1e9*zf[0].imag)*1e12:.3f} pF series {-1/(2*np.pi*f[0]*1e9*za[0].imag)*1e12:.3f} pF")
np.savez(f"out/cavity_closed_p{order}_h{plane}.npz", f_ghz=f, z=z, za=za, info=json.dumps(info))
