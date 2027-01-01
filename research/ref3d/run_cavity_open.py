"""Validation 2: the same plate pair in air (absorbing outer boundary) against the magnetic-wall series.

usage: run_cavity_open.py tag order=2 rim=0.5 plane=1.5 margin=2 grading=0.7 air=4 stretch=5
"""
import json, sys
import numpy as np
from boards import cavity
from cavity import cavity_z
from fem3d import solve

tag = sys.argv[1]
a = {"order": 2, "rim": 0.5, "plane": 1.5, "margin": 2.0, "grading": 0.7, "air": 4.0, "stretch": 5.0, "port": 0.15} | {k: float(v) for k, v in (s.split("=") for s in sys.argv[2:])}
b = cavity(False)
f = np.unique(np.r_[np.geomspace(0.05, 6.0, 121), np.linspace(2.3, 2.7, 81), np.linspace(3.6, 3.9, 61)])
z, info = solve(b, f, order=int(a["order"]), stretch=a["stretch"], margin=a["margin"], h={k: a[k] for k in ("plane", "rim", "port", "air", "grading")})
p = b["ports"][0]
za = cavity_z(f * 1e9, 30e-3, 20e-3, 0.1e-3, b["er"], b["tand"], [(p["x"] * 1e-3, p["y"] * 1e-3, p["wx"] * 1e-3, p["wy"] * 1e-3)], terms=1500)[:, 0, 0]
zf = z[:, 0, 0]
mag = abs(abs(zf) / abs(za) - 1)
print(f"{tag} {a}: dofs {info['dofs']} tets {info['tets']} t/solve {info['seconds_per_solve']} s rss {info['peak_rss_gb']} GB snapshots {len(info['snapshots'])} check {info['sweep_check_max_rel']:.1e} | vs closed series: |Z| dev median {np.median(mag):.2e} max {mag.max():.2e}; C {-1/(2*np.pi*f[0]*1e9*zf[0].imag)*1e12:.3f} pF (series {-1/(2*np.pi*f[0]*1e9*za[0].imag)*1e12:.3f})")
np.savez(f"out/cavity_open_{tag}.npz", f_ghz=f, z=z, za=za, info=json.dumps(info), args=json.dumps(a))
