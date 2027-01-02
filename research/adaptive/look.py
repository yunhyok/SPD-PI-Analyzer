"""Per-pass table of one rail-level run: python look.py board key [level]"""
import sys
import numpy as np
import ana, h
board, key = sys.argv[1], sys.argv[2]
level = int(sys.argv[3]) if len(sys.argv) > 3 else 8
d, r = ana.load_run(board, key)
ref, rc, hz = ana.load_ref(board, level)
z, cells = d[f"z_{r}"], d[f"cells_{r}"]
pe = ana.pass_errors(z, ref)
idx = ana.probe_idx(hz)
cp = ana.change_at(z, idx)
cb = ana.change_at(z, range(len(hz)))
fe_band, fe_probe = ana.frob_error(z, ref), ana.frob_error(z, ref, idx)
print(f"{board} {key}: reference pitch/{level} cells {rc}; probes at {[f'{hz[i]/1e6:.3g}' for i in idx]} MHz")
try:
    ref2, rc2, _ = ana.load_ref(board, level // 2)
    e = h.errors(ref2, ref)
    print(f"  reference resolution (pitch/{level//2} cells {rc2} against it): self|Z| {h.fmt(e['self_mag'])}  cplx {h.fmt(e['self_cplx'])}" + (f"  trans {h.fmt(e['trans'])}" if 'trans' in e else "") + f"  frob max {e['frob'].max():.3f}")
except FileNotFoundError:
    pass
print("  p  cells  chg_prog% chg@probes chg@band | Frob err@probes  @band | self|Z| med P90 max | self cplx med P90 max | trans med P90 max | trans_n med P90 max")
for p in range(len(cells)):
    c = d[f"change_{r}"][p]
    row = pe[p]
    print(f" {p:2d} {cells[p]:6d} {100*c:9.3f} {100*cp[p]:9.3f} {100*cb[p]:8.2f} | {100*fe_probe[p]:9.3f} {100*fe_band[p]:9.2f} | " + "%7.3f %7.3f %7.2f" % row['self_mag'] + " | " + "%7.3f %7.3f %7.2f" % row['self_cplx'] + (" | " + "%7.3f %7.3f %7.2f" % row['trans'] + " | " + "%7.3f %7.3f %7.2f" % row['trans_n'] if 'trans' in row else ""))
