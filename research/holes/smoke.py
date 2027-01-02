import numpy as np, hb
text, xy = hb.band(short=True)
path = hb.write("band_short", text)
hz = np.geomspace(1e3, 3e9, 61)
for label, kw in (("shipped adaptive", dict()), ("all homogenised", dict(limit=0)), ("all explicit", dict(limit=10**9)), ("mg all homog", dict(limit=0, rule="mg"))):
    r = hb.run(path, hz, "adaptive", **kw)
    z = r.z[:, 0, 0]
    k = int(np.argmin(abs(hz - 3e7)))
    print(f"{label:20s} cells {hb.cells(r)} passes {hb.passes(r)} {'!' if hb.told(r) else ''} R(1 kHz) {z[0].real*1e3:.4f} mOhm  L(30 MHz) {z[k].imag/(2*np.pi*hz[k])*1e12:.2f} pH  cpu {r.cpu:.1f}s | {hb.holes_line(r)}", flush=True)
print(len(xy), "holes")
for d in r.details: print("   ", d)
for w in r.warnings: print("   W", w)
