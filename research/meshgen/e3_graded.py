"""E3 (f): an a-priori graded size field against the uniform start mesh and against adaptive passes.

usage: e3_graded.py BOARD [key-prefix ...]     -> out/e3_BOARD.pkl (resumable), lines on stdout

Variants (the generator is the repository one unless it says Triangle):
  u          uniform start mesh (v0.4.0), passes 0, a ladder of scales -> the error-against-N curve
  gk         + rings of 8 seeds around every contact at 2, 4, 8 ... clear radii (below h)
  gcJ        + rings of 8 seeds around every re-entrant corner at h/2 ... h/2^J
  gkcJ       both
  aK         uniform start mesh + K adaptive passes (the a-posteriori route of v0.4.0)
  gkc4aK     graded start mesh + K adaptive passes
  tri        Triangle q30, uniform (research only)
  trigJ      Triangle q30 with the size field min(h, max(h/2^J, 0.5 d_corner), max(clear, 0.5 d_contact))
  qA         + geometric quality passes: faces with an angle below A degrees are bisected by adapt.bisect
  cdt25      CDT (MPL-2.0) with refinement to 25 degrees; tri20: Triangle q20
  adaptive / gkc4_adaptive / q20_adaptive / tri_adaptive / cdt25_adaptive   the shipped mode 'adaptive' (2 %, at most 4 passes)
  fine       the shipped mode 'fine' (0.5 %, at most 8 passes)
Every variant is run for a small ensemble of scales, so that placement noise can be told from a gain.
"""

import pickle
import sys
import time

import numpy as np
import shapely as sh
from scipy.spatial import cKDTree

import boards
import lib
from e2_pipeline import HZ_O, HZ_S, save, sheets, shorted

ENSEMBLE = [1.0, 0.94, 0.88, 0.82]
# Coarser than the shipped start mesh: lets the variants that add vertices be compared at EQUAL vertex count.
COARSE = [2.2, 1.8, 1.5, 1.25]
LADDER = COARSE + [1.0, 0.94, 0.88, 0.82, 0.7, 0.6, 0.5, 0.47, 0.44, 0.41, 0.35, 0.3, 0.25, 0.235, 0.22, 0.18]


def corners(polygon, least=45.0):
    """Re-entrant corners of the copper: the boundary turns away from the copper by `least` degrees or more."""
    poly = sh.geometry.polygon.orient(polygon, 1.0)
    out = [np.empty((0, 2))]
    for ring in sh.get_rings(poly):
        c = sh.get_coordinates(ring)[:-1]
        a, b = c - np.roll(c, 1, axis=0), np.roll(c, -1, axis=0) - c
        turn = np.degrees(np.arctan2(a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0], (a * b).sum(axis=1)))
        out.append(c[turn <= -least])
    return np.vstack(out)


def ring_seeds(depth=0, at_contacts=False, count=8, ratio=0.5):
    """Seeds of a graded start mesh: `count` points on circles whose radii shrink by `ratio` towards the feature."""

    def seeds(polygon, h, contacts, clear):
        centre, radius = [], []
        for c in corners(polygon) if depth else ():
            for j in range(1, depth + 1):
                centre.append(c)
                radius.append(h * ratio**j)
        if at_contacts and clear is not None:
            for c, r0 in zip(contacts, clear):
                r = 2 * r0
                while r < 0.9 * h:
                    centre.append(c)
                    radius.append(r)
                    r *= 2
        if not centre:
            return np.empty((0, 2))
        centre, radius = np.array(centre), np.array(radius)
        level = np.round(np.log(radius / radius.min()) / np.log(1 / ratio)).astype(int)
        phi = np.arange(count) * (2 * np.pi / count) + (np.pi / count) * (level[:, None] % 2)
        pts = (centre[:, None] + radius[:, None, None] * np.stack((np.cos(phi), np.sin(phi)), axis=2)).reshape(-1, 2)
        size = np.repeat(radius, count)
        keep = sh.contains_xy(polygon, *pts.T)
        keep[keep] = sh.distance(sh.points(pts[keep]), polygon.boundary) > 0.3 * size[keep]
        pts, size = pts[keep], size[keep]
        # Rings of neighbouring features overlap: the finer point wins.
        order = np.argsort(size, kind="stable")
        pts, size = pts[order], size[order]
        chosen = np.ones(len(pts), bool)
        for i, j in sorted(cKDTree(pts).query_pairs(size.max() * 0.5)):
            if chosen[i] and chosen[j] and np.linalg.norm(pts[i] - pts[j]) < 0.5 * size[j]:
                chosen[j] = False
        return pts[chosen]

    return seeds


def size_field(depth, at_contacts=True):
    """Wanted edge length for Triangle: half the distance to a feature, between a floor and h.

    at_contacts=False leaves the neighbourhood of the contacts alone: refining there moves R by about 1 %
    through the contact rule (seen on web14), which would hide what the corners do."""

    def size(xy, h, polygon, contacts):
        want = np.full(len(xy), h)
        cs = corners(polygon)
        if len(cs) and depth:
            want = np.minimum(want, np.maximum(h * 0.5**depth, 0.5 * cKDTree(cs).query(xy)[0]))
        if at_contacts and len(contacts):
            want = np.minimum(want, np.maximum(125e-6, 0.5 * cKDTree(contacts).query(xy)[0]))
        return want

    return size


def variants():
    out = {}
    base = lambda s: lib.make(scale=s)  # noqa: E731
    for s in LADDER:
        out["u", s] = (lambda log, s=s: lib.make(scale=s, log=log), 0)
    for s in ENSEMBLE:
        out["gk", s] = (lambda log, s=s: lib.make(scale=s, graded=ring_seeds(0, True), log=log), 0)
        for depth in (2, 4, 6):
            out[f"gc{depth}", s] = (lambda log, s=s, d=depth: lib.make(scale=s, graded=ring_seeds(d), log=log), 0)
            out[f"gkc{depth}", s] = (lambda log, s=s, d=depth: lib.make(scale=s, graded=ring_seeds(d, True), log=log), 0)
            out[f"trig{depth}", s] = (lambda log, s=s, d=depth: lib.make_triangle(30, scale=1.2 * s, size=size_field(d), log=log), 0)
        for k in (1, 2, 3, 4):
            out[f"a{k}", s] = (lambda log, s=s: lib.make(scale=s, log=log), k)
        for k in (1, 2):
            out[f"gkc4a{k}", s] = (lambda log, s=s: lib.make(scale=s, graded=ring_seeds(4, True), log=log), k)
        # (h) geometric quality passes with the repository's own bisect, then 0, 1, 2 adaptive passes.
        for angle in (15, 20, 25):
            out[f"q{angle}", s] = (lambda log, s=s, a=angle: lib.with_quality(base(s), a, log=log), 0)
        for k in (1, 2):
            out[f"q20a{k}", s] = (lambda log, s=s: lib.with_quality(base(s), 20, log=log), k)
        out["tri", s] = (lambda log, s=s: lib.make_triangle(30, scale=1.2 * s, log=log), 0)
        out["tri20", s] = (lambda log, s=s: lib.make_triangle(20, scale=1.2 * s, log=log), 0)
        out["cdt25", s] = (lambda log, s=s: lib.make_cdt(25, scale=1.2 * s, log=log), 0)
        out["odt5", s] = (lambda log, s=s: lib.make("square", "odt", 5, scale=s, log=log), 0)
        out["adaptive", s] = (lambda log, s=s: lib.make(scale=s, log=log), "adaptive")
        out["gkc4_adaptive", s] = (lambda log, s=s: lib.make(scale=s, graded=ring_seeds(4, True), log=log), "adaptive")
        out["q20_adaptive", s] = (lambda log, s=s: lib.with_quality(base(s), 20, log=log), "adaptive")
        out["tri_adaptive", s] = (lambda log, s=s: lib.make_triangle(30, scale=1.2 * s, log=log), "adaptive")
        out["cdt25_adaptive", s] = (lambda log, s=s: lib.make_cdt(25, scale=1.2 * s, log=log), "adaptive")
        out["odt5_adaptive", s] = (lambda log, s=s: lib.make("square", "odt", 5, scale=s, log=log), "adaptive")
        out["fine", s] = (lambda log, s=s: lib.make(scale=s, log=log), "fine")
    for s in COARSE:
        out["q20", s] = (lambda log, s=s: lib.with_quality(base(s), 20, log=log), 0)
        out["tri", s] = (lambda log, s=s: lib.make_triangle(30, scale=1.2 * s, log=log), 0)
        out["tri20", s] = (lambda log, s=s: lib.make_triangle(20, scale=1.2 * s, log=log), 0)
        out["cdt25", s] = (lambda log, s=s: lib.make_cdt(25, scale=1.2 * s, log=log), 0)
        out["gkc4", s] = (lambda log, s=s: lib.make(scale=s, graded=ring_seeds(4, True), log=log), 0)
        for k in (1, 2):
            out[f"a{k}", s] = (lambda log, s=s: lib.make(scale=s, log=log), k)
    for s in ENSEMBLE:
        for depth in (2, 4, 6):
            out[f"trigc{depth}", s] = (lambda log, s=s, d=depth: lib.make_triangle(30, scale=1.2 * s, size=size_field(d, False), log=log), 0)
        out["gc4_adaptive", s] = (lambda log, s=s: lib.make(scale=s, graded=ring_seeds(4), log=log), "adaptive")
        out["gc4a1", s] = (lambda log, s=s: lib.make(scale=s, graded=ring_seeds(4), log=log), 1)
    for s in COARSE:
        out["gc4", s] = (lambda log, s=s: lib.make(scale=s, graded=ring_seeds(4), log=log), 0)
    # Denser rings: 12 or 16 points, radii shrinking by 0.5 or by 0.707 (to the same smallest radius).
    for s in ENSEMBLE:
        for key, (depth, count, ratio) in {"gc4n12": (4, 12, 0.5), "gc4n16": (4, 16, 0.5), "gc6n16": (6, 16, 0.5),
                                           "gc8r7n12": (8, 12, 0.5**0.5), "gc12r7n16": (12, 16, 0.5**0.5)}.items():
            out[key, s] = (lambda log, s=s, d=depth, c=count, r=ratio: lib.make(scale=s, graded=ring_seeds(d, False, c, r), log=log), 0)
        out["gc6n16_adaptive", s] = (lambda log, s=s: lib.make(scale=s, graded=ring_seeds(6, False, 16), log=log), "adaptive")
        out["gc8r7n12_adaptive", s] = (lambda log, s=s: lib.make(scale=s, graded=ring_seeds(8, False, 12, 0.5**0.5), log=log), "adaptive")
    # References graded at the corners only (the contacts keep the uniform neighbourhood of the E2 references).
    out["ref_corner", 0.0] = (lambda log: lib.make_triangle(30, scale=0.16, size=size_field(7, False), log=log), 0)
    out["ref_corner_b", 0.0] = (lambda log: lib.make_triangle(30, scale=0.24, size=size_field(6, False), log=log), 0)
    # References: fine and graded, two resolutions (same model).
    out["ref_graded", 0.0] = (lambda log: lib.make_triangle(30, scale=0.16, size=size_field(7), log=log), 0)
    out["ref_graded_b", 0.0] = (lambda log: lib.make_triangle(30, scale=0.24, size=size_field(6), log=log), 0)
    return out


def last(log):
    """Vertices of the last mesh of the power and the GND sheet, calls per sheet and seconds of all calls."""
    out = {"power": [0, 0, 0.0], "gnd": [0, 0, 0.0]}
    for call in log:
        key = "gnd" if abs(call["polygon"].area - 600e-6) < 1e-9 else "power"
        out[key][0] = len(call["points"]) if key == "gnd" else out[key][0]
        out[key][1] += 1
        out[key][2] += call["seconds"]
    return out


def run(name, variant, gen, passes):
    log = []
    text = shorted(name) if variant == "S" else boards.NOCAP[name]
    hz = HZ_S if variant == "S" else HZ_O
    kw = {"mode": passes} if isinstance(passes, str) else {"passes": passes}
    result, seconds = lib.analyze(text, hz, gen(log), name=f"e2_{name}_{variant}", **kw)
    # The power net can have several pieces (neck: one polygon; field: one): sum the vertices of the last pass.
    calls = [c for c in log if abs(c["polygon"].area - 600e-6) >= 1e-9]
    gnd = [c for c in log if abs(c["polygon"].area - 600e-6) < 1e-9]
    pieces = max(1, len({round(c["polygon"].area, 15) for c in calls}))
    n_pass = len(calls) // pieces
    row = {"Vp": sum(len(c["points"]) for c in calls[-pieces:]), "Vg": len(gnd[-1]["points"]) if gnd else 0,
           "passes": n_pass - 1, "mesh_s": sum(c["seconds"] for c in log), "total_s": seconds,
           "min_angle": min(lib.quality(c["points"], c["faces"])["min_angle"] for c in calls[-pieces:]),
           "max_angle": max(lib.quality(c["points"], c["faces"])["max_angle"] for c in calls[-pieces:])}
    z = result.z
    if variant == "S":
        v = z[:, 0, 0]
        row.update(R=v[0].real, L1=v[1].imag / (2 * np.pi * hz[1]), L100=v[2].imag / (2 * np.pi * hz[2]))
    else:
        row.update(z=np.einsum("kii->ki", z).copy(), z12=z[:, 0, 1].copy())
    return row


def _child(pipe, name, variant, gen, passes):
    import resource
    import signal

    # A generator that runs away (Triangle q30 fed with the seeds of the adaptive loop took 10 GB) must die alone.
    resource.setrlimit(resource.RLIMIT_AS, (3 << 30, 3 << 30))
    signal.alarm(80)  # dies by itself if the parent is gone
    try:
        pipe.send(run(name, variant, gen, passes))
    except BaseException as exc:  # noqa: BLE001
        pipe.send({"error": f"{type(exc).__name__}: {str(exc)[:200]}"})


def guarded(name, variant, gen, passes, limit=70.0):
    """One run in a forked child with 3 GB of address space and `limit` seconds."""
    import multiprocessing as mp

    ctx = mp.get_context("fork")
    here, there = ctx.Pipe(duplex=False)
    proc = ctx.Process(target=_child, args=(there, name, variant, gen, passes))
    proc.start()
    there.close()
    row = None
    if here.poll(limit):
        try:
            row = here.recv()
        except EOFError:
            row = None
    if row is None:
        alive = proc.is_alive()
        if alive:
            proc.kill()
        proc.join()
        return {"error": f"no result after {limit:g} s (killed)" if alive else f"process died, exit code {proc.exitcode} (3 GB address space limit)"}
    proc.join()
    return row


def main():
    name = sys.argv[1]
    wanted = sys.argv[2:]
    path = lib.R / "out" / f"e3_{name}.pkl"
    data = pickle.loads(path.read_bytes()) if path.exists() else {}
    budget = time.perf_counter() + 100
    for (key, s), (gen, passes) in variants().items():
        if wanted and not any(key == w[:-1] if w.endswith("$") else key.startswith(w) for w in wanted):  # 'tri$' = exactly tri
            continue
        for variant in ("S", "O"):
            tag = (variant, key, s)
            if tag in data:
                continue
            if time.perf_counter() > budget:
                save(path, data)
                print("budget reached, run again", flush=True)
                return 3
            row = guarded(name, variant, gen, passes)
            if "error" in row:
                print(f"{name} {variant} {key:14s} {s:5.2f} FAILED {row['error']}", flush=True)
                data[tag] = row
                continue
            data[tag] = row
            extra = (f"R {row['R'] * 1e3:.5f} mOhm L1M {row['L1'] * 1e12:.3f} pH L100M {row['L100'] * 1e12:.3f} pH" if variant == "S"
                     else f"|Z11| 1GHz {abs(row['z'][np.argmin(abs(HZ_O - 1e9)), 0]):.4f}")
            print(f"{name} {variant} {key:14s} {s:5.2f} Vp {row['Vp']:6d} Vg {row['Vg']:6d} passes {row['passes']} "
                  f"angles {row['min_angle']:5.1f}-{row['max_angle']:5.1f} mesh {row['mesh_s'] * 1e3:8.1f} ms total {row['total_s']:6.2f} s  {extra}", flush=True)
        save(path, data)
    save(path, data)
    print("complete", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
