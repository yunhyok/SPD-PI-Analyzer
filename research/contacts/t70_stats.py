"""How common are the weak cases? Every contact that mesh.planar hands to triangulate() is recorded with its land
radius and its sheet outline (first mesh of a refinable run), then classified by geometry alone:
  spacing  = distance to the nearest other contact of the same sheet, in land radii (mean of the two radii)
  edge     = distance of the land centre to the nearest copper edge (holes included), in land radii
  copper   = share of the disc of 3 land radii around the contact that is copper (1 = open plane, 0.5 = straight edge
             through the centre, ~0.25 = corner, lower = narrow copper)
usage: python t70_stats.py file.spd [more.spd | vb:name ...]
"""
import sys
from unittest.mock import patch

import numpy as np
import shapely as sh
from scipy.spatial import cKDTree

import harness  # noqa: F401  (base/ first on sys.path)
import vb
import vh
from pi_analyzer import adapt, api, mesh

TRI = mesh.triangulate
seen = []


def spy(polygon, pitch, contacts, seeds=None, clear=None):
    out = TRI(polygon, pitch, contacts, seeds, clear)
    if clear is not None and len(contacts):
        seen.append((polygon, float(pitch), np.array(contacts, float), np.broadcast_to(np.asarray(clear, float) / 1.25, (len(contacts),)).copy(), len(out[1])))
    return out


for arg in sys.argv[1:]:
    path = vh.write(arg[3:], vb.ALL[arg[3:]]()[0]) if arg.startswith("vb:") else arg
    seen.clear()
    info = api.inspect_spd(path)
    with patch("pi_analyzer.mesh.triangulate", spy), patch.dict(adapt.MODES, {"x": (1.0, 0)}):
        r = api.analyze(path, np.array([info.start_hz, info.stop_hz]), mesh="x", backend="cpu", workers=1)
    rows = []
    for polygon, pitch, c, a, cells in seen:
        edge = sh.distance(sh.points(c), polygon.boundary) / a
        if len(c) > 1:
            d, j = cKDTree(c).query(c, k=2)
            spacing = d[:, 1] / (0.5 * (a + a[j[:, 1]]))
        else:
            spacing = np.full(len(c), np.inf)
        share = np.array([polygon.intersection(sh.Point(*p).buffer(3 * r, quad_segs=16)).area / (np.pi * 9 * r * r * 0.9936) for p, r in zip(c, a)])
        rows.append(np.column_stack((spacing, edge, share, a * 1e6, np.full(len(c), pitch) / a)))
    t = np.vstack(rows)
    n = len(t)
    pct = lambda mask: f"{100 * mask.sum() / n:5.1f} %"
    print(f"{arg}: {len(seen)} sheet meshes, {n} contacts; land radius um: " + ", ".join(f"{v:.0f} x{k}" for v, k in zip(*np.unique(np.round(t[:, 3]), return_counts=True)))
          + f"; mesh pitch / land radius median {np.median(t[:, 4]):.1f} (range {t[:, 4].min():.1f}..{t[:, 4].max():.1f})")
    print(f"   spacing: overlap (< 2) {pct(t[:, 0] < 2)}   2..3 {pct((t[:, 0] >= 2) & (t[:, 0] < 3))}   3..5 {pct((t[:, 0] >= 3) & (t[:, 0] < 5))}   5..7 {pct((t[:, 0] >= 5) & (t[:, 0] < 7))}   7..10 {pct((t[:, 0] >= 7) & (t[:, 0] < 10))}   >= 10 {pct(t[:, 0] >= 10)}")
    print(f"   edge:    land crosses the edge (< 1) {pct(t[:, 1] < 1)}   1..2 {pct((t[:, 1] >= 1) & (t[:, 1] < 2))}   2..3 {pct((t[:, 1] >= 2) & (t[:, 1] < 3))}   >= 3 {pct(t[:, 1] >= 3)}")
    print(f"   copper within 3 radii: < 0.35 (corner or narrow copper) {pct(t[:, 2] < 0.35)}   0.35..0.6 {pct((t[:, 2] >= 0.35) & (t[:, 2] < 0.6))}   0.6..0.9 {pct((t[:, 2] >= 0.6) & (t[:, 2] < 0.9))}   >= 0.9 {pct(t[:, 2] >= 0.9)}")
    weak = (t[:, 0] < 5) | (t[:, 1] < 2) | (t[:, 2] < 0.6)
    plain = (t[:, 0] >= 7) & (t[:, 1] >= 3)
    print(f"   any weak feature (spacing < 5, edge < 2 or copper < 0.6) {pct(weak)};  none at all (spacing >= 7 and edge >= 3) {pct(plain)}")
    sys.stdout.flush()
