"""Harness sanity: the repository's own contact tests (tests/test_adapt.py) through harness.Sheet, against exact.py."""
import numpy as np
from math import pi, log

import exact
from harness import Sheet, arc, disc, half

land = 50e-6
print("eccentric land in a grounded disc (test_contact_matches_the_radial_field_at_any_mesh_ratio)")
for ratio in (0.7, 1.5, 3, 5, 8, 20):
    radius = 4e-3 if ratio < 4 else 20e-3
    centre = (0.13 * radius, -0.07 * radius)
    s = Sheet(disc(radius), ratio * land, [centre], [land])
    z, _ = s.impedance(arc(radius))
    closed = log((radius**2 - np.hypot(*centre) ** 2) / (radius * land)) / (2 * pi)
    ref, res = exact.solve([complex(*centre)], [land], "disc", radius, 12)
    print(f"  pitch/land {ratio:4.1f}: harness {z[0,0]:.5f} exact.py {ref[0,0]:.5f} (point formula {closed:.5f}) "
          f"error {z[0,0]-ref[0,0]:+.5f} sq = {100*(z[0,0]/ref[0,0]-1):+.2f} %  squares {s.squares[0]:.4f} extra edges {s.extra_edges} vertices {s.vertices}")
print("land next to the open diameter of a half disc (test_contact_next_to_a_straight_edge_matches_its_mirror_image)")
radius = 20e-3
for gap in (1.0, 1.5, 3, 10):
    centre = np.array((1.3e-3, gap * land))
    s = Sheet(half(radius), 1e-3, [centre], [land])
    z, _ = s.impedance(arc(radius))
    if gap > 1:
        ref, res = exact.solve([complex(*centre)], [land], "half", radius, 60)
        print(f"  gap {gap:4.1f}: harness {z[0,0]:.5f} exact.py {ref[0,0]:.5f} error {z[0,0]-ref[0,0]:+.5f} sq (residual {res:.0e})")
    else:
        print(f"  gap {gap:4.1f}: harness {z[0,0]:.5f} (land touches the edge: see t10)")
