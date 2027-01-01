"""Board descriptions shared by the FEM, the FDTD model and the SPD writer. Lengths in mm.

A board is a dict:
  size    (W, H) of the dielectric, lower left corner at the origin
  er, tand
  layers  metal layers from the top: name, net, copper (shapes), holes (shapes)
  gaps    dielectric thickness between consecutive layers
  vias    x, y, r, net, stops (names of the layers it is connected to, top first)
  ports   kind "top": sheet on the first layer from n (negative) to p (positive), width w
          kind "gap": vertical current column (x, y, wx, wy) between the layers "from" (+) and "to" (-)
          kind "column": vertical current on a cylinder of radius r at (x, y) between "from" (+) and "to" (-)
A shape is ["box", x, y, w, h] or ["circle", x, y, r]. Sheets have no thickness in the 3-D models.
"""
import numpy as np

W, H = 16.0, 10.0
PORTS = (((4.0, 3.0), (4.8, 3.0)), ((11.0, 6.5), (11.0, 7.3)))  # (power via, ground via)
VIA_R, ANTIPAD_R, PORT_W = 0.1, 0.25, 0.2


def cavity(closed=True, port=(7.0, 6.0, 0.4, 0.4), size=(30.0, 20.0), gap=0.1, er=4.0, tand=0.02):
    """Two plates of the full outline with a vertical current column between them."""
    w, h = size
    return {
        "name": "cavity_closed" if closed else "cavity_open",
        "size": [w, h], "er": er, "tand": tand, "closed": closed, "gaps": [gap],
        "layers": [{"name": "P", "net": "V", "copper": [["box", 0, 0, w, h]]}, {"name": "G", "net": "G", "copper": [["box", 0, 0, w, h]]}],
        "ports": [{"kind": "gap", "x": port[0], "y": port[1], "wx": port[2], "wy": port[3], "from": "P", "to": "G"}],
    }


def _ports(stops_power, stops_ground, width=PORT_W, where=PORTS):
    vias, ports = [], []
    for (px, py), (gx, gy) in where:
        vias.append({"x": px, "y": py, "r": VIA_R, "net": "V", "stops": stops_power})
        vias.append({"x": gx, "y": gy, "r": VIA_R, "net": "G", "stops": stops_ground})
        ports.append({"kind": "top", "p": [px, py], "n": [gx, gy], "w": width})
    return vias, ports


def plain(name="a_plain", gholes=(), pholes=(), width=PORT_W, er=4.0, tand=0.02, where=PORTS):
    """(a) Top pads, a power plane inset by 1 mm and a ground plane; two via-fed ports with returns 0.8 mm away."""
    vias, ports = _ports(["Top", "P"], ["Top", "G"], width, where)
    anti = [["circle", gx, gy, ANTIPAD_R] for _, (gx, gy) in where]
    return {
        "name": name, "size": [W, H], "er": er, "tand": tand, "gaps": [0.1, 0.1],
        "layers": [
            {"name": "Top", "net": None, "copper": []},
            {"name": "P", "net": "V", "copper": [["box", 1, 1, W - 2, H - 2]], "holes": anti + list(pholes)},
            {"name": "G", "net": "G", "copper": [["box", 0, 0, W, H]], "holes": list(gholes)},
        ],
        "vias": vias, "ports": ports,
    }


def gslot():
    """(c) The same with a closed slot of 0.3 x 6 mm in the ground plane between the ports."""
    return plain("c_gslot", gholes=[["box", 7.5, 2.0, 0.3, 6.0]])


def pslot():
    """(c') A slot of 0.3 x 6 mm in the power plane, open at the lower rim, between the ports."""
    return plain("c_pslot", pholes=[["box", 7.5, 1.0, 0.3, 6.0]])


def pslot_closed():
    """The slot of c_gslot cut in the power plane instead (program-only experiment)."""
    return plain("c_pslot_closed", pholes=[["box", 7.5, 2.0, 0.3, 6.0]])


def swapped():
    """a_plain with the power and the ground via of port 1 exchanged (which via excites the plane pair?)."""
    return plain("a_swap", where=((PORTS[0][1], PORTS[0][0]), PORTS[1]))


def antipads(n=5, pitch=0.8, r=0.25):
    """(d) An n x n field of antipads in the ground plane under the power plane, between the ports."""
    x0, y0 = 8.0 - pitch * (n - 1) / 2, 5.0 - pitch * (n - 1) / 2
    return plain("d_antipads", gholes=[["circle", round(x0 + pitch * i, 6), round(y0 + pitch * j, 6), r] for i in range(n) for j in range(n)])


STITCH = ((2.5, 7.5), (8.0, 2.5), (13.5, 2.5), (8.0, 7.5))


def stitched(stitch=STITCH):
    """(b) A power plane between two ground planes that are joined by the port returns and a few stitching vias."""
    vias, ports = _ports(["Top", "P"], ["Top", "G1", "G2"])
    for x, y in stitch:
        vias.append({"x": x, "y": y, "r": VIA_R, "net": "G", "stops": ["G1", "G2"]})
    return {
        "name": "b_stitched", "size": [W, H], "er": 4.0, "tand": 0.02, "gaps": [0.1, 0.1, 0.1],
        "layers": [
            {"name": "Top", "net": None, "copper": []},
            {"name": "G1", "net": "G", "copper": [["box", 0, 0, W, H]], "holes": [["circle", px, py, ANTIPAD_R] for (px, py), _ in PORTS]},
            {"name": "P", "net": "V", "copper": [["box", 1, 1, W - 2, H - 2]],
             "holes": [["circle", gx, gy, ANTIPAD_R] for _, (gx, gy) in PORTS] + [["circle", x, y, ANTIPAD_R] for x, y in stitch]},
            {"name": "G2", "net": "G", "copper": [["box", 0, 0, W, H]], "holes": []},
        ],
        "vias": vias, "ports": ports,
    }


def small_cavity(closed=False):
    """The plate pair of the small boards (14 x 8 mm over 16 x 10 mm) with a vertical column port: FEM against FDTD."""
    return {
        "name": "cavity_small", "size": [W, H], "er": 4.0, "tand": 0.02, "closed": closed, "gaps": [0.1],
        "layers": [{"name": "P", "net": "V", "copper": [["box", 1, 1, W - 2, H - 2]]}, {"name": "G", "net": "G", "copper": [["box", 0, 0, W, H]]}],
        "ports": [{"kind": "gap", "x": 4.0, "y": 3.0, "wx": 0.4, "wy": 0.4, "from": "P", "to": "G"}],
    }


def thick_cavity(gap=0.5):
    """cavity_small with a 0.5 mm dielectric: fringing and radiation are five times larger and FDTD is cheap."""
    b = small_cavity()
    b["name"], b["gaps"] = "cavity_thick", [gap]
    return b


def column_cavity(r=0.04):
    """The same plate pair with two column ports of the radius that the program gives a pin without a via (40 um)."""
    b = small_cavity()
    b["name"] = "cavity_col"
    b["ports"] = [{"kind": "column", "x": px, "y": py, "r": r, "from": "P", "to": "G"} for (px, py), _ in PORTS]
    return b


ALL = {"cavity_col": column_cavity, "a_plain": plain, "b_stitched": stitched, "c_gslot": gslot, "c_pslot": pslot, "d_antipads": antipads, "cavity_small": small_cavity, "c_pslot_closed": pslot_closed, "a_swap": swapped, "cavity_thick": thick_cavity}
F_GHZ = np.unique(np.r_[np.geomspace(0.05, 12.0, 161), np.linspace(3.0, 12.0, 361)])
