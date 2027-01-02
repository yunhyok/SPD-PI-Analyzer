import numpy as np
from math import pi
MU=4e-7*pi; EPS=8.8541878128e-12
def skin_tanh(u): return np.tanh(np.where(u.real > 350, 350, u))
def copper(metal, jw):
    """Impedance per square of a sheet for a current on both faces, and what one face adds to the gap next to it."""
    if metal is None: return 0*jw, 0*jw
    r, skin = metal
    u = np.sqrt(jw * skin); th = skin_tanh(u)
    return r * (u * (1 - th**2) / th + 1e-3*0), 2 * r * u * th
GROW=2*pi*3e4
def common(base, jw): return base * jw * (1 + abs(jw) / GROW)
def lean(spec, jw):
    """What is left of the impedance per square of sheet `i` next to the sheets `on`, and the shares of its current that return in them."""
    i, on, metals, gaps, base = spec
    own, face = (np.array(x) for x in zip(*(copper(m, jw) for m in metals)))
    place = np.cumsum([0 * jw, *(jw * g + face[k] + face[k + 1] for k, g in enumerate(gaps))], axis=0)
    rows = np.array([*on, i])
    z = common(base, jw) - (place[np.maximum.outer(rows, rows)] - place[np.minimum.outer(rows, rows)]) / 2
    k = np.arange(len(rows)); z[k, k] += own[rows]
    z = z.transpose(2, 0, 1)
    if not on: return z[:, 0, 0], np.empty((len(jw), 0))
    share = np.linalg.solve(z[:, :-1, :-1], z[:, :-1, -1:])[:, :, 0]
    return z[:, -1, -1] - (share * z[:, :-1, -1]).sum(axis=1), share
