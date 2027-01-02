"""Shared analysis: errors of every pass of a rail-level run against a deep reference, stop-rule replay."""
from __future__ import annotations

import numpy as np

import h

METRICS = ("self_mag", "self_cplx", "trans", "trans_n", "frob")


def load_run(board, key):
    d = np.load(h.OUT / f"r_{board}_{key}.npz", allow_pickle=True)
    rail = next(k[6:] for k in d.files if k.startswith("cells_"))
    return d, rail


def load_ref(board, level=8, passes=4):
    d = np.load(h.OUT / f"rref_{board}_{level}_{passes}.npz")
    rail = next(k[6:] for k in d.files if k.startswith("cells_"))
    return d[f"z_{rail}"], int(d[f"cells_{rail}"]), d["hz"]


def pass_errors(z, ref):
    """Per pass: dict metric -> (median, P90, max) in percent."""
    out = []
    for zp in z:
        e = h.errors(zp, ref)
        out.append({k: h.stats(v) for k, v in e.items()})
    return out


def probe_idx(hz, fractions=h.red.PROBES):
    return sorted({int(np.argmin(abs(hz - f))) for f in hz[-1] * np.array(fractions)})


def change_at(z, idx):
    """The program's change between successive passes, read at the sweep indices `idx`: max over them of ||dZ||_F / ||Z||_F."""
    out = [np.nan]
    for a, b in zip(z[1:], z[:-1]):
        out.append(max(np.linalg.norm(a[i] - b[i]) / np.linalg.norm(a[i]) for i in idx))
    return np.array(out)


def frob_error(z, ref, idx=None):
    """Max over the band (or over `idx`) of ||Z - ref||_F / ||ref||_F per pass, as a fraction."""
    sel = slice(None) if idx is None else idx
    return np.array([(np.linalg.norm(zp[sel] - ref[sel], axis=(1, 2)) / np.linalg.norm(ref[sel], axis=(1, 2))).max() for zp in z])


def settled(cells, changes, tolerance, rule="program"):
    """Replay of adapt.settled and of alternatives on a history up to the current pass (changes[0] is nan)."""
    prior, change = changes[-2], changes[-1]
    growth = min(1.0, cells[-1] / cells[-2] - 1)
    two = not np.isnan(prior) and prior < tolerance
    if rule == "program":
        return change < tolerance * (1.0 if two else growth)
    if rule == "one":
        return change < tolerance
    if rule == "two":
        return change < tolerance and two
    if rule == "three":
        return len(changes) >= 4 and all(c < tolerance for c in changes[-3:])
    if rule == "extrapolated":
        return change < tolerance * growth
    if rule == "two_extrapolated":
        # Two in a row, each of them small enough for the error it leaves behind.
        g0 = min(1.0, cells[-2] / cells[-3] - 1) if len(cells) >= 3 else 1.0
        return change < tolerance * growth and not np.isnan(prior) and prior < tolerance * g0
    raise ValueError(rule)


def replay(cells, changes, tolerance, limit, rule="program", budget=True):
    """The pass at which the loop ends and why: 'settled', 'limit' (passes) or 'budget' (triangles)."""
    cap = max(4 * cells[0], cells[0] + 20000)
    for p in range(1, len(cells)):
        if settled(cells[: p + 1], changes[: p + 1], tolerance, rule):
            return p, "settled"
        if p == limit:
            return p, "limit"
        # The program stops before a mesh that would exceed the budget: cells + 2 * grown. The next mesh is known here.
        if budget and p + 1 < len(cells) and cells[p + 1] > cap:
            return p, "budget"
    return len(cells) - 1, "end of data"


def extrema(y, prominence=0.3):
    """Peaks and valleys of |Z| on a log sweep: (position in grid steps, +1 peak / -1 valley, height), parabola through log |Z|."""
    from scipy.signal import find_peaks

    out, ly = [], np.log(y)
    for s in (1, -1):
        idx, _ = find_peaks(s * ly, prominence=prominence)
        for k in idx:
            den = ly[k - 1] - 2 * ly[k] + ly[k + 1]
            off = 0.5 * (ly[k - 1] - ly[k + 1]) / den if den else 0.0
            out.append((k + off, s, float(np.exp(ly[k] - 0.25 * (ly[k - 1] - ly[k + 1]) * off))))
    return sorted(out)


def resonance_errors(z, ref, hz):
    """Errors of the resonances of every self impedance against the reference, in percent.

    Returns (max |frequency error|, max |height error|, matched, of) over the peaks and valleys of the reference
    (prominence 0.3 in log |Z|). An extremum counts as matched if the tested curve has one of the same kind
    within three grid steps. The sweep must be a plain log sweep apart from a few inserted points.
    """
    step = np.median(np.diff(np.log(hz)))
    lf = np.log(hz)
    df, dh, matched, total = 0.0, 0.0, 0, 0
    for i in range(z.shape[1]):
        a, b = extrema(abs(z[:, i, i])), extrema(abs(ref[:, i, i]))
        for kb, sb, hb in b:
            total += 1
            near = [(abs(ka - kb), ka, ha) for ka, sa, ha in a if sa == sb and abs(ka - kb) <= 3]
            if not near:
                continue
            _, ka, ha = min(near)
            matched += 1
            fa = np.interp(ka, np.arange(len(hz)), lf)
            fb = np.interp(kb, np.arange(len(hz)), lf)
            df = max(df, 100 * abs(np.expm1(fa - fb)))
            dh = max(dh, 100 * abs(ha / hb - 1))
    return df, dh, matched, total
