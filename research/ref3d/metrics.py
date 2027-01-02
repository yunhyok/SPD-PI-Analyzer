"""Figures of merit of an impedance curve and differences between two curves.

usage: metrics.py reference.npz other.npz [other2.npz ...]   (npz with f_ghz and z of shape (nf, n, n))
"""
import json, sys
import numpy as np


def features(f_ghz, z11, peaks_above=1.0):
    """Low-frequency C and L, the series resonance, and the parallel resonances (frequency, |Z|) of a self impedance."""
    f = np.asarray(f_ghz, float)
    w = 2 * np.pi * f * 1e9
    c0 = -1 / (w[0] * z11[0].imag)
    cross = np.flatnonzero((z11.imag[:-1] < 0) & (z11.imag[1:] >= 0))
    fs = None
    if len(cross):
        i = cross[0]
        fs = f[i] - z11.imag[i] * (f[i + 1] - f[i]) / (z11.imag[i + 1] - z11.imag[i])
    # w Im Z = -1/C + w^2 L + w^4 q  below 0.6 of the series resonance (or 1 GHz)
    sel = f <= 0.6 * (fs or 1.0 / 0.6)
    x = w[sel] ** 2
    coef = np.linalg.lstsq(np.column_stack((np.ones(sel.sum()), x / x[-1], (x / x[-1]) ** 2)), w[sel] * z11.imag[sel], rcond=None)[0]
    mag = np.abs(z11)
    peaks = []
    for i in range(1, len(f) - 1):
        if f[i] > peaks_above and mag[i] > mag[i - 1] and mag[i] >= mag[i + 1]:
            a, b, c = np.log(mag[i - 1 : i + 2])
            x0, x1, x2 = f[i - 1 : i + 2]
            if abs((x1 - x0) - (x2 - x1)) < 1e-9 * x1:  # uniform steps: parabola through three points
                d = 0.5 * (a - c) / (a - 2 * b + c)
                peaks.append((x1 + d * (x1 - x0), float(np.exp(b - 0.25 * (a - c) * d))))
            else:
                peaks.append((x1, float(mag[i])))
    return {"C_pF": c0 * 1e12, "C_fit_pF": -1e12 / coef[0], "L_pH": coef[1] / x[-1] * 1e12, "f_series_GHz": fs,
            "L_series_pH": None if fs is None else 1e12 / ((2 * np.pi * fs * 1e9) ** 2 * c0), "R_at_series_mOhm": None if fs is None else float(np.interp(fs, f, z11.real) * 1e3),
            "peaks": peaks}


def difference(f_ghz, z, zref, bands=((0.0, 1.0), (1.0, 6.0), (6.0, 12.5))):
    """Relative difference of |Z| and of complex Z against a reference, per entry and band."""
    f = np.asarray(f_ghz, float)
    n = z.shape[1]
    out = {}
    for i, j in [(k, k) for k in range(n)] + [(i, j) for i in range(n) for j in range(i)]:
        mag = np.abs(np.abs(z[:, i, j]) / np.abs(zref[:, i, j]) - 1)
        cx = np.abs(z[:, i, j] - zref[:, i, j]) / np.abs(zref[:, i, j])
        row = {"all": [float(np.median(mag)), float(np.percentile(mag, 90)), float(mag.max()), float(f[mag.argmax()]), float(np.median(cx)), float(np.percentile(cx, 90))]}
        for lo, hi in bands:
            s = (f >= lo) & (f < hi)
            if s.any():
                row[f"{lo:g}-{hi:g}"] = [float(np.median(mag[s])), float(np.percentile(mag[s], 90)), float(mag[s].max())]
        out[f"Z{i + 1}{j + 1}"] = row
    return out


def match_peaks(peaks, ref_peaks, window=0.08):
    """Pairs (f_ref, f, |Z|_ref, |Z|) of peaks within a relative frequency window."""
    rows = []
    for fr, zr in ref_peaks:
        near = [(abs(fp / fr - 1), fp, zp) for fp, zp in peaks if abs(fp / fr - 1) < window]
        if near:
            _, fp, zp = min(near)
            rows.append((fr, fp, zr, zp))
    return rows


def report(ref, others, labels=None, entry=0):
    """Text table: features of the reference and of each other curve, then differences."""
    lines = []
    fr = features(ref["f_ghz"], ref["z"][:, entry, entry])
    rows = [("reference", fr)] + [(labels[k] if labels else f"other{k}", features(o["f_ghz"], o["z"][:, entry, entry])) for k, o in enumerate(others)]
    lines.append(f"| curve | C(50 MHz) pF | L low-f pH | f_series GHz | L_series pH | peaks: f GHz (|Z| ohm) |")
    lines.append("|---|---|---|---|---|---|")
    for label, ft in rows:
        pk = ", ".join(f"{a:.3f} ({b:.2f})" for a, b in ft["peaks"][:6])
        fs = "-" if ft["f_series_GHz"] is None else f"{ft['f_series_GHz']:.4f}"
        ls = "-" if ft["L_series_pH"] is None else f"{ft['L_series_pH']:.1f}"
        lines.append(f"| {label} | {ft['C_pF']:.3f} | {ft['L_pH']:.1f} | {fs} | {ls} | {pk} |")
    for k, o in enumerate(others):
        n = min(len(o["f_ghz"]), len(ref["f_ghz"]))
        assert np.allclose(o["f_ghz"][:n], ref["f_ghz"][:n])
        d = difference(ref["f_ghz"][:n], o["z"][:n], ref["z"][:n])
        label = labels[k] if labels else f"other{k}"
        for key, row in d.items():
            bands = "; ".join(f"{b}: {100 * v[0]:.2f}/{100 * v[1]:.2f}/{100 * v[2]:.1f}" for b, v in row.items() if b != "all")
            a = row["all"]
            lines.append(f"{label} {key}: | |Z| dev median {100 * a[0]:.2f} % P90 {100 * a[1]:.2f} % max {100 * a[2]:.1f} % (at {a[3]:.3f} GHz); complex median {100 * a[4]:.2f} % P90 {100 * a[5]:.2f} %; bands GHz median/P90/max %: {bands}")
    return "\n".join(lines)


if __name__ == "__main__":
    load = lambda p: {k: v for k, v in np.load(p).items() if k in ("f_ghz", "z")}
    print(report(load(sys.argv[1]), [load(p) for p in sys.argv[2:]], labels=[p.split("/")[-1].removesuffix(".npz") for p in sys.argv[2:]]))


def poles(f_ghz, z, f_lo, f_hi, count=1):
    """Natural frequencies (GHz) and Q of the resonances between f_lo and f_hi, common to all entries of z.

    Rational least squares (Levy) of every entry in the variable f - centre with one common denominator of
    degree count and numerators of degree count + 2 (a smooth background, e.g. a series inductance, is
    absorbed). Unlike the maximum of |Z| the pole does not depend on the port that is looked at."""
    f = np.asarray(f_ghz, float)
    sel = (f >= f_lo) & (f <= f_hi)
    s = 1j * (f[sel] - 0.5 * (f_lo + f_hi)) / (0.5 * (f_hi - f_lo))  # centred and scaled
    cols = z.reshape(len(f), -1)[sel]
    n, nd, nn = cols.shape[1], count, count + 3  # in the shifted variable a resonance is one pole
    weight = np.ones(len(s))
    for _ in range(8):  # Sanathanan-Koerner: reweight by the previous denominator, else the fit is biased
        rows, rhs = [], []
        for k in range(n):
            a = np.zeros((len(s), nd + n * nn), complex)
            a[:, :nd] = -cols[:, k, None] * s[:, None] ** np.arange(nd)
            a[:, nd + k * nn : nd + (k + 1) * nn] = s[:, None] ** np.arange(nn)
            scale = weight / np.abs(cols[:, k]).max()
            rows.append(a * scale[:, None])
            rhs.append(cols[:, k] * s**nd * scale)
        a, b = np.vstack(rows), np.concatenate(rhs)
        x = np.linalg.lstsq(a, b, rcond=None)[0]  # complex coefficients: the variable is a shifted one
        den = np.r_[x[:nd], 1.0]
        weight = 1 / np.abs((s[:, None] ** np.arange(nd + 1)) @ den)
    roots = np.roots(den[::-1])
    out = []
    for r in roots:  # the shift of the variable makes the fit a baseband one: every root is one resonance
        fp = r.imag * 0.5 * (f_hi - f_lo) + 0.5 * (f_lo + f_hi)
        width = -r.real * 0.5 * (f_hi - f_lo)
        if f_lo <= fp <= f_hi and width > 0:
            out.append((fp, fp / (2 * width)))
    return sorted(out)
