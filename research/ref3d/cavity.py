"""Analytic impedance of a rectangular plane pair with magnetic side walls (2-D cavity series).

Derivation (e^{+jwt}): between two PEC plates a distance h apart the field is E_z(x, y) only, and
V = -E_z h obeys  lap V + k^2 V = -j w mu h J_z,  dV/dn = 0 on the rim,  k^2 = w^2 mu eps (1 - j tand).
With psi_mn = cos(m pi x / a) cos(n pi y / b),  int psi_mn^2 = a b / (e_m e_n)  (e_0 = 1, else 2),
a port i that carries I_i uniformly over the rectangle (x_i, y_i, wx_i, wy_i) and whose voltage is the
mean of V over that rectangle gives

  Z_ij = j w mu h / (a b) * sum_mn e_m e_n c_mn(i) c_mn(j) / (k_m^2 + k_n^2 - k^2),
  c_mn(i) = cos(k_m x_i) cos(k_n y_i) sinc(k_m wx_i / 2) sinc(k_n wy_i / 2),  sinc(t) = sin(t) / t.

The n-sum is done in closed form only where the port is a line (wy = 0) - here it is summed numerically.
SI units. Lossless plates.
"""
import numpy as np

MU = 4e-7 * np.pi
EPS = 8.8541878128e-12


def _sinc(t):
    return np.sinc(t / np.pi)


def cavity_z(hz, a, b, h, er, tand, ports, terms=1500):
    """ports: rows (x, y, wx, wy) in metres. Returns Z of shape (len(hz), n, n)."""
    hz = np.atleast_1d(np.asarray(hz, float))
    ports = np.atleast_2d(np.asarray(ports, float))
    km = np.arange(terms) * np.pi / a
    kn = np.arange(terms) * np.pi / b
    em = np.where(np.arange(terms) == 0, 1.0, 2.0)
    fx = [np.cos(km * x) * _sinc(km * wx / 2) for x, _, wx, _ in ports]
    fy = [np.cos(kn * y) * _sinc(kn * wy / 2) for _, y, _, wy in ports]
    k2 = km[:, None] ** 2 + kn[None, :] ** 2
    n = len(ports)
    z = np.empty((len(hz), n, n), complex)
    for f, w in enumerate(2 * np.pi * hz):
        inv = 1.0 / (k2 - w * w * MU * EPS * er * (1 - 1j * tand))
        for i in range(n):
            for j in range(i, n):
                s = (em * fx[i] * fx[j]) @ inv @ (em * fy[i] * fy[j])
                z[f, i, j] = z[f, j, i] = 1j * w * MU * h / (a * b) * s
    return z


def resonances(a, b, er, count=8):
    """Lossless resonance frequencies f_mn of the magnetic-wall cavity, ascending, with (m, n)."""
    rows = [(np.hypot(m / a, n / b) / (2 * np.sqrt(MU * EPS * er)), m, n) for m in range(12) for n in range(12) if m + n]
    return sorted(rows)[:count]


if __name__ == "__main__":
    # self-check 1: low-frequency limit is the plate capacitance; 2: truncation converged.
    a, b, h, er = 30e-3, 20e-3, 100e-6, 4.0
    port = [(7e-3, 6e-3, 0.4e-3, 0.4e-3)]
    z = cavity_z([1e6], a, b, h, er, 0.0, port)[0, 0, 0]
    c = -1 / (2 * np.pi * 1e6 * z.imag)
    assert abs(c / (EPS * er * a * b / h) - 1) < 1e-4, c
    z1 = cavity_z([1e9, 2.6e9], a, b, h, er, 0.02, port, terms=1500)[:, 0, 0]
    z2 = cavity_z([1e9, 2.6e9], a, b, h, er, 0.02, port, terms=3000)[:, 0, 0]
    assert np.all(abs(z1 / z2 - 1) < 2e-4), abs(z1 / z2 - 1)
    print("cavity.py self-check ok: C =", c, "F; truncation", abs(z1 / z2 - 1), "f_mn GHz:", [(round(f / 1e9, 4), m, n) for f, m, n in resonances(a, b, er, 5)])
