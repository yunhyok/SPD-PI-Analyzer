"""Is Richardson extrapolation of the reference levels sound? python rich.py board[,..] [levels]

For levels k, 2k, 4k (pitch / level, 4 default passes each): the differences d1 = Z_k - Z_2k and d2 = Z_2k - Z_4k.
Second-order convergence with a common error pattern gives d1 = 4 d2 at every frequency and entry.
Reported: median of |d1| / |d2| over the band, the share of points with a ratio in [2.5, 6], and the cosine
between d1 and d2 as complex vectors (1 = the same pattern).
"""
import sys
import numpy as np
import ana, h
levels = [int(x) for x in sys.argv[2].split(",")] if len(sys.argv) > 2 else [2, 4, 8]
for board in sys.argv[1].split(","):
    zs, cells = [], []
    for k in levels:
        z, c, hz = ana.load_ref(board, k)
        zs.append(z); cells.append(c)
    for a in range(len(levels) - 2):
        d1, d2 = zs[a] - zs[a + 1], zs[a + 1] - zs[a + 2]
        ratio = abs(d1) / np.maximum(abs(d2), 1e-300)
        cos = abs(np.vdot(d2, d1)) / (np.linalg.norm(d1) * np.linalg.norm(d2))
        diag = np.einsum("fii->fi", ratio)
        print(f"{board:9s} levels {levels[a:a+3]} cells {cells[a:a+3]} cell ratios {cells[a+1]/cells[a]:.2f} {cells[a+2]/cells[a+1]:.2f} | |d1|/|d2| self: median {np.median(diag):.2f} P10 {np.percentile(diag,10):.2f} P90 {np.percentile(diag,90):.2f} share in [2.5,6] {np.mean((diag>2.5)&(diag<6)):.2f} | cosine(d1,d2) {cos:.3f} | rel |d2| self med {100*np.median(abs(np.einsum('fii->fi',d2))/abs(np.einsum('fii->fi',zs[a+2]))):.4f}% max {100*np.max(abs(np.einsum('fii->fi',d2))/abs(np.einsum('fii->fi',zs[a+2]))):.3f}%")
