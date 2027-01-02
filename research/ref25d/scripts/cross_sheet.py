"""Transfer impedance between two cavities that share a sheet (nothing joined): exact value and the
program as a complex ratio to it.  d: P1 (power - lower GND) to P4 (power - upper GND), through the
power sheet.  g: P1 (upper rail sheet - GND) to P2 (lower rail sheet - GND), through the GND sheet."""
import numpy as np
import cases

f = cases.F
print("case entry | f | exact 2.5D (series), ohm | mlplane / exact | program uniform / exact | adaptive / exact | GND sheet Z = 0, adaptive / exact")
for name, (i, j) in (("d", (0, 3)), ("g", (0, 1))):
    z = {tag: np.load(f"{cases.ROOT}/out/{tag}.npz")["z"][:, i, j] for tag in
         (f"series_{name}", f"ref_{name}", f"prog_{name}_uniform", f"prog_{name}_adaptive", f"prog0_{name}_adaptive")}
    base = z[f"series_{name}"]
    for target in (1e5, 1e6, 1e7, 1e8, 1e9, 3e9):
        n = int(np.argmin(abs(f - target)))
        cells = " | ".join(f"{(v[n] / base[n]).real:+.3g}{(v[n] / base[n]).imag:+.3g}j" for tag, v in z.items() if not tag.startswith("series"))
        print(f"{name} Z({cases.CASES[name]['ports'][i][0]},{cases.CASES[name]['ports'][j][0]}) | {f[n]:.3g} Hz | {base[n].real:+.3e}{base[n].imag:+.3e}j | {cells}")
