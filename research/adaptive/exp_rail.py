"""Rail-level runs of loop variants, cached: python exp_rail.py board[,..] variant[,..] [force]

Variants (all on the unmodified package, patched at run time):
  cur                      the program's loop, 12 passes, no triangle budget
  p_top p_toplow p_three p_log12 p_low p_peaks p_peaks12      steering probe sets
  i_vol i_zz i_local i_bet i_trans i_uni                      indicators
  m_s30 m_s70 m_s90 m_l00 m_l10 m_l40 m_s30l00 m_s70l00 m_s90l00 m_s50l05   marking share / minimum share
  u_scale                  uniform refinement by the start pitch (new contact rule, no indicator)
  g_071 g_050              global step first (start pitch x 0.707 / x 0.5), then the program's loop
  ref8 ref4 ref2           deep references (pitch / k, no cap, floor 5 um, 4 default passes)
Every variant stops once its mesh reaches cap(start cells).
"""
import sys
import time

import numpy as np

import h
import rail
import variants as V
from h import mesh

def cap(cells0):
    """Largest mesh of a run: 16 times the start, but for large starts 4.5 times or 24,000 cells."""
    return min(16 * cells0, max(4.5 * cells0, 24000))


def stop(history):
    return history[-1].cells >= cap(history[0].cells)


def registry(case, job):
    peaks6, memo6 = V.peak_probes(case, job, 6)
    peaks12, memo12 = V.peak_probes(case, job, 12)
    return {
        "cur": dict(passes=12),
        "p_top": dict(passes=12, fractions=(1.0,)),
        "p_toplow": dict(passes=12, fractions=(1.0, 0.01)),
        "p_three": dict(passes=12, fractions=(1.0, 0.2, 0.01)),
        "p_log12": dict(passes=12, fractions=V.LOG12),
        "p_low": dict(passes=12, fractions=(0.01,)),
        "p_peaks": dict(passes=12, probes=peaks6),
        "p_peaks12": dict(passes=12, probes=peaks12),
        "i_cur": dict(passes=12, etas=V.current),
        "i_vol": dict(passes=12, etas=V.with_volume),
        "i_zz": dict(passes=12, etas=V.zz),
        "i_local": dict(passes=12, etas=V.goal("local")),
        "i_bet": dict(passes=12, etas=V.goal("bet")),
        "i_trans": dict(passes=12, etas=V.goal("local", self_terms=False)),
        "i_uni": dict(passes=6, etas=V.uniform, share=1.0, least=0.0),
        "m_s30": dict(passes=14, share=0.3),
        "m_s70": dict(passes=12, share=0.7),
        "m_s90": dict(passes=10, share=0.9),
        "m_l00": dict(passes=40, least=0.0),
        "m_l10": dict(passes=24, least=0.1),
        "m_l40": dict(passes=10, least=0.4),
        "m_s30l00": dict(passes=60, share=0.3, least=0.0),
        "m_s70l00": dict(passes=30, share=0.7, least=0.0),
        "m_s90l00": dict(passes=16, share=0.9, least=0.0),
        "m_s50l05": dict(passes=30, least=0.05),
    }


def uniform_by_pitch(case, key="u_scale", force=False):
    """Start meshes of finer pitch with the new contact rule: the plain alternative to any indicator."""
    path = h.OUT / f"r_{case.name}_{key}.npz"
    if path.exists() and not force:
        return
    hz = h.sweep(case, rail.POINTS)
    out = {"hz": hz}
    scales = 2.0 ** (-np.arange(0, 9) / 4)  # cells grow by about sqrt(2) per step, up to 16 times
    tri0 = rail.uncapped()
    for job in case.jobs:
        cells, zs, cpu = [], [], []
        limit = None
        for s in scales:
            if limit is not None and cells[0] / s**2 > 1.15 * limit:
                break
            mesh.triangulate = lambda polygon, pitch, contacts, *rest, s=s: tri0(polygon, pitch * s, contacts, *rest)
            try:
                t = time.process_time()
                graph = h.graph_at(case, job, {})
                cpu.append(time.process_time() - t)
            finally:
                mesh.triangulate = h.TRI0
            z, _ = rail.zsweep(graph, hz, case.circuit)
            cells.append(graph.cells)
            zs.append(z)
            limit = cap(cells[0])
        r = job.name
        out[f"cells_{r}"], out[f"z_{r}"], out[f"cpu_{r}"] = np.array(cells), np.array(zs), np.array(cpu)
        out[f"change_{r}"] = np.full(len(cells), np.nan)
    np.savez(path, **out)


if __name__ == "__main__":
    names = sys.argv[1].split(",")
    keys = sys.argv[2].split(",")
    force = len(sys.argv) > 3 and sys.argv[3] == "force"
    for name in names:
        case = h.load(name)
        for key in keys:
            t = time.process_time()
            if key.startswith("ref"):
                level = int(key[3:])
                z, cells, _ = rail.reference(case, level, 4, force=force)
                print(f"{name:9s} {key:9s} cells {cells} {time.process_time() - t:6.1f}s", flush=True)
                continue
            if key == "u_scale":
                uniform_by_pitch(case, force=force)
                d = np.load(h.OUT / f"r_{name}_{key}.npz")
                print(f"{name:9s} {key:9s} cells {[int(c) for c in d['cells_' + case.jobs[0].name]]} {time.process_time() - t:6.1f}s", flush=True)
                continue
            if key.startswith("g_"):
                # Global step first: the start pitch times a factor everywhere, then the program's loop unchanged
                # (program floor of 20 um). Ends at the same mesh size as the other variants: cap(start cells of `cur`).
                scale = {"g_071": 2 ** -0.5, "g_050": 0.5}[key]
                r = case.jobs[0].name
                c0 = int(np.load(h.OUT / f"r_{name}_cur.npz")[f"cells_{r}"][0])
                with rail.deep(scale, floor=20e-6):
                    d = rail.run(case, key, passes=12, force=force, budget=None, stop=lambda hist: hist[-1].cells >= cap(c0))
                ch = d[f"change_{r}"]
                print(
                    f"{name:9s} {key:9s} passes {len(ch) - 1:2d} cells {int(d[f'cells_{r}'][0])}->{int(d[f'cells_{r}'][-1])} (program start {c0}) "
                    f"changes% {' '.join('-' if np.isnan(c) else f'{100 * c:.2f}' for c in ch[:13])} {time.process_time() - t:6.1f}s",
                    flush=True,
                )
                continue
            # One rail per board in every board of this track: the registry is built for the first.
            reg = registry(case, case.jobs[0])
            options = dict(reg[key])
            passes = options.pop("passes")
            d = rail.run(case, key, passes=passes, force=force, budget=None, stop=stop, **options)
            r = case.jobs[0].name
            ch = d[f"change_{r}"]
            print(
                f"{name:9s} {key:9s} passes {len(ch) - 1:2d} cells {int(d[f'cells_{r}'][0])}->{int(d[f'cells_{r}'][-1])} "
                f"changes% {' '.join('-' if np.isnan(c) else f'{100 * c:.2f}' for c in ch[:13])} {time.process_time() - t:6.1f}s"
                + (" ROM-WARNED" if d[f"warned_{r}"].any() else ""),
                flush=True,
            )
