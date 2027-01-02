"""Contacts per power sheet: python contacts.py TREE board stop"""
import sys
sys.path.insert(0, sys.argv[1])
from pathlib import Path
from collections import Counter
from pi_analyzer import mesh, geometry
from pi_analyzer.api import inspect_spd
from pi_analyzer.circuits import read_circuits
from pi_analyzer.geometry import plan, extract
from pi_analyzer.layout import read_layout
inner = mesh.planar
def spy(graph, name, sheet, layer, locations, max_hz, data=None, terminals=()):
    before = len(graph.bridges)
    out = inner(graph, name, sheet, layer, locations, max_hz, data, terminals)
    pos = {(round(x, 7), round(y, 7)) for x, y, _ in locations}
    print(f"   {sheet.layer}: {len(locations)} locations, {len(pos)} positions, returns {[(o, round(c*1e12)) for o, c, *_ in sheet.returns]}, bridges {len(graph.bridges)-before}", flush=True)
    return out
geometry.planar = spy
path = Path(sys.argv[2]); c = read_circuits(path); layout = read_layout(path, c, lambda *_: None); jobs, _ = plan(layout, c)
print(path.name, 'ports', len(c.ports), 'parts', len(c.parts), 'models', Counter(p.model for p in c.parts).most_common(6))
for job in jobs:
    print(job.name); g = extract(job, float(sys.argv[3])); print('   bridges', len(g.bridges), 'taps', len(g.taps), Counter(type(b.spec).__name__ + ':' + str(b.spec[0]) + (':sheet' if b.sheet else '') + (':pins' if b.pins else '') for b, _ in g.bridges))
