"""Index large text layouts once. Workers map only the records of their own nets."""

from __future__ import annotations

import re
from array import array
from collections import defaultdict
from dataclasses import dataclass, field
from functools import lru_cache
from math import isfinite, pi, radians, tan
from mmap import ACCESS_READ, mmap
from pathlib import Path

import numpy as np
import shapely as sh

_SCALES = {
    "": 1,
    "m": 0.001,
    "mm": 0.001,
    "cm": 0.01,
    "u": 1e-6,
    "um": 1e-6,
    "mil": 25.4e-6,
    "in": 0.0254,
    "inch": 0.0254,
    "nm": 1e-9,
    "n": 1e-9,
}
_ATTR = re.compile(r'(\w+)\s*=\s*("[^"]*"|\S+)')
_LENGTH = re.compile(r"([+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)([a-zA-Zµμ]*)")


def decode(data):
    try:
        return data.decode()
    except UnicodeDecodeError:
        return data.decode("cp949", "backslashreplace")


@lru_cache(32768)
def length(token):
    match = _LENGTH.fullmatch(token)
    if match:
        unit = match[2].casefold().replace("μ", "u")
        value = float(match[1]) * _SCALES.get(unit, float("nan"))
        if isfinite(value):
            return value
    raise ValueError(f"길이 단위 또는 숫자 확인 필요 · {token[:60]}")


def attrs(line):
    return {k.lower(): v.strip('"') for k, v in _ATTR.findall(line)}


def record(data, offset):
    end = data.find(b"\n", offset)
    while end >= 0:
        i = end + 1
        while data[i : i + 1] in (b" ", b"\t"):
            i += 1
        if data[i : i + 1] != b"+":
            break
        end = data.find(b"\n", i)
    raw = data[offset : end if end >= 0 else len(data)]
    return decode(re.sub(rb"\r?\n[ \t]*\+", b" ", raw) if b"\n" in raw else raw).strip()


@dataclass
class Layer:
    z: float
    t: float
    width: float
    sigma: float
    er: float
    loss: float
    narrowing: float = 0.0


@dataclass
class Sheet:
    layer: str
    shape: sh.Geometry
    fill: float
    capacitance: float = 0.0
    loss: float = 0.0
    gap: float = 0.0
    split: float = 1.0
    contacts: dict = field(default_factory=dict)
    apertures: np.ndarray = field(default_factory=lambda: np.empty((0, 4)))
    returns: list = field(default_factory=list)


@dataclass
class Net:
    nodes: array = field(default_factory=lambda: array("Q"))
    lines: array = field(default_factory=lambda: array("Q"))
    shapes: dict = field(default_factory=dict)
    sheets: list[Sheet] = field(default_factory=list)


@dataclass
class Layout:
    path: Path
    nets: dict
    terminals: dict
    layers: dict
    pads: dict
    warnings: list[str]


def _stack(rows, warnings):
    layers, patches, pads, metals, dielectrics = {}, {}, {}, {}, {}
    material = None
    depth = 0.0
    stack = []
    packages = 0
    pad = pad_layer = None
    angles = {}
    for line in rows:
        words = line.split()
        key = words[0].lower()
        a = attrs(line)
        if key == ".package":
            packages += 1
            if packages > 1:
                raise ValueError("여러 .Package를 동시에 해석할 수 없습니다.")
        elif key == ".trapezoidaltraceangle":
            angle = float(a["angle"].lower().removesuffix("deg").removesuffix("°"))
            if not 0 < angle < 180:
                raise ValueError("배선 단면 각도 확인 필요")
            angles[a["layer"]] = angle
        elif key == ".metalmodel":
            material = metals.setdefault(words[1].casefold(), [])
        elif key == ".dielectricmodel":
            material = dielectrics.setdefault(words[1].casefold(), []) if "temperature" not in a else None
        elif key in (".endmetalmodel", ".enddielectricmodel"):
            material = None
        elif material is not None:
            material.append(tuple(map(float, words[:3])))
        elif key.startswith("patch") and "layer" in a and "shape" in a:
            if any(float(a.get(k, "0").removesuffix("mm")) for k in ("rotation", "offsetx", "offsety")):
                raise ValueError("회전 또는 이동된 Patch는 지원하지 않습니다.")
            patches[a["shape"]] = a["layer"]
        elif key.startswith(("signal", "plane", "medium")) and "thickness" in a:
            t = length(a["thickness"])
            if t <= 0:
                raise ValueError(f"적층 두께 확인 필요 · {words[0]}")
            stack.append((words[0], depth, t, a))
            if "shape" in a:
                patches[a["shape"]] = words[0]
            depth += t
        elif key == ".padstackdef":
            pad = words[1]
            pad_layer = None
            radii = []
            for token in words[2:4]:
                if not _LENGTH.fullmatch(token):
                    break
                radii.append(length(token))
            if radii and radii[0] > 0:
                pads[words[1]] = (radii[0], radii[1] if len(radii) > 1 else 0.0)
        elif key == ".paddef":
            pad_layer = words[1]
        elif key == "regular" and pad and pad_layer:
            kind = words[1].lower()
            if kind in ("circle", "square", "box", "roundedrect_x", "roundedrect_y"):
                w = length(words[2])
                h = w if kind in ("circle", "square") else length(words[3])
                pads[pad, pad_layer] = (w, 0.0) if kind == "circle" else (w / 2, h / 2)
        elif key == ".endpadstackdef":
            pad = pad_layer = None
    unknown = set()
    for i, (name, z, t, a) in enumerate(stack):
        if name.lower().startswith("medium"):
            continue
        if name in layers:
            raise ValueError(f"중복 레이어 · {name}")
        rho = metals.get(a.get("material", "copper").casefold())
        sigma = min(rho, key=lambda x: abs(x[0] - 20))[1] if rho else float(a.get("conductivity", 5.8e7))
        medium = (
            stack[i + 1][3] if i + 1 < len(stack) and stack[i + 1][0].lower().startswith("medium") else {}
        )
        dielectric = medium.get("material", a.get("dielectricmaterial", "")).casefold()
        table = dielectrics.get(dielectric)
        if table:
            _, er, loss = min(table, key=lambda x: abs(x[0] - 1000))
        elif dielectric == "air":
            er, loss = 1.0, 0.0
        else:
            er = float(medium.get("permittivity", medium.get("er", 4.0)))
            loss = float(medium.get("losstangent", 0.015))
            if medium and "permittivity" not in medium and "er" not in medium:
                unknown.add(dielectric or "미지정")
        if not all(isfinite(v) for v in (sigma, er, loss)) or sigma <= 0 or er <= 0 or loss < 0:
            raise ValueError(f"물성값 확인 필요 · {name}")
        narrowing = t * tan(radians(abs(90 - angles.get(name, 90))))
        layers[name] = Layer(z + t / 2, t, length(a.get("width", "0")), sigma, er, loss, narrowing)
    if unknown:
        warnings.append(f"유전체 물성 미확인 {len(unknown)}종 · εr=4, tanδ=0.015 기본값 사용")
    if not layers:
        raise ValueError("두께 정보가 있는 적층(Signal 또는 Plane)이 필요합니다.")
    return layers, patches, pads


def _shape(line):
    tokens = (_ATTR.sub("", line) if "=" in line else line).split()
    kind = tokens.pop(0).lower()
    while tokens and (
        tokens[0].lower() in ("sub-element", "padshape", "tab", "fillet")
        or tokens[0].lower().endswith(("hole_a", "hole_m"))
    ):
        tokens.pop(0)
    if kind.startswith("circle"):
        x, y, r = map(length, tokens)
        return sh.Point(x, y).buffer(r)
    if kind.startswith("box"):
        x, y, w, h = map(length, tokens)
        return sh.box(x, y, x + w, y + h)
    if not kind.startswith("polygon") or len(tokens) < 6 or len(tokens) % 2:
        raise ValueError(f"지원하지 않는 평면 형상 · {kind[:80]}")
    if all(t.endswith("mm") for t in tokens):
        xy = np.fromstring(" ".join(tokens).replace("mm", ""), sep=" ") * 0.001
    else:
        xy = np.fromiter(map(length, tokens), float)
    if not np.isfinite(xy).all():
        raise ValueError("평면 좌표 확인 필요")
    poly = sh.Polygon(xy.reshape(-1, 2))
    return poly if poly.is_valid else poly.buffer(0)


def _sheet(data, layer, objects):
    positives = [_shape(record(data, p)) for p in objects[0]]
    if not positives:
        return None
    region = sh.union_all(positives)
    # Retain the location and record of every small opening for local refinement.
    threshold = region.area / 2500
    holes = []
    small = []
    for offset in objects[1]:
        line = record(data, offset)
        if line[:6].lower() == "circle":
            x, y, radius = map(length, line.split()[-3:])
            if pi * radius**2 < threshold:
                small.append((x, y, pi * radius**2, offset))
                continue
        hole = _shape(line)
        if hole.area < threshold:
            if hole.area:
                p = hole.centroid
                small.append((p.x, p.y, hole.area, offset))
        else:
            holes.append(hole)
    if holes:
        region = region.difference(sh.union_all(holes))
    if region.area > 0:
        apertures = np.asarray(small, dtype=float).reshape(-1, 4)
        area = apertures[:, 2].sum()
        return Sheet(layer, region, max(0.05, 1 - area / region.area), apertures=apertures)


def _surface(path, layer, objects):
    with path.open("rb") as f, mmap(f.fileno(), 0, access=ACCESS_READ) as data:
        return _sheet(data, layer, objects)


def read_layout(path, circuit, update, pool=None):
    wanted = {pin for p in circuit.ports for pin in (*p.positive, *p.negative)}
    wanted.update(pin for part in circuit.parts for pin in (part.a, part.b))
    nets, terminals, rows, warnings = defaultdict(Net), {}, [], []
    current = None
    material = False
    with path.open("rb") as stream, mmap(stream.fileno(), 0, access=ACCESS_READ) as data:
        count = 0
        while True:
            pos = data.tell()
            raw = data.readline()
            if not raw:
                break
            count += 1
            if count % 50000 == 0:
                update(5 + int(13 * pos / len(data)), f"도면 색인 · {count:,}행")
            raw = raw.lstrip()
            if not raw or raw.startswith((b"*", b"+", b"-")):
                continue
            key = raw.split(None, 1)[0]
            head = key[:5].lower()
            if head.startswith(b"node"):
                node, _, name = key.partition(b"::")
                nets[name].nodes.append(pos)
                node = decode(node)
                if node in wanted:
                    if node in terminals:
                        raise ValueError(f"단자 Node 중복 · {node}")
                    terminals[node] = (decode(name), pos)
            elif head == b"trace" or head.startswith(b"via"):
                name = key.partition(b"::")[2]
                if not name and b"::" in raw:
                    labels = {t.split(b"::", 1)[1] for t in raw.split() if b"::" in t}
                    if len(labels) == 1:
                        name = labels.pop()
                nets[name].lines.append(pos)
            elif head == b".shap" and key.lower() == b".shape":
                current = decode(raw.split()[1])
            elif key.lower() == b".endshape":
                current = None
            elif current and b"::" in key:
                name = key.partition(b"::")[2]
                neg = name.endswith(b"-")
                if neg or name.endswith(b"+"):
                    name = name[:-1]
                nets[name].shapes.setdefault(current, ([], []))[neg].append(pos)
            elif material or head in (
                b".pack",
                b".pads",
                b".padd",
                b"regul",
                b".endp",
                b".meta",
                b".diel",
                b".trap",
                b"signa",
                b"plane",
                b"mediu",
                b"patch",
            ):
                material = (
                    material or key.lower() in (b".metalmodel", b".dielectricmodel")
                ) and not head.startswith(b".end")
                rows.append(record(data, pos))
        if wanted - terminals.keys():
            raise ValueError(f"단자 Node를 찾을 수 없습니다 · {min(wanted - terminals.keys())}")
        for pin, (net, _) in terminals.items():
            if net in circuit.inactive_nets or circuit.terminal_nets.get(pin, net) != net:
                raise ValueError(f"단자 NET 불일치 또는 비활성 · {pin} · {net}")
        layers, patches, pads = _stack(rows, warnings)
        active = {terminals[k][0] for k in wanted}
        selected = {decode(k): v for k, v in nets.items() if decode(k) in active}
        if "" in selected:
            raise ValueError("단자 Node의 NET 이름이 없습니다.")
        if b"" in nets and nets[b""].lines:
            warnings.append(f"NET 미지정 Trace·Via {len(nets[b''].lines):,}개 제외")
        work = []
        for net in selected.values():
            for name, objects in net.shapes.items():
                layer = patches.get(name, name.removesuffix("pkgshape"))
                if layer not in layers:
                    raise ValueError(f"Shape의 적층 위치 확인 필요 · {name}")
                work.append((net, layer, objects))
            net.shapes.clear()
        work.sort(key=lambda args: -len(args[2][1]))
        if pool:
            futures = [pool.submit(_surface, path, layer, obj) for _, layer, obj in work]
        for i, (net, layer, obj) in enumerate(work):
            update(18 + int(9 * i / len(work)), f"도체 면적 · {i + 1}/{len(work)} 영역")
            sheet = futures[i].result() if pool else _sheet(data, layer, obj)
            if sheet is not None:
                net.sheets.append(sheet)
    return Layout(path, selected, terminals, layers, pads, warnings)
