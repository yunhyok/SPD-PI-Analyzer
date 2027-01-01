"""Read only the circuit, port and sweep sections of a prepared text SPD."""

import math
import re
from collections import Counter
from dataclasses import dataclass, field
from mmap import ACCESS_READ, mmap
from pathlib import Path

from .spice import Model, parse_model


@dataclass(frozen=True, slots=True)
class Port:
    name: str
    positive: tuple[str, ...]
    negative: tuple[str, ...]


@dataclass(frozen=True, slots=True)
class Part:
    name: str
    a: str
    b: str
    model: str


@dataclass(frozen=True, slots=True)
class Circuits:
    ports: tuple[Port, ...]
    parts: tuple[Part, ...]
    models: dict[str, Model]
    start_hz: float
    stop_hz: float
    z0: float
    points: int
    warnings: tuple[str, ...]
    logarithmic: bool = True
    terminal_nets: dict[str, str] = field(default_factory=dict)
    inactive_nets: frozenset[str] = frozenset()


_ENDS = {
    b".partialckt": (b".endpartialckt", b".endp"),
    b".connect": (b".endc",),
    b".port": (b".endport",),
    b".netlist": (b".endnetlist",),
}
_SETTINGS = (b".frequencysweep", b".referenceimpedance", b".referenceimpedance2")
_NODE = re.compile(r"(?:[^:\s]+\.)?(Node[^:\s]+)(?::{1,2}([^:\s]\S*))?", re.IGNORECASE)
_UNSELECTED = re.compile(r"(?im)^[ \t]*([^\s:]+)::Unselected(?=\|\||\s|$)")
_OPTIONS = re.compile(r"\b(usage|checked|absent)\s*=\s*(\S+)", re.IGNORECASE)


def _decode(raw):
    try:
        return raw.decode("utf-8")
    except UnicodeDecodeError:
        try:
            return raw.decode("cp949")
        except UnicodeDecodeError as exc:
            raise ValueError("SPD 문자 인코딩 확인 필요 · UTF-8 또는 CP949") from exc


def _sections(data):
    # The leading newline lets the regex engine skip the body of every geometry record.
    first = 3 if data[:3] == b"\xef\xbb\xbf" else 0
    # A list: a search that is still open when an error is raised keeps the map from closing, and that
    # failure would take the place of the error.
    starts = [first, *(m.start() + 1 for m in re.finditer(rb"\n[ \t]*\.", data))]
    current, start = None, first
    settings = True
    for pos in starts:
        fields = data[pos : pos + 64].partition(b"\n")[0].split(None, 1)
        if not fields:
            continue
        key = fields[0].partition(b"=")[0].lower()
        if current and key in _ENDS[current]:
            yield current, _decode(data[start:pos])
            current = None
        elif key in _ENDS:
            if current:
                raise ValueError(f"SPD {current.decode()} 종료 행 누락")
            current, start = key, pos
        elif not current:
            if key == b".powersi":
                settings = True
            elif key in (b".endpowersi", b".wave3d", b".3demcap", b".3demind", b".optimizepi"):
                settings = False
            elif settings and key in _SETTINGS:
                end = data.find(b"\n", pos)
                while end >= 0 and data[end + 1 : end + 2] == b"+":
                    end = data.find(b"\n", end + 1)
                yield key, _decode(data[pos : end if end >= 0 else len(data)])
    if current:
        raise ValueError(f"SPD {current.decode()} 종료 행 누락")


def _records(block, connection=False):
    records = []
    for raw in block.splitlines():
        line = raw.strip()
        if not line or line.startswith("*"):
            continue
        if line.startswith(("+ ", "+\t")) and (not connection or not _NODE.fullmatch(line[1:].strip())):
            records[-1].append(line[1:].strip())
            continue
        records.append([line])
    return [" ".join(row) for row in records]


def _terminal(token, nets, context):
    node = _NODE.fullmatch(token)
    if not node:
        raise ValueError(f"단자 형식 확인 필요 · {context} · {token[:60]}")
    name, net = node.groups()
    if net and nets.setdefault(name, net) != net:
        raise ValueError(f"같은 단자에 서로 다른 NET 표시 · {name} · {context}")
    return name


def _ports(blocks, inactive, notices, nets):
    ports = []
    seen = set()
    for block in blocks:
        for record in _records(block)[1:]:
            name, *tokens = record.split()
            if name in seen:
                raise ValueError(f"중복 포트 이름 · {name}")
            seen.add(name)
            sides = {"positiveterminal": [], "negativeterminal": []}
            side = None
            skip = False
            for token in tokens:
                key = token.lower()
                if key in sides:
                    side = sides[key]
                elif side is not None:
                    node = _terminal(token, nets, name)
                    skip |= nets.get(node) in inactive
                    side.append(node)
            if skip:
                notices["선택 해제된 넷의 포트 제외"] += 1
                continue
            positive, negative = (tuple(dict.fromkeys(nodes)) for nodes in sides.values())
            if not positive or not negative or set(positive).intersection(negative):
                raise ValueError(f"포트의 양극·음극 노드 누락 또는 중복 · {name}")
            ports.append(Port(name, positive, negative))
    if not ports:
        raise ValueError("활성 포트가 없습니다. SPD의 .Port 단자와 넷 선택 상태를 확인하세요.")
    return tuple(ports)


def _disabled(header):
    attrs = _OPTIONS.findall(header.lower())
    options = dict(attrs)
    if len(options) != len(attrs) or any(
        options.get(k, "0") not in ("0", "1") for k in ("absent", "checked")
    ):
        raise ValueError(".Connect 활성 설정 확인 필요")
    raw = options.get("usage", "0")
    try:
        code = int(raw, 8 if raw.startswith("0") and raw.isdecimal() else 0)
    except ValueError:
        raise ValueError(".Connect Usage 형식 확인 필요") from None
    # Same PI activation triplet as SPD Model Injector. Checked is independent of Usage.
    state = (code >> 3) & 7
    if code < 0 or "_" in raw or state not in (0, 1, 7):
        raise ValueError(f"지원하지 않는 .Connect Usage · {raw[:60]}")
    return options.get("absent") == "1" or state == 7


def _parts(connections, definitions, inactive, notices, nets):
    refs = set()
    models = {}
    parts = []
    for block in connections:
        header, *lines = _records(block, connection=True)
        fields = header.split(maxsplit=3)
        if len(fields) < 3 or fields[1] in refs:
            raise ValueError(f".Connect 이름 누락 또는 중복 · {header[:60]}")
        ref, name = fields[1:3]
        refs.add(ref)
        if _disabled(fields[3] if len(fields) > 3 else ""):
            notices["비활성 부품 제외"] += 1
            continue
        if name not in definitions:
            notices[".PartialCkt 정의가 없는 부품 제외"] += 1
            continue
        spec, elements = definitions[name]
        if not elements:
            notices["회로 소자가 없는 패키지·부품 제외"] += 1
            continue
        pins = {}
        skip = False
        for line in lines:
            pair = line.split()
            if len(pair) != 2 or pair[0].casefold() in pins:
                raise ValueError(f".Connect 핀 형식 또는 중복 확인 필요 · {ref}")
            node = _terminal(pair[1], nets, ref)
            skip |= nets.get(node) in inactive
            pins[pair[0].casefold()] = node
        if skip:
            notices["선택 해제된 넷의 부품 제외"] += 1
            continue
        if name not in models:
            try:
                models[name] = parse_model(spec, elements)
            except ValueError as exc:
                raise ValueError(f"활성 모델 {name} ({ref}) · {exc}") from exc
        a, b = models[name].pins
        if pins.keys() != {a, b} or pins[a] == pins[b]:
            raise ValueError(f".Connect와 ExtNode 핀 불일치 또는 단락 · {ref}")
        parts.append(Part(ref, pins[a], pins[b], name))
    return tuple(parts), models


def _hz(value):
    match = re.fullmatch(r"\+?((?:\d+\.?\d*|\.\d+)(?:e[+-]?\d+)?)([kmgt]?)(?:hz)?", value.lower())
    if not match:
        raise ValueError("주파수 단위 확인 필요")
    result = float(match[1]) * {"": 1, "k": 1e3, "m": 1e6, "g": 1e9, "t": 1e12}[match[2]]
    if not math.isfinite(result):
        raise ValueError("유효하지 않은 주파수")
    return result


def _sweep(bands, warnings):
    if not bands:
        warnings.append("주파수 설정 없음 · 1 kHz ~ 2 GHz 기본값 사용")
        return 1e3, 2e9, 201, True
    try:
        limits = [(_hz(b[0]), _hz(b[1])) for b in bands]
        if any(a >= b for a, b in limits):
            raise ValueError
        start, stop = min(a for a, _ in limits), max(b for _, b in limits)
        if start == 0:
            start = min(1e3, stop / 1000)
            warnings.append(f"DC 제외 · AC 시작 주파수 {start:g} Hz 사용")
        if len(bands) > 1:
            warnings.append("여러 주파수 구간을 전체 범위의 로그 간격으로 통합")
            return start, stop, 201, True
        band = bands[0]
        mode = band[3].lower() if len(band) > 3 else "linear"
        if mode == "linear":
            step = _hz(band[2]) if len(band) > 2 else 1e7
            points = round((stop - start) / step) + 1
        elif mode == "log":
            points = math.ceil(math.log10(stop / start) * int(band[2])) + 1
        elif mode == "adaptive":
            points = int(band[2]) or 201
            warnings.append("Adaptive 대신 고정 로그 간격 사용")
        else:
            raise ValueError
        if points < 2:
            raise ValueError
    except (ValueError, IndexError, ArithmeticError) as exc:
        raise ValueError("SPD .FrequencySweep 범위·간격·형식 확인 필요") from exc
    return start, stop, points, mode != "linear"


def read_circuits(path: Path) -> Circuits:
    path = Path(path)
    if not path.stat().st_size:
        raise ValueError("빈 SPD 파일입니다.")
    definitions = {}
    connections = []
    port_blocks = []
    inactive = set()
    bands = []
    impedances = {}
    with path.open("rb") as stream, mmap(stream.fileno(), 0, access=ACCESS_READ) as data:
        for key, block in _sections(data):
            if key == b".partialckt":
                header, *elements = _records(block)
                fields = header.split(maxsplit=2)
                if len(fields) < 2 or fields[1] in definitions:
                    raise ValueError(f".PartialCkt 이름 누락 또는 중복 · {header[:60]}")
                definitions[fields[1]] = (fields[2] if len(fields) > 2 else "", elements)
            elif key == b".connect":
                connections.append(block)
            elif key == b".netlist":
                inactive.update(_UNSELECTED.findall(block))
            elif key == b".port":
                port_blocks.append(block)
            elif key == b".frequencysweep":
                bands.append(_records(block)[0].split()[1:])
            else:
                try:
                    value = float(block.split("=", 1)[1])
                    if not math.isfinite(value) or value <= 0:
                        raise ValueError
                except (ValueError, IndexError) as exc:
                    raise ValueError(f"SPD 기준 임피던스 확인 필요 · {key.decode()}") from exc
                impedances[key] = value
    notices = Counter()
    nets = {}
    ports = _ports(port_blocks, inactive, notices, nets)
    parts, models = _parts(connections, definitions, inactive, notices, nets)
    warnings = [f"{label} · {n:,}개" for label, n in notices.items()]
    start, stop, points, log = _sweep(bands, warnings)
    z0 = impedances.get(b".referenceimpedance2", impedances.get(b".referenceimpedance", 50.0))
    return Circuits(
        ports, parts, models, start, stop, z0, points, tuple(warnings), log, nets, frozenset(inactive)
    )
