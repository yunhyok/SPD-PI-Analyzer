"""Two-terminal impedance of passive RLC networks embedded in a text SPD."""

import math
import re
from dataclasses import dataclass

import numpy as np

_VALUE = re.compile(r"\+?((?:\d+\.?\d*|\.\d+)(?:e[+-]?\d+)?)(meg|[tgkmuμnpfa]?)(ohms?|ω|f|h)?")
_SCALE = {
    "": 1,
    "t": 1e12,
    "g": 1e9,
    "meg": 1e6,
    "k": 1e3,
    "m": 1e-3,
    "u": 1e-6,
    "μ": 1e-6,
    "n": 1e-9,
    "p": 1e-12,
    "f": 1e-15,
    "a": 1e-18,
}


def _number(kind, value):
    match = _VALUE.fullmatch(value)
    units = {"r": ("ohm", "ohms", "ω"), "l": ("h",), "c": ("f",)}
    if not match or (match[3] and match[3] not in units[kind]):
        raise ValueError(f"SPICE 수치 또는 단위 확인 필요 · {value[:60]}")
    result = float(match[1]) * _SCALE[match[2]]
    if not math.isfinite(result) or result <= 0:
        raise ValueError(f"양수가 아닌 소자 값 · {value[:60]}")
    return result


@dataclass(frozen=True, slots=True)
class Model:
    pins: tuple[str, str]
    elements: tuple[tuple[str, int, int, float], ...]
    size: int

    def impedance(self, frequencies: np.ndarray) -> np.ndarray:
        """Inject 1 A into pin 1 and use pin 2 as the voltage reference."""
        hz = np.asarray(frequencies, dtype=float)
        if hz.ndim != 1 or not hz.size or not np.all(np.isfinite(hz) & (hz > 0)):
            raise ValueError("회로 모델의 주파수는 양수여야 합니다.")
        result = np.empty(hz.size, dtype=np.complex128)
        try:
            with np.errstate(over="raise", divide="raise", invalid="raise"):
                for offset in range(0, hz.size, 128):
                    jw = 2j * np.pi * hz[offset : offset + 128]
                    matrix = np.zeros((len(jw), self.size, self.size), dtype=complex)
                    branch = self.size
                    for kind, a, b, value in self.elements:
                        # Use branch currents for low-Z paths to avoid subtracting large admittances.
                        if kind == "l" or (kind == "r" and value < 1):
                            branch -= 1
                            for node, sign in ((a, 1), (b, -1)):
                                if node >= 0:
                                    matrix[:, node, branch] = matrix[:, branch, node] = sign
                            matrix[:, branch, branch] = -jw * value if kind == "l" else -value
                            continue
                        y = jw * value if kind == "c" else 1 / value
                        if a >= 0:
                            matrix[:, a, a] += y
                        if b >= 0:
                            matrix[:, b, b] += y
                        if a >= 0 and b >= 0:
                            matrix[:, a, b] -= y
                            matrix[:, b, a] -= y
                    rhs = np.zeros(self.size, dtype=complex)
                    rhs[0] = 1
                    result[offset : offset + len(jw)] = np.linalg.solve(matrix, rhs)[:, 0]
        except (np.linalg.LinAlgError, FloatingPointError) as exc:
            raise ValueError("회로 모델의 연결 또는 공진점 확인 필요") from exc
        if not np.isfinite(result).all() or np.any(result.real < -1e-9 * np.maximum(1, abs(result))):
            raise ValueError("회로 모델의 임피던스를 신뢰할 수 없습니다.")
        return result


def parse_model(header: str, lines: list[str]) -> Model:
    """Reject any unsupported statement before stamping any part of the network."""
    spec = re.sub(r"\s*=\s*", "=", header.casefold().replace(",", " "))
    fields = [s for s in spec.split() if s not in ("type=spd", "type=hspice")]
    if len(fields) != 2 or not fields[0].startswith("extnode=") or "=" in fields[1]:
        raise ValueError("두 단자의 ExtNode와 고정값 RLC 모델 필요")
    pins = (fields[0].split("=", 1)[1], fields[1])
    if not pins[0] or pins[0] == pins[1]:
        raise ValueError("ExtNode 핀 누락 또는 중복")
    nodes = {pins[0]: 0, pins[1]: -1}
    names = set()
    elements = []
    branches = 0
    for line in lines:
        statement = re.split(r";|\s\$", line, maxsplit=1)[0].strip().casefold()
        if not statement or statement.startswith(("*", "$")):
            continue
        parts = re.sub(r"\s*=\s*", "=", statement).split()
        kind = statement[0]
        if kind not in "rlc" or len(parts) != 4:
            raise ValueError(f"지원하지 않는 SPICE 구문 · {line[:60]}")
        name, a, b, raw = parts
        if name in names or a == b:
            raise ValueError(f"SPICE 소자 중복 또는 단락 · {name}")
        names.add(name)
        value = _number(kind, raw.removeprefix(kind + "="))
        for node in (a, b):
            nodes.setdefault(node, len(nodes) - 1)
        elements.append((kind, nodes[a], nodes[b], value))
        branches += int(kind == "l" or (kind == "r" and value < 1))
        if len(nodes) + branches > 257 or len(elements) > 1024:
            raise ValueError("개별 SPICE 회로 모델의 크기 한도 초과")
    connected = {0}
    while True:
        old_size = len(connected)
        for _, a, b, _ in elements:
            if a in connected or b in connected:
                connected.update((a, b))
        if len(connected) == old_size:
            break
    if len(connected) != len(nodes):
        raise ValueError("연결되지 않은 SPICE 핀 또는 내부 노드")
    return Model(pins, tuple(elements), len(nodes) - 1 + branches)
