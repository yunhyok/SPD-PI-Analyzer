"""Checks on real boards, which need data, a GPU or time that the test suite does not have.

docs/offline-verification.md says what to run and how to read it. BOARDS is a folder of `name.spd`
files, each with its reference result `name.sNp` next to it where there is one.

    real_boards.py solve    BOARDS OUT [options]   one result `OUT/name.npz` per board, kept if it exists
    real_boards.py accuracy BOARDS OUT [OUT ...]   errors of these results against the references
    real_boards.py differ   BOARDS OUT OUT         difference, time, memory and notices of two results
"""

import argparse
import json
import os
import re
import subprocess
import sys
import time
from array import array
from importlib import import_module
from pathlib import Path

# As in the program.
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"

import numpy as np
import psutil

UNITS = {"HZ": 1.0, "KHZ": 1e3, "MHZ": 1e6, "GHZ": 1e9}
BANDS = ((0, 5e8), (5e8, 1e9), (1e9, np.inf), (5e8, np.inf), (0, np.inf))


def touchstone(path):
    """Positive frequencies, the open-circuit Z matrices and the port names of a Touchstone 1.x file."""
    n = int(re.fullmatch(r"\.s(\d+)p", path.suffix.lower())[1])
    unit, form, r, names, values = 1e9, "MA", 50.0, {}, array("d")
    with path.open(encoding="utf-8", errors="replace") as stream:
        for line in stream:
            text, _, note = line.partition("!")
            if found := re.match(r"\s*port\W*(\d+)\W*[=:]+\s*(\S.*)", note, re.IGNORECASE):
                names[int(found[1])] = found[2].strip()
            if text.startswith("["):
                raise ValueError(f"{path.name} · Touchstone 2.x. 1.x로 다시 내보낼 것")
            if text.startswith("#"):
                words = text[1:].upper().split()
                unit = next((UNITS[w] for w in words if w in UNITS), unit)
                form = next((w for w in words if w in ("RI", "MA", "DB")), form)
                r = float(words[words.index("R") + 1]) if "R" in words else r
                if {"Y", "Z", "G", "H"} & set(words):
                    raise ValueError(f"{path.name} · S 파라미터 파일만 지원")
            else:
                values.extend(map(float, text.split()))
    rows = np.frombuffer(values).reshape(-1, 1 + 2 * n * n)
    rows = rows[rows[:, 0] > 0]
    a, b = rows[:, 1::2], rows[:, 2::2]
    if form != "RI":
        a = 10 ** (a / 20) if form == "DB" else a
        a, b = a * np.cos(np.radians(b)), a * np.sin(np.radians(b))
    s = (a + 1j * b).reshape(-1, n, n)
    if n == 2:
        s = s.transpose(0, 2, 1)
    eye = np.eye(n)
    return rows[:, 0] * unit, r * np.linalg.solve(eye - s, eye + s), [names.get(i + 1) for i in range(n)]


def beside(board):
    """The reference file of a board."""
    files = board.parent.glob(f"{board.stem}.s*p")
    return next((p for p in files if re.fullmatch(r"\.s\d+p", p.suffix.lower())), None)


def reference(board):
    file = beside(board)
    return touchstone(file) if file else None


def one(a):
    """The analysis of one board, in a process of its own."""
    sys.path.insert(0, str(a.tree.resolve()))
    import inspect

    from pi_analyzer import __version__, api

    board, out = a.paths
    for item in a.set:
        name, value = item.split("=")
        module, name = name.rsplit(".", 1)
        module = import_module(f"pi_analyzer.{module}")
        setattr(module, name, type(getattr(module, name))(float(value)))
    info, ref = api.inspect_spd(board), reference(board)
    sweep = np.geomspace if info.logarithmic else np.linspace
    hz = ref[0] if ref else sweep(info.start_hz, info.stop_hz, info.points)
    if a.points:
        hz = hz[np.unique(np.linspace(0, len(hz) - 1, a.points).round().astype(int))]
    began, seen = time.perf_counter(), [""]

    def progress(percent, text):
        if text != seen[-1]:
            seen.append(text)
            print(f"{time.perf_counter() - began:9.1f} s  {percent:3.0f} %  {text}", flush=True)

    # Version 0.3 has one mesh and adds no frequencies.
    mesh = {"mesh": a.mesh} if "mesh" in inspect.signature(api.analyze).parameters else {}
    result = api.analyze(board, hz, backend=a.backend, workers=a.workers, progress=progress, **mesh)
    seconds = time.perf_counter() - began
    print(*result.details, *result.warnings, sep="\n")
    text = {"version": __version__, "details": result.details, "warnings": result.warnings}
    largest = max(float(np.linalg.svd(s, compute_uv=False)[0]) for s in result.s)
    np.savez(
        out, hz=result.frequencies, z=result.z, names=result.names, seconds=seconds, passive=largest,
        text=json.dumps(text, ensure_ascii=False),
    )  # fmt: skip


def solve(a):
    folder, out = a.paths
    out.mkdir(parents=True, exist_ok=True)
    failed = 0
    for board in sorted(folder.glob("*.spd"), key=lambda p: p.stat().st_size):
        target = out / f"{board.stem}.npz"
        if a.only and board.stem not in a.only:
            continue
        if target.exists():
            print(f"{board.stem} · 결과가 이미 있어 건너뜀")
            continue
        if not beside(board):
            print(f"{board.stem} · 기준 Touchstone 없음 · SPD에 적힌 주파수로 해석", flush=True)
        command = [sys.executable, __file__, "one", board, target, "--tree", a.tree, "--mesh", a.mesh]
        command += ["--backend", a.backend, "--workers", str(a.workers), "--points", str(a.points)]
        command += [x for item in a.set for x in ("--set", item)]
        began, peak = time.perf_counter(), 0
        with (out / f"{board.stem}.log").open("w", encoding="utf-8") as log:
            env = {**os.environ, "PYTHONUTF8": "1"}
            child = subprocess.Popen(command, stdout=log, stderr=subprocess.STDOUT, env=env)
            first = psutil.Process(child.pid)
            while child.poll() is None:
                try:
                    tree = [*first.children(recursive=True), first]
                    peak = max(peak, sum(p.memory_info().rss for p in tree))
                    if a.limit and time.perf_counter() - began > 60 * a.limit:
                        print(f"{a.limit:g}분 초과 · 중단", file=log, flush=True)
                        for p in tree:
                            p.kill()
                except psutil.Error:
                    pass  # It has just ended.
                time.sleep(0.2)
        (out / f"{board.stem}.memory").write_text(str(peak))
        failed += child.returncode != 0
        state = "완료" if child.returncode == 0 else f"실패 {child.returncode} · {log.name} 확인"
        print(
            f"{board.stem} · {time.perf_counter() - began:,.0f}초 · {peak / 1024**3:.1f} GiB · {state}",
            flush=True,
        )
    return failed


def load(folder, board):
    with np.load(folder / f"{board.stem}.npz") as data:
        return {**data, "text": json.loads(str(data["text"])), "label": folder.name}


def shared(hz, other):
    """Rows of two rising frequency lists that stand for the same frequency."""
    k = np.searchsorted(other, hz * (1 - 1e-9)).clip(max=len(other) - 1)
    same = np.isclose(other[k], hz, rtol=1e-9)
    return np.flatnonzero(same), k[same]


def own(z):
    return np.einsum("fii->fi", z)


def finished(folder, runs):
    """Boards with a result in every run. The tables and their totals leave the others out."""
    boards = []
    for board in sorted(folder.glob("*.spd")):
        lost = [r.name for r in runs if not (r / f"{board.stem}.npz").exists()]
        if lost:
            print(f"{board.stem} · 결과 없음({', '.join(lost)}) · 표와 전체에서 제외\n")
        else:
            boards.append(board)
    return boards


def quantiles(x):
    return " / ".join(f"{v:,.2f}%" for v in (*np.percentile(x, (50, 90)), x.max()))


def resonances(hz, z):
    """Peaks of at least 3 dB above 500 MHz, without the ends."""
    from scipy.signal import find_peaks

    at = find_peaks(20 * np.log10(abs(z)), prominence=3)[0]
    return at[hz[at] >= 5e8]


def matched(hz, ref, z):
    """Pairs of reference and computed peaks within 10 %, as many and then as close as possible."""
    from scipy.optimize import linear_sum_assignment

    a, b = resonances(hz, ref), resonances(hz, z)
    if not len(a) or not len(b):
        return 0, len(a), len(b)
    far = abs(hz[b] / hz[a, None] - 1)
    i, j = linear_sum_assignment(np.where(far <= 0.1, far, 1e3))
    return int((far[i, j] <= 0.1).sum()), len(a), len(b)


def row(*cells):
    print("| " + " | ".join(map(str, cells)) + " |")


def accuracy(a):
    folder, *runs = a.paths
    errors, peaks, transfer = {}, {}, {}
    for board in finished(folder, runs):
        ref = reference(board)
        if not ref:
            print(f"{board.stem} · 기준 Touchstone 없음, 제외")
            continue
        for data in (load(r, board) for r in runs):
            names = [str(x) for x in data["names"]]
            if len(names) != len(ref[2]):
                raise ValueError(f"{board.stem} · 포트 수 {len(names)} / 기준 {len(ref[2])}")
            if data["label"] == runs[0].name and names != ref[2]:
                k = next(i for i, pair in enumerate(zip(names, ref[2])) if pair[0] != pair[1])
                print(f"{board.stem} · 포트 이름 대조 필요 · {k + 1}번 {names[k]} / 기준 {ref[2][k]}")
            i, j = shared(data["hz"], ref[0])
            if len(i) < len(ref[0]):
                print(
                    f"{board.stem} · {data['label']} · 기준 주파수 {len(ref[0])}개 중 {len(i)}개만 비교"
                )
            hz, z, r = data["hz"][i], data["z"][i], ref[1][j]
            mine, theirs = own(z), own(r)
            key = data["label"], board.stem
            errors[key] = (
                np.broadcast_to(hz[:, None], mine.shape).ravel(),
                100 * abs(abs(mine) / abs(theirs) - 1).ravel(),
                abs(np.degrees(np.angle(mine / theirs))).ravel(),
                1e3 * abs(abs(mine) - abs(theirs)).ravel(),
            )
            pairs = [matched(hz, theirs[:, p], mine[:, p]) for p in range(len(names))]
            peaks[key] = np.sum(pairs, axis=0)
            off = ~np.eye(len(names), dtype=bool)
            at = [int(abs(hz - f).argmin()) for f in (5e8, 1e9, 2e9)]
            transfer[key] = [
                100 * np.linalg.norm((z[k] - r[k])[off]) / max(np.linalg.norm(r[k][off]), 1e-300)
                for k in at
            ]
    labels = [r.name for r in runs]
    stems = list(dict.fromkeys(stem for _, stem in errors))
    for label in labels:
        errors[label, "전체"] = [np.concatenate(x) for x in zip(*(errors[label, s] for s in stems))]
        peaks[label, "전체"] = np.sum([peaks[label, s] for s in stems], axis=0)
    print("\n### 자체 임피던스 크기 오차 · 500 MHz 이상 · 중앙값 / P90 / 최대\n")
    row("도면", *labels, *(f"{x} 개선 비율" for x in labels[1:]))
    row(":---", *["---:"] * (2 * len(labels) - 1))
    for stem in (*stems, "전체"):
        high = [errors[x, stem][1][errors[x, stem][0] >= 5e8] for x in labels]
        better = (f"{100 * np.mean(x < high[0]):.1f}%" for x in high[1:])
        row(stem, *map(quantiles, high), *better)
    print("\n### 대역별 · 크기 오차 중앙값 / P90 · 위상차 중앙값 · 크기 절대차 중앙값\n")
    row("대역", *labels)
    row(":---", *["---:"] * len(labels))
    for low, high in BANDS:
        cells = []
        for label in labels:
            hz, size, phase, gap = errors[label, "전체"]
            part = (hz >= low) & (hz < high)
            p50, p90 = np.percentile(size[part], (50, 90))
            cells.append(
                f"{p50:.2f}% / {p90:.2f}% · {np.median(phase[part]):.2f}° · {np.median(gap[part]):.2f} mΩ"
            )
        band = f"{low / 1e6:g} MHz 이상" + (f", {high / 1e6:g} MHz 미만" if high < np.inf else "")
        row(f"{band} · {part.sum():,}개", *cells)
    print("\n### 공진 피크 · 일치 / 기준 / 계산\n")
    row("도면", *labels)
    row(":---", *["---:"] * len(labels))
    for stem in (*stems, "전체"):
        row(stem, *(" / ".join(map(str, peaks[x, stem])) for x in labels))
    print("\n### 전달 임피던스 · 비대각 차이의 프로베니우스 노름 · 500 MHz / 1 GHz / 2 GHz\n")
    row("도면", *labels)
    row(":---", *["---:"] * len(labels))
    for stem in stems:
        row(stem, *(" / ".join(f"{v:.1f}%" for v in transfer[x, stem]) for x in labels))


def differ(a):
    folder, *runs = a.paths
    boards = finished(folder, runs)
    row("도면", "최대 차이", "위치", "자체 중앙값 / P90 / 최대", "초", "GiB", "S 최대 특이값", "새 경고")
    row(":---", "---:", ":---", "---:", "---:", "---:", "---:", ":---")
    for board in boards:
        x, y = (load(r, board) for r in runs)
        i, j = shared(x["hz"], y["hz"])
        p, q = x["z"][i], y["z"][j]
        size = np.sqrt(abs(own(q)))
        gap = abs(p - q) / (size[:, :, None] * size[:, None, :])
        f, m, n = np.unravel_index(gap.argmax(), gap.shape)
        new = [w for w in y["text"]["warnings"] if w not in x["text"]["warnings"]]
        memory = [int((r / f"{board.stem}.memory").read_text()) / 1024**3 for r in runs]
        row(
            board.stem,
            f"{gap.max():.1e}",
            f"{x['hz'][i][f] / 1e6:,.4g} MHz · {m + 1}-{n + 1}",
            quantiles(100 * abs(abs(own(p)) / abs(own(q)) - 1)),
            f"{x['seconds']:,.0f} → {y['seconds']:,.0f}",
            f"{memory[0]:.1f} → {memory[1]:.1f}",
            f"{max(x['passive'], y['passive']):.9f}",
            " · ".join(new) or "없음",
        )


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("task", choices=("solve", "accuracy", "differ", "one"))
    parser.add_argument("paths", type=Path, nargs="+")
    parser.add_argument("--tree", type=Path, default=Path(__file__).parents[1], help="source tree to run")
    parser.add_argument("--mesh", default="adaptive", help="uniform, adaptive or fine")
    parser.add_argument("--backend", default="auto", help="auto, cpu or cuda")
    parser.add_argument("--workers", type=int, default=0)
    parser.add_argument("--points", type=int, default=0, help="only so many of the frequencies")
    parser.add_argument("--only", nargs="+", help="names of the boards to run")
    parser.add_argument("--limit", type=float, default=0, help="minutes after which a board is given up")
    parser.add_argument(
        "--set", action="append", default=[], metavar="MODULE.NAME=VALUE", help="a constant"
    )
    a = parser.parse_args()
    return {"solve": solve, "accuracy": accuracy, "differ": differ, "one": one}[a.task](a)


if __name__ == "__main__":
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    sys.exit(main())
