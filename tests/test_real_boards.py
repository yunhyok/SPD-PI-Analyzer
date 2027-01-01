"""The script of docs/offline-verification.md, on small data of its own."""

import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
import real_boards

from pi_analyzer.api import Result, analyze, demo_path, write_touchstone


@pytest.mark.parametrize("form,unit", [("RI", "Hz"), ("MA", "MHz"), ("DB", "GHz")])
@pytest.mark.parametrize("n", [1, 2, 3, 5])
def test_reference_files_give_the_impedance_in_every_format(tmp_path, form, unit, n):
    rng = np.random.default_rng(n)
    hz = np.array([1e6, 2e7, 3e9])
    s = (rng.uniform(-1, 1, (3, n, n)) + 1j * rng.uniform(-1, 1, (3, n, n))) / (2 * n)
    z = 50 * np.linalg.solve(np.eye(n) - s, np.eye(n) + s)
    names = tuple(f"P{i + 1}_VDD" for i in range(n))
    path = tmp_path / f"board.s{n}p"
    write_touchstone(path, Result(names, hz, z, s, 50.0, (), ()))
    if form != "RI":
        # The same numbers, one matrix a line, after a point at 0 Hz.
        size = abs(s) if form == "MA" else 20 * np.log10(abs(s))
        pairs = np.stack((size, np.degrees(np.angle(s))), axis=-1)
        pairs = pairs.transpose(0, 2, 1, 3) if n == 2 else pairs
        rows = np.column_stack((hz / real_boards.UNITS[unit.upper()], pairs.reshape(3, -1)))
        head = [f"! Port{i + 1} = {name}" for i, name in enumerate(names)]
        lines = [" ".join(map(repr, map(float, row))) for row in (rows[0] * 0, *rows)]
        path.write_text("\n".join([*head, f"# {unit} S {form} R 50", *lines]))
    found = real_boards.touchstone(path)
    np.testing.assert_allclose(found[0], hz, rtol=1e-12)
    np.testing.assert_allclose(found[1], z, rtol=1e-9)
    assert tuple(found[2]) == names


def test_a_board_is_solved_and_compared_with_its_reference(tmp_path, monkeypatch, capsys):
    boards = tmp_path / "boards"
    boards.mkdir()
    board = boards / "demo.spd"
    shutil.copy(demo_path(), board)
    hz = np.geomspace(1e6, 1e9, 60)
    write_touchstone(boards / "demo.s3p", analyze(board, hz, backend="cpu", workers=1, mesh="uniform"))
    script = Path(real_boards.__file__)
    for mesh in ("uniform", "adaptive"):
        command = [script, "solve", boards, tmp_path / mesh, "--mesh", mesh, "--backend", "cpu"]
        subprocess.run([sys.executable, *command], check=True, timeout=120)
    runs = [tmp_path / "uniform", tmp_path / "adaptive"]
    monkeypatch.setattr(sys, "argv", ["real_boards.py", "accuracy", *map(str, (boards, *runs))])
    real_boards.main()
    total = next(line for line in capsys.readouterr().out.splitlines() if line.startswith("| 전체"))
    same, other = total.split(" | ")[1:3]
    assert same == "0.00% / 0.00% / 0.00%" and float(other.split("%")[0]) > 1
    monkeypatch.setattr(sys, "argv", ["real_boards.py", "differ", *map(str, (boards, runs[0], runs[0]))])
    real_boards.main()
    assert "| demo | 0.0e+00 |" in capsys.readouterr().out
    (runs[1] / "demo.npz").unlink()
    monkeypatch.setattr(sys, "argv", ["real_boards.py", "differ", *map(str, (boards, *runs))])
    real_boards.main()
    assert "demo · 결과 없음(adaptive)" in capsys.readouterr().out
