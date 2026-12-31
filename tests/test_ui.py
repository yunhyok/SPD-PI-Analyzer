"""Exercise the desktop workflow without displaying windows or reading local designs."""

import os
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from PySide6.QtCore import QMimeData, QPointF, Qt, QUrl
from PySide6.QtGui import QDragEnterEvent, QDropEvent, QFontDatabase
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication, QFileDialog

from pi_analyzer import api
from pi_analyzer.app import MainWindow, apply_theme, hertz
from pi_analyzer.plot import values


@pytest.fixture(scope="module")
def app():
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    application = QApplication.instance() or QApplication([])
    if not QFontDatabase.families() and "WINDIR" in os.environ:
        for font in ("malgun.ttf", "malgunbd.ttf"):
            QFontDatabase.addApplicationFont(str(Path(os.environ["WINDIR"]) / "Fonts" / font))
    apply_theme(application)
    return application


@pytest.fixture
def window(app, monkeypatch, tmp_path):
    names = ("VDD1", "VDD2", "VDD3", "VDD4")
    info = SimpleNamespace(
        names=names, start_hz=1e3, stop_hz=1e6, points=5, z0=1.0, logarithmic=False, warnings=("주의",)
    )
    monkeypatch.setattr(api, "inspect_spd", lambda _: info)
    w = MainWindow()
    w.resize(1024, 680)
    w.show()
    w.load_file(tmp_path / "테스트.spd")
    finish(w)
    yield w
    w.close()
    app.processEvents()


def finish(window):
    assert window.job.wait(30000)
    QApplication.processEvents()
    assert window.job is None


def test_frequency_parser():
    for value, expected in (
        (" 1.1 MHz ", 1.1e6),
        ("2kHz", 2e3),
        ("1e3", 1000),
        ("1G", 1e9),
        ("1 THz", 1e12),
        ("1.3", 1.3),
    ):
        assert hertz(value) == pytest.approx(expected)
    for value in ("", "−1", "0", "-50 Hz", "1.5 THz", "10 MB", "1e999", "inf", "1 30 Hz"):
        with pytest.raises(ValueError):
            hertz(value)


def test_sweep_plot_export_and_stale_result(window, tmp_path, monkeypatch):
    w = window
    plot = w.responses
    assert w.scale.currentIndex() == 1
    assert not w.save_button.isEnabled()
    assert plot.shown == [0, 1, 2]
    calls = []

    def solve(path, frequencies, **opts):
        calls.append((path, frequencies, opts))
        opts["progress"](50, "시험")
        z = np.zeros((len(frequencies), 4, 4), complex)
        z[:, np.arange(4), np.arange(4)] = 1
        z[:, 3, 1] = 3j * 1e-3
        return SimpleNamespace(
            z=z,
            s=z * 0.5,
            z0=opts["z0"],
            frequencies=frequencies,
            names=w.info.names,
            warnings=("주의", "추가"),
            details=("CPU",),
        )

    monkeypatch.setattr(api, "analyze", solve)
    w.scale.setCurrentIndex(0)
    w.backend.setCurrentIndex(1)
    w.workers.setValue(3)
    w.go.click()
    assert not w.open_button.isEnabled()
    finish(w)
    assert w.save_button.isEnabled()
    path, frequencies, opts = calls[0]
    assert path == tmp_path / "테스트.spd"
    assert opts["z0"] == 1 and opts["backend"] == "cpu" and opts["workers"] == 3
    np.testing.assert_allclose(frequencies, np.geomspace(1e3, 1e6, 5))
    assert w.warnings == ["주의", "추가"]
    assert len(plot.curves) == 3
    plot.clear.click()
    plot.search.setText("vdd4")
    plot.select.click()
    assert plot.shown == [3]
    plot.source.setCurrentIndex(2)
    assert plot.table.item(3, 1).text() == "Z4,2"
    assert plot.table.item(3, 2).text() == "3"
    plot.mode.setCurrentIndex(1)
    assert plot.table.item(3, 2).text() == "90"
    assert not plot.ylog.isChecked() and not plot.ylog.isEnabled()
    plot.mode.setCurrentIndex(2)
    np.testing.assert_allclose(plot.data[3], 20 * np.log10(1.5e-3))
    assert plot.table.item(0, 2).text() == "−∞"
    assert np.isnan(values(w.result, 3, 1)[0]).all()
    plot._cursor(0)
    assert plot.index == 0
    QTest.keyClick(w, Qt.Key.Key_Right, Qt.KeyboardModifier.AltModifier)
    assert plot.pinned and plot.index == 1
    w.stop.setText("100 MHz")
    assert not w.save_button.isEnabled()
    w.stop.setText("1 MHz")
    assert w.save_button.isEnabled()
    monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *a, **kw: (str(tmp_path / "output"), ""))
    monkeypatch.setattr(api, "demo_path", lambda: tmp_path / "demo.spd")
    monkeypatch.setattr(api, "write_touchstone", lambda path, r: calls.append((path, r)))
    w.save_button.click()
    finish(w)
    assert calls[-1][0] == tmp_path / "output.s4p"
    assert calls[-1][1] is w.result


def test_cancel_and_close_wait_for_worker(window, monkeypatch):
    def solve(*args, **opts):
        assert window.job.stop.wait(3)
        assert opts["cancelled"]()
        raise InterruptedError

    monkeypatch.setattr(api, "analyze", solve)
    window.run_analysis()
    window.cancel_button.click()
    finish(window)
    assert window.go.isEnabled() and window.result is None
    window.run_analysis()
    assert not window.close()
    finish(window)
    assert not window.isVisible()


def test_large_port_set_and_zero_transfer(window, app):
    view = window.responses
    names = tuple(f"Long_Power_Rail_Name_{i}" for i in range(256))
    view.set_ports(names)
    z = np.broadcast_to(np.eye(256, dtype=complex), (2, 256, 256))
    view.set_result(SimpleNamespace(z=z, s=z, names=names, frequencies=np.array([1e3, 1e6])), True)
    view.source.setCurrentIndex(256)
    assert view.stack.currentIndex() == 0
    view.table.cellDoubleClicked.emit(255, 0)
    assert view.stack.currentIndex() == 1
    assert view.table.item(255, 1).text() == "Z256,256"
    assert view.shown == [255]
    app.processEvents()
    assert view.chart.height() >= 130
    assert window.minimumSizeHint().width() <= 1024


def test_demo_drop_analyze_and_save(app, tmp_path, monkeypatch):
    window = MainWindow()
    errors = []
    monkeypatch.setattr(window, "_error", errors.append)
    window.show()
    mime = QMimeData()
    mime.setUrls([QUrl.fromLocalFile(str(api.demo_path()))])
    move = QDragEnterEvent(
        QPointF(30, 30),
        Qt.DropAction.MoveAction,
        mime,
        Qt.MouseButton.LeftButton,
        Qt.KeyboardModifier.NoModifier,
    )
    app.sendEvent(window, move)
    assert not move.isAccepted()
    for event_class in (QDragEnterEvent, QDropEvent):
        event = event_class(
            QPointF(30, 30),
            Qt.DropAction.CopyAction,
            mime,
            Qt.MouseButton.LeftButton,
            Qt.KeyboardModifier.NoModifier,
        )
        app.sendEvent(window, event)
        assert event.isAccepted()
    finish(window)
    assert not errors
    window.backend.setCurrentIndex(1)
    window.points.setValue(9)
    window.go.click()
    finish(window)
    assert not errors
    result = window.result
    n = len(result.names)
    assert result.s.shape == (9, n, n) and n > 2
    assert window.responses.table.rowCount() == n
    assert window.responses.chart.isVisible()
    output = tmp_path / f"응답.s{n}p"
    monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *a, **kw: (str(output), ""))
    window.responses.clear.click()
    window.save_button.click()
    finish(window)
    assert not errors
    lines = output.read_text(encoding="ascii").splitlines()
    data = " ".join(line for line in lines if not line.startswith(("!", "#")))
    rows = np.fromstring(data, sep=" ").reshape(9, -1)
    np.testing.assert_allclose(rows[:, 0], result.frequencies)
    np.testing.assert_allclose((rows[:, 1::2] + 1j * rows[:, 2::2]).reshape(9, n, n), result.s)
    window.close()
