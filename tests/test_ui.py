"""Exercise the desktop workflow without displaying windows or reading local designs."""

import ctypes as ct
import errno
import os
import re
import tempfile
import threading
from concurrent.futures.process import BrokenProcessPool
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from PySide6.QtCore import QMimeData, QPoint, QPointF, QRect, Qt, QUrl
from PySide6.QtGui import QDragEnterEvent, QDropEvent, QFontDatabase, QStatusTipEvent
from PySide6.QtTest import QTest
from PySide6.QtWidgets import (
    QApplication,
    QComboBox,
    QDialogButtonBox,
    QFileDialog,
    QMessageBox,
    QScrollArea,
)

from pi_analyzer import api
from pi_analyzer.adapt import MODES
from pi_analyzer.app import LIMITS, MainWindow, apply_theme, duration, hertz
from pi_analyzer.plot import IDLE, Axis, frequency, peak, values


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


def solved(window, monkeypatch, frequencies=None, **fields):
    """Run the analysis on a made-up network and return what the core was asked for."""
    asked = {}

    def solve(path, requested, **opts):
        asked.update(opts)
        f = requested if frequencies is None else frequencies
        n = len(window.info.names)
        result = {
            "z": np.broadcast_to(np.eye(n, dtype=complex), (len(f), n, n)),
            "z0": opts["z0"],
            "frequencies": f,
            "names": window.info.names,
            "warnings": (),
            "details": ("CPU",),
            **fields,
        }
        return SimpleNamespace(s=result["z"] / 2, **result)

    monkeypatch.setattr(api, "analyze", solve)
    window.go.click()
    finish(window)
    return asked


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


def test_mesh_level_and_frequencies_added_by_the_core(window, monkeypatch):
    w = window
    details = (
        "CUDA로 계산한 선형계 0개",
        "CPU 추출 2개 프로세스 · 스레드 상한 4개 · CPU",
        "나중에 추가될 항목",
        "사용 자원 · RAM 최대 1.1 GB (프로그램 시작 이후 최고치)",
    )
    asked = solved(w, monkeypatch, np.linspace(1e3, 1e6, 7), details=details)
    assert asked["mesh"] == "adaptive" and asked["peaks"] is True
    assert len(w.responses.x) == 7 and "7개 주파수" in w.summary.text()
    assert "7개 주파수" in w.statusBar().currentMessage()
    assert w.compute.text().splitlines()[1] == "사용 자원 · RAM 최대 1.1 GB"
    shown = []
    monkeypatch.setattr(w, "_text_dialog", lambda title, text: shown.append(text))
    w.details()
    assert all(line in shown[0].splitlines() for line in details)
    assert "선형 간격 · 7개 주파수 (요청 5개)" in shown[0]
    assert re.search(r"해석 시간 \d+\.\d초 · 메시 수렴 변화 2% 이내", shown[0])
    w.mesh.setCurrentIndex(w.mesh.findData("fine"))
    assert not w.save_button.isEnabled()
    assert solved(w, monkeypatch, details=details[:2])["mesh"] == "fine" and w.save_button.isEnabled()
    assert w.compute.text().splitlines()[1] == details[1]


def test_notes_of_a_run_replace_those_of_opening_the_file(window, monkeypatch):
    assert window.warnings == ["주의"]
    solved(window, monkeypatch, warnings=("추가",))  # the file was repaired and saved in between
    assert window.warnings == ["추가"]


def test_missed_mesh_target_is_said_next_to_the_run_time(window, monkeypatch):
    monkeypatch.setitem(MODES, "adaptive", (0.02, 0))  # without a single pass nothing settles
    window.path = api.demo_path()
    window.backend.setCurrentIndex(1)
    window.workers.setValue(1)
    window.go.click()
    finish(window)
    assert "한도 도달" in window.compute.text()


def test_same_frequency_typed_differently_and_new_reference(window, monkeypatch):
    w = window
    solved(w, monkeypatch)
    for text in ("1e6", "1000 kHz", " 1 mhz "):
        w.stop.setText(text)
        assert w.save_button.isEnabled()
    w.stop.setText("2 MHz")
    assert not w.save_button.isEnabled()
    w.stop.setText("1 MHz")
    w.z0.setValue(50)
    assert w.save_button.isEnabled() and w.result.z0 == 50 and "50 Ω" in w.summary.text()
    np.testing.assert_allclose(w.result.s[:, 0, 0], (1 - 50) / (1 + 50))
    assert w.responses.result is w.result
    w.stop.setText("2 MHz")
    w.z0.setValue(20)
    assert w.result.z0 == 50  # the sweep differs as well, so the result is of other conditions
    w.stop.setText("1 MHz")
    assert w.save_button.isEnabled() and w.result.z0 == 20
    w.result.names *= 200  # as if it had 800 ports: too much to convert between two key presses
    w.z0.setValue(75)
    assert not w.save_button.isEnabled() and w.result.z0 == 20
    w.info.names = tuple(f"VDD{i}" for i in range(99))  # the most at 301 frequencies, as README says
    solved(w, monkeypatch, np.linspace(1e3, 1e6, 301))
    w.z0.setValue(50)
    assert w.save_button.isEnabled() and w.result.z0 == 50


def test_progress_clock_and_cancel_label(window, monkeypatch):
    assert (duration(9.96), duration(75.4), duration(3, 0)) == ("10.0초", "1분 15초", "3초")
    sent = threading.Event()

    def solve(*args, **opts):
        opts["progress"](30, "VCORE 메시 적응 1회 · 삼각형 965개")
        sent.set()
        assert window.job.stop.wait(3)
        raise InterruptedError

    monkeypatch.setattr(api, "analyze", solve)
    window.run_analysis()
    assert sent.wait(3)
    QApplication.processEvents()
    assert window.responses.empty.text() == "VCORE 메시 적응 1회 · 삼각형 965개"
    assert window.clock.isActive() and window.cancel_button.text() == "해석 취소  ·  Esc"
    window._tick()
    assert re.fullmatch(r"경과 \d+초", window.elapsed.text())
    window.cancel_button.click()
    assert window.cancel_button.text() == "취소하는 중…" and not window.cancel_button.isEnabled()
    finish(window)
    assert window.cancel_button.text() == "해석 취소  ·  Esc" and not window.clock.isActive()
    assert window.elapsed.text() == "" and window.responses.empty.text() == IDLE


def test_failures_are_explained_in_korean(window, tmp_path, monkeypatch):
    shown = []
    monkeypatch.setattr(window, "_error", shown.append)
    paging = OSError(22, "The paging file is too small for this operation to complete")
    paging.winerror = 1455  # as Windows reports it, under an errno that says nothing of memory
    for error in (
        FileNotFoundError(2, "No such file or directory", "보드.spd"),
        PermissionError(13, "Permission denied", "결과.s4p"),
        MemoryError("Unable to allocate 116. TiB for an array"),
        OSError(errno.ENOMEM, "Cannot allocate memory"),
        paging,
        BrokenProcessPool("A process in the process pool was terminated abruptly"),
        BlockingIOError(errno.EAGAIN, "Resource temporarily unavailable"),
    ):

        def fail(*args, error=error, **opts):
            raise error

        monkeypatch.setattr(api, "analyze", fail)
        window.go.click()
        finish(window)
    assert "보드.spd" in shown[0] and "결과.s4p" in shown[1]
    assert "메모리" in shown[2] and shown[3] == shown[4] == shown[2]
    assert shown[5].startswith("계산 프로세스가 예기치 않게 종료되었습니다")
    # What the texts advise is there to be chosen. The number of processes starts at 자동.
    assert window.mesh.itemText(window.mesh.findData("uniform")) in shown[2] and "1 또는 2" in shown[5]
    assert not re.search("[A-Za-z]{4}", "".join(shown[:6]))
    # A worker that cannot be started names no file, so nothing is said about files.
    assert "Resource temporarily unavailable" in shown[6] and "파일" not in shown[6]
    assert window.go.isEnabled()
    solved(window, monkeypatch)
    chosen = tmp_path / "없는 폴더" / "결과.s4p"
    monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *a, **kw: (str(chosen), ""))
    window.save_button.click()
    finish(window)
    # The core fails on its temporary file there. The user is told about the file they chose.
    assert shown[7].startswith("파일 또는 폴더를 찾을 수 없습니다") and shown[7].endswith(str(chosen))
    # A folder in which Windows refuses new files. Python takes each refusal for a name in use.
    tried = []

    def refuse(name, *_):
        tried.append(name)
        raise PermissionError(errno.EACCES, "Permission denied", name)

    monkeypatch.setattr(tempfile, "_os", SimpleNamespace(**{**vars(os), "name": "nt", "open": refuse}))
    chosen = tmp_path / "결과.s4p"
    window.save_button.click()
    finish(window)
    assert shown[8].startswith("파일을 읽거나 쓸 수 없습니다") and shown[8].endswith(str(chosen))
    assert len(tried) == 20


def test_keyboard_wheel_and_qt_texts(window, app, monkeypatch):
    w = window
    plot = w.responses
    solved(w, monkeypatch)
    w.resize(1024, 100)
    assert w.height() == 560  # as low as the window goes
    w.activateWindow()
    app.processEvents()
    bar = w.findChild(QScrollArea).verticalScrollBar()

    def wheel(field):
        QTest.wheelEvent(w.windowHandle(), field.mapTo(w, field.rect().center()), QPoint(0, -120))

    plot.table.setFocus()
    wheel(w.points)
    assert w.points.value() == 5 and bar.value() > 0
    bar.setValue(0)
    # Next to the chart the wheel means zoom, so its boxes do not take it either.
    plot.target.setValue(40)
    for field in (plot.mode, plot.source, plot.target):
        wheel(field)
    assert (plot.mode.currentIndex(), plot.source.currentIndex(), plot.target.value()) == (0, 0, 40)
    assert app.focusWidget() is plot.table
    w.points.setFocus()
    wheel(w.points)
    assert w.points.value() == 4
    w.points.setValue(5)
    w.responses.table.setFocus()
    QTest.keyClick(w.responses.table, Qt.Key.Key_Tab)
    assert app.focusWidget() is w.open_button
    stops = set()
    for _ in range(40):
        QTest.keyClick(app.focusWidget(), Qt.Key.Key_Tab)
        stops.add(app.focusWidget())
    assert w.responses.table in stops and w.go in stops
    assert w.responses.chart not in stops and w.findChild(QScrollArea) not in stops
    w.statusBar().showMessage("남는 안내")
    app.sendEvent(w, QStatusTipEvent(""))
    assert w.statusBar().currentMessage() == "남는 안내"
    runs = []
    w.solve_action.triggered.connect(lambda: runs.append(1))
    for key, pad in (
        (Qt.Key.Key_Return, Qt.KeyboardModifier.NoModifier),
        (Qt.Key.Key_Enter, Qt.KeyboardModifier.KeypadModifier),
    ):
        QTest.keyClick(w, key, Qt.KeyboardModifier.ControlModifier | pad)
        finish(w)
    assert len(runs) == 2
    box = QDialogButtonBox(QDialogButtonBox.StandardButton.Close)
    assert box.buttons()[0].text() == "닫기"
    for query in ("vdd1", "vdd2", "vdd3"):  # from another field first, then from the search itself
        QTest.keyClick(app.focusWidget(), Qt.Key.Key_F, Qt.KeyboardModifier.ControlModifier)
        QTest.keyClicks(app.focusWidget(), query)
        assert plot.search.text() == query


def test_peak_column_target_line_and_kept_zoom(window, monkeypatch):
    assert peak(np.array([9.0, 3, 1, 5, 2, 4])) == 3  # the resonance, not the higher end of the sweep
    assert peak(np.array([9.0, 5, 3, 2, 1])) == 0  # a slope only
    assert peak(np.array([9.0, 8.99, 8.995, 3, 1, 2, 1.5])) == 5  # 0.06 % of ripple is no peak
    plot = window.responses
    z = np.zeros((5, 4, 4), complex)
    z[:, range(4), range(4)] = np.array([9, 3, 1, 5, 2])[:, None]
    solved(window, monkeypatch, z=z)
    cell = plot.table.item(0, 4)
    assert cell.text() == f"5000 · {frequency(750250, 4)}" and "9000" in cell.toolTip()
    assert plot.table.horizontalHeaderItem(4).text() == "최대 피크 (mΩ)"
    view = plot.chart.getViewBox()
    plot.chart.setRange(xRange=(4e5, 9e5), yRange=(3.2, 3.6), padding=0)
    plot.table.item(2, 0).setCheckState(Qt.CheckState.Unchecked)
    assert view.viewRange()[1] == pytest.approx([3.2, 3.6])
    # Typed after a click and applied on Enter: 3, 30 and 300 on the way are no targets to show.
    edit = plot.target.lineEdit()
    QTest.mouseClick(edit, Qt.MouseButton.LeftButton, pos=edit.rect().center())
    QTest.keyClicks(plot.target, "3000")
    assert not plot.goal.isVisible()
    QTest.keyClick(plot.target, Qt.Key.Key_Return)
    assert plot.goal.isVisible() and plot.goal.value() == pytest.approx(np.log10(3000))
    assert view.viewRange()[1] == pytest.approx([3.2, 3.6])
    plot.target.setValue(1e5)
    # A line outside the view is brought into it, and the zoom along the frequency stays.
    assert view.viewRange()[1][1] > 5 and view.viewRange()[0] == pytest.approx([4e5, 9e5])
    plot.chart.setRange(xRange=(4e5, 9e5), yRange=(8, 9), padding=0)
    plot.table.item(2, 0).setCheckState(Qt.CheckState.Checked)
    # No curve crossed the kept view, so it is fitted again, to the curves and the line.
    bottom, top = view.viewRange()[1]
    assert bottom < 3 and top > 5
    plot.ylog.setChecked(False)
    assert plot.goal.value() == pytest.approx(1e5)
    plot.mode.setCurrentIndex(1)
    assert not plot.goal.isVisible() and plot.table.horizontalHeaderItem(4).text() == "최대 (°)"
    # No value is drawn with its middle cut out: each column is as wide as Qt asks for its longest,
    # in the rows that the search hides too. Shorter values leave the room to the port names.
    short = plot.table.columnWidth(4)
    z[:] = np.exp(-1j * np.deg2rad(0.000123456))
    plot.search.setText("없는 포트")
    solved(window, monkeypatch, np.linspace(888.8e6, 999e6, 5), z=z)
    plot.search.clear()
    assert plot.table.item(0, 4).text() == "-0.000123456 · 888.8 MHz"
    assert all(plot.table.sizeHintForColumn(k) <= plot.table.columnWidth(k) for k in range(1, 5))
    assert short < plot.table.columnWidth(4)


def test_view_is_fitted_again_for_other_axes_and_results(window, monkeypatch):
    plot = window.responses
    z = np.zeros((5, 4, 4), complex)
    z[:, range(4), range(4)] = np.array([9, 3, 0.001, 5, 2])[:, None]
    solved(window, monkeypatch, z=z)
    view = plot.chart.getViewBox()
    plot.ylog.setChecked(False)
    plot.clear.click()
    plot.ylog.setChecked(True)
    plot.table.item(0, 0).setCheckState(Qt.CheckState.Checked)
    # The linear view from 1 to 9000 mΩ would hold their logarithms too, as a flat line.
    assert view.viewRange()[1][1] < 5
    solved(window, monkeypatch, np.linspace(1e6, 1e9, 5), z=z)
    assert view.viewRange()[0][1] > 1e9  # the sweep of the new result, not the zoom of the last


def test_ticks_within_a_decade_are_round_numbers(app):
    axis = Axis("bottom")
    axis.setLogMode(True)
    step, ticks = axis.tickValues(np.log10(1.3e7), np.log10(5.8e7), 900)[0]
    assert axis.tickStrings(ticks, 1, step) == ["20 MHz", "30 MHz", "40 MHz", "50 MHz"]
    step, ticks = axis.tickValues(np.log10(2.1e6), np.log10(2.9e6), 900)[0]
    assert axis.tickStrings(ticks, 1, step) == ["2.2 MHz", "2.4 MHz", "2.6 MHz", "2.8 MHz"]
    # Over some decades only these are always labelled. All the numbers between them run into each other.
    step, ticks = axis.tickValues(6, 9, 900)[0]
    assert axis.tickStrings(ticks, 1, step) == ["1 MHz", "10 MHz", "100 MHz", "1 GHz"]


def test_open_lists_show_every_entry_and_mark_the_current_one(window, app, monkeypatch):
    solved(window, monkeypatch)
    window.activateWindow()
    for box in window.findChildren(QComboBox):
        box.setFocus()
        box.showPopup()
        app.processEvents()
        view = box.view()
        picture = view.viewport().grab().toImage()
        last = view.visualRect(box.model().index(box.count() - 1, 0))
        assert last.bottom() < picture.height()
        at = view.visualRect(view.currentIndex()).center().y()
        assert picture.pixelColor(picture.width() - 4, at).name() == "#345d8c"
        box.hidePopup()


def test_cuda_offered_only_with_its_driver(app, monkeypatch):
    def missing(*args, **kwargs):
        raise OSError

    widths = set()
    for found in (False, True):
        monkeypatch.setattr(ct, "WinDLL", (lambda *a, **kw: None) if found else missing, raising=False)
        window = MainWindow()
        assert window.backend.model().item(2).isEnabled() == found
        assert window.backend.itemText(2) == ("CUDA" if found else "CUDA · 드라이버 없음")
        widths.add(window.minimumSizeHint().width())
    assert len(widths) == 1  # the longer text does not take width from the chart


def test_settings_and_caution_fit_a_1366x768_display(window, app, monkeypatch):
    solved(window, monkeypatch, details=("CPU 추출 1개 프로세스 · 스레드 상한 4개 · CPU",))
    caution = window.menuBar().cornerWidget()
    for size in ((1284, 662), (window.minimumSizeHint().width(), 662)):
        window.resize(*size)
        app.processEvents()
        assert window.findChild(QScrollArea).verticalScrollBar().maximum() == 0
        assert window.findChild(QScrollArea).horizontalScrollBar().maximum() == 0
        assert caution.text() == LIMITS and caution.isVisible()
        assert caution.width() >= caution.sizeHint().width()


def test_window_fits_a_full_hd_display_at_200_percent(app, monkeypatch):
    area = QRect(0, 0, 960, 492)  # what the task bar of Windows 11 leaves
    monkeypatch.setattr(MainWindow, "screen", lambda _: SimpleNamespace(availableGeometry=lambda: area))
    window = MainWindow()
    window.show()
    app.processEvents()
    assert window.height() + 31 <= area.height()  # 31 for the title bar
    window.close()


def test_long_stage_leaves_the_window_as_wide_as_it_is(window, app):
    width = window.responses.minimumSizeHint().width()
    window.responses.waiting("전원망 " * 60)
    app.processEvents()
    assert window.responses.minimumSizeHint().width() == width


def test_double_click_and_esc_do_not_lose_a_run(window, app, monkeypatch):
    def solve(*args, **opts):
        assert window.job.stop.wait(3)
        raise InterruptedError

    monkeypatch.setattr(api, "analyze", solve)
    asked, answers = [], [QMessageBox.StandardButton.No, QMessageBox.StandardButton.Yes]
    monkeypatch.setattr(QMessageBox, "question", lambda *args: asked.append(args[2]) or answers.pop(0))
    window.activateWindow()
    QTest.mouseClick(window.go, Qt.MouseButton.LeftButton)
    app.processEvents()
    # The second half of a double click finds the cancel button in the place of the run button.
    QTest.mouseDClick(window.cancel_button, Qt.MouseButton.LeftButton)
    QTest.mouseRelease(window.cancel_button, Qt.MouseButton.LeftButton)
    assert not window.job.stop.is_set()
    window.started -= 75
    # Esc is also how one leaves the port search.
    QTest.keyClick(window.responses.search, Qt.Key.Key_Escape)
    assert not window.job.stop.is_set() and "1분" in asked[0]
    window.cancel_button.click()
    assert window.job.stop.is_set() and len(asked) == 2
    finish(window)
    # Nor does one on the cancel button start the next run.
    QTest.mouseDClick(window.go, Qt.MouseButton.LeftButton)
    QTest.mouseRelease(window.go, Qt.MouseButton.LeftButton)
    assert window.job is None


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


@pytest.mark.parametrize(
    "missing, message",
    [
        (".EndC\n", "^SPD .connect 종료 행 누락$"),
        ("Node8::VCORE X = 32mm Y = 15mm Layer = Signal$L3\n", "^VCORE · 필수 도체 정보 누락 · 'Node8'$"),
        (
            "Via2::VCORE UpperNode = Node2!!1 LowerNode = Node8 PadStack = MicroVia\n",
            "^VCORE · P2 · 포트의 전류 귀환 경로가 없습니다",
        ),
    ],
)
def test_errors_of_a_damaged_file_say_what_is_missing_and_where(tmp_path, missing, message):
    text = api.demo_path().read_text(encoding="utf-8")
    assert missing in text
    board = tmp_path / "board.spd"
    board.write_text(text.replace(missing, ""), encoding="utf-8")
    with pytest.raises(ValueError, match=message):
        api.analyze(board, [1e6, 1e9], backend="cpu", workers=1)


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
    # The core may add frequencies at narrow peaks.
    count = len(result.frequencies)
    assert result.s.shape == (count, n, n) and count >= 9 and n > 2
    assert any(line.startswith("적응형 메시") for line in result.details)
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
    rows = np.fromstring(data, sep=" ").reshape(count, -1)
    np.testing.assert_allclose(rows[:, 0], result.frequencies)
    np.testing.assert_allclose((rows[:, 1::2] + 1j * rows[:, 2::2]).reshape(count, n, n), result.s)
    window.z0.setValue(50)
    assert window.save_button.isEnabled() and window.result.z0 == 50
    assert not np.allclose(window.result.s, result.s)
    # Back at the reference of the run, the conversion has to give the S of the core again.
    window.z0.setValue(result.z0)
    np.testing.assert_allclose(window.result.s, result.s, rtol=1e-9, atol=1e-12)
    window.close()
