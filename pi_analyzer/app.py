"""Windows desktop front end. File access and analysis stay off the GUI thread."""

import re
import sys
import threading
import time
from pathlib import Path

import numpy as np
from PySide6.QtCore import QSize, QStandardPaths, Qt, QThread, Signal, Slot
from PySide6.QtGui import QAction, QKeySequence
from PySide6.QtWidgets import (
    QApplication,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QDoubleSpinBox,
    QFileDialog,
    QFormLayout,
    QFrame,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QMainWindow,
    QMessageBox,
    QPlainTextEdit,
    QProgressBar,
    QScrollArea,
    QSizePolicy,
    QSpinBox,
    QSplitter,
    QStackedWidget,
    QVBoxLayout,
    QWidget,
)

from . import __version__, api
from .plot import Responses, frequency
from .theme import apply_theme, button, label, row

LIMITS = "전원면·GND 2.5D 메시와 분포 RLC 근사 해석입니다. 고주파 공진 위치와 피크 높이를 확인하세요."


def hertz(text):
    match = re.fullmatch(
        r"(\+?(?:\d+(?:\.\d*)?|\.\d+)(?:e[+-]?\d+)?)\s*([kmgt]?)(?:hz)?", text.strip(), re.IGNORECASE
    )
    if match:
        value = float(match[1]) * {"": 1, "k": 1e3, "m": 1e6, "g": 1e9, "t": 1e12}[match[2].lower()]
        if 0 < value <= 1e12:
            return value
    raise ValueError("0보다 크고 1 THz 이하인 주파수를 입력하세요. 예) 100 kHz, 1M, 2.5 GHz, 1e8")


class Job(QThread):
    progress = Signal(int, str)

    def __init__(self, parent, fn, done, cancellable):
        super().__init__(parent)
        self.fn = fn
        self.done = done
        self.cancellable = cancellable
        self.stop = threading.Event()
        self.error = None

    def run(self):
        try:
            self.value = self.fn(self)
        except Exception as exc:  # noqa: BLE001 - report background failures on the GUI thread.
            self.error = exc


class Filename(QLabel):
    def set_path(self, path):
        self.setToolTip(str(path))
        self.setText(self.fontMetrics().elidedText(path.name, Qt.TextElideMode.ElideMiddle, self.width()))

    def resizeEvent(self, event):
        self.set_path(Path(self.toolTip()))
        super().resizeEvent(event)


class Impedance(QDoubleSpinBox):
    def textFromValue(self, value):
        return self.locale().toString(value, "g", 10)


class MainWindow(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle(f"SPD PI Analyzer   v{__version__}")
        self.setAcceptDrops(True)
        self.job = None
        self.path = self.info = self.result = None
        self.closing = False
        self.pages = QStackedWidget()
        self.setCentralWidget(self.pages)
        self._menus()
        self._welcome()
        self._workspace()
        self.progress = QProgressBar()
        self.progress.setFixedWidth(158)
        self.statusBar().addPermanentWidget(self.progress)
        self.progress.hide()
        self.statusBar().showMessage("파일 읽기와 해석, 저장을 이 PC에서 처리합니다.")
        self._enable()
        size = self.screen().availableGeometry().size()
        self.resize(min(1360, round(size.width() * 0.94)), min(860, round(size.height() * 0.91)))

    def _menus(self):
        def action(menu, title, shortcut, fn):
            item = QAction(title, self)
            item.setShortcut(QKeySequence(shortcut))
            item.triggered.connect(fn)
            menu.addAction(item)
            return item

        files = self.menuBar().addMenu("파일(&F)")
        self.open_action = action(files, "SPD 열기…", "Ctrl+O", self._open)
        self.demo_action = action(files, "예제 열기", "Ctrl+D", self._demo)
        self.save_action = action(files, "Touchstone 저장…", "Ctrl+S", self.save)
        files.addSeparator()
        action(files, "종료", "Alt+F4", self.close)
        analysis = self.menuBar().addMenu("해석(&A)")
        self.solve_action = action(analysis, "해석 실행", "Ctrl+Return", self.run_analysis)
        self.cancel_action = action(analysis, "해석 취소", "Esc", self.cancel)
        self.find_action = action(
            analysis, "포트 검색", "Ctrl+F", lambda: self.responses.search.setFocus()
        )
        self.details_action = action(analysis, "해석 정보", "Ctrl+I", self.details)
        help_menu = self.menuBar().addMenu("도움말(&H)")
        action(help_menu, "사용 방법", "F1", self._help)

    def _welcome(self):
        home = QWidget()
        layout = QVBoxLayout(home)
        card = QFrame()
        card.setObjectName("panel")
        card.setMinimumWidth(555)
        box = QVBoxLayout(card)
        box.setContentsMargins(32, 30, 32, 30)
        box.setSpacing(12)
        icon = label("")
        icon.setPixmap(self.windowIcon().pixmap(QSize(52, 52)))
        box.addLayout(
            row(icon, label("SPD PI Analyzer", "brand"), label(f"v{__version__}", "muted"), None)
        )
        box.addSpacing(8)
        box.addWidget(label("전원망의 포트별 주파수 응답을 분석합니다.", "heading"))
        description = label(
            "포트와 부품 모델을 설정한 SPD 파일을 여기에 놓거나 선택하세요.\n"
            "임피던스와 S 파라미터를 확인하고 Touchstone 파일로 저장할 수 있습니다.",
            "muted",
        )
        description.setWordWrap(True)
        box.addWidget(description)
        box.addSpacing(5)
        self.home_open = button("SPD 열기…", self._open, "primary")
        self.home_demo = button("예제 열기", self._demo)
        box.addLayout(row(self.home_open, self.home_demo, None, button("사용 방법   F1", self._help)))
        box.addSpacing(6)
        note = label(LIMITS, "warning")
        note.setWordWrap(True)
        box.addWidget(note)
        layout.addWidget(card, 0, Qt.AlignmentFlag.AlignCenter)
        self.pages.addWidget(home)

    def _workspace(self):
        workspace = QWidget()
        layout = QVBoxLayout(workspace)
        layout.setContentsMargins(10, 8, 10, 8)
        layout.setSpacing(9)
        bar = QFrame()
        bar.setObjectName("panel")
        toolbar = QHBoxLayout(bar)
        toolbar.setContentsMargins(9, 8, 9, 8)
        self.open_button = button("SPD 열기…", self._open)
        self.open_button.setToolTip("SPD 파일 선택 · Ctrl+O")
        self.filename = Filename()
        self.filename.setTextFormat(Qt.TextFormat.PlainText)
        self.filename.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Preferred)
        self.filename.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.summary = label("", "accent")
        self.save_button = button("Touchstone 저장…", self.save)
        toolbar.addWidget(self.open_button)
        toolbar.addWidget(self.filename, 1)
        toolbar.addWidget(self.summary)
        toolbar.addWidget(self.save_button)
        layout.addWidget(bar)
        splitter = QSplitter()
        splitter.setHandleWidth(10)
        splitter.setChildrenCollapsible(False)
        layout.addWidget(splitter, 1)
        self._settings(splitter)
        self.responses = Responses()
        splitter.addWidget(self.responses)
        splitter.setStretchFactor(1, 1)
        splitter.setSizes([282, 950])
        self.pages.addWidget(workspace)

    def _settings(self, splitter):
        scroller = QScrollArea()
        scroller.setWidgetResizable(True)
        scroller.setMinimumWidth(265)
        panel = QFrame()
        panel.setObjectName("panel")
        scroller.setWidget(panel)
        splitter.addWidget(scroller)
        side = QVBoxLayout(panel)
        side.setContentsMargins(14, 12, 14, 13)
        side.setSpacing(8)
        self.reset_button = button("초기화", self.reset)
        self.reset_button.setToolTip("입력 파일에서 읽은 주파수와 기준 임피던스 복원")
        side.addLayout(row(label("해석 조건", "heading"), None, self.reset_button))
        self.start = QLineEdit()
        self.stop = QLineEdit()
        for field in (self.start, self.stop):
            field.setToolTip("단위 생략 시 Hz · 예) 100 kHz, 1M, 2.5 GHz")
            field.setMinimumWidth(106)
            field.textChanged.connect(self._enable)
        self.scale = QComboBox()
        self.scale.addItems(["로그", "선형"])
        self.scale.currentIndexChanged.connect(self._enable)
        self.points = QSpinBox()
        self.points.setRange(2, 10001)
        self.points.valueChanged.connect(self._enable)
        self.z0 = Impedance()
        self.z0.setDecimals(12)
        self.z0.setRange(0.001, 10000)
        self.z0.valueChanged.connect(self._enable)
        self.backend = QComboBox()
        self.backend.addItems(["자동", "CPU", "CUDA"])
        self.backend.setToolTip("CUDA 연산에는 호환 NVIDIA GPU와 드라이버가 필요합니다.")
        self.workers = QSpinBox()
        self.workers.setRange(0, 128)
        self.workers.setSpecialValueText("자동")
        self.workers.setToolTip("CPU 병렬 작업 수 · 0은 자동 설정")

        def form(fields):
            group = QFormLayout()
            group.setFieldGrowthPolicy(QFormLayout.FieldGrowthPolicy.AllNonFixedFieldsGrow)
            group.setVerticalSpacing(9)
            group.setHorizontalSpacing(10)
            for title, field in fields:
                field.setAccessibleName(title)
                field.setFocusPolicy(Qt.FocusPolicy.StrongFocus)
                field.setMinimumHeight(30)
                group.addRow(title, field)
            side.addLayout(group)

        self.controls = (
            self.start,
            self.stop,
            self.scale,
            self.points,
            self.z0,
            self.backend,
            self.workers,
            self.reset_button,
        )
        form(
            [
                ("시작 주파수", self.start),
                ("종료 주파수", self.stop),
                ("주파수 간격", self.scale),
                ("해석점 수", self.points),
                ("기준 Z₀ (Ω)", self.z0),
            ]
        )
        rule = QFrame()
        rule.setObjectName("rule")
        rule.setFixedHeight(1)
        side.addWidget(rule)
        side.addWidget(label("연산 설정", "heading"))
        form([("연산 장치", self.backend), ("CPU 작업 수", self.workers)])
        self.go = button("해석 실행", self.run_analysis, "primary")
        self.go.setMinimumHeight(38)
        self.go.setToolTip("전체 포트 해석 · Ctrl+Enter")
        self.cancel_button = button("해석 취소  ·  Esc", self.cancel, "warning")
        self.cancel_button.setMinimumHeight(38)
        side.addWidget(self.go)
        side.addWidget(self.cancel_button)
        self.compute = label("", "muted")
        self.compute.setWordWrap(True)
        self.compute.hide()
        side.addWidget(self.compute)
        side.addStretch()
        note = label(LIMITS, "muted")
        note.setWordWrap(True)
        side.addWidget(note)
        self.info_button = button("해석 정보", self.details)
        self.info_button.setToolTip("입력 정보, 계산 내역 및 주의 사항 · Ctrl+I")
        side.addWidget(self.info_button)

    def _settings_key(self):
        return (
            self.start.text(),
            self.stop.text(),
            self.points.value(),
            self.scale.currentIndex(),
            self.z0.value(),
        )

    def _enable(self):
        idle = self.job is None
        ready = idle and self.info is not None
        solving = not idle and self.job.cancellable
        cancel = solving and not self.job.stop.is_set()
        stale = self.result is not None and self.last_settings != self._settings_key()
        for item in (
            self.open_action,
            self.demo_action,
            self.home_open,
            self.home_demo,
            self.open_button,
        ):
            item.setEnabled(idle)
        for item in (*self.controls, self.solve_action, self.go):
            item.setEnabled(ready)
        for item in (self.save_action, self.save_button):
            item.setEnabled(ready and self.result is not None and not stale)
        self.save_button.setToolTip(
            "조건을 복원하거나 다시 해석하세요."
            if stale
            else "그래프 체크와 무관하게 전체 S 행렬 저장 · Ctrl+S"
        )
        self.find_action.setEnabled(self.info is not None)
        self.details_action.setEnabled(self.info is not None)
        self.go.setVisible(not solving)
        self.cancel_button.setVisible(solving)
        self.cancel_button.setEnabled(cancel)
        self.cancel_action.setEnabled(cancel)
        if self.info is not None:
            if stale:
                self.summary.setText("조건 변경 · 이전 결과 표시 중")
            elif self.result is None:
                self.summary.setText(f"{len(self.info.names)}개 포트")
            else:
                r = self.result
                self.summary.setText(
                    f"{len(r.names)}개 포트  ·  {len(r.frequencies)}개 주파수  ·  {r.z0:g} Ω"
                )
            self.summary.setObjectName("warning" if stale else "accent")
            self.summary.style().polish(self.summary)

    def _run(self, message, fn, done, cancellable=False):
        if self.job is not None:
            return
        self.job = Job(self, fn, done, cancellable)
        self.job.progress.connect(self._progress)
        self.job.finished.connect(self._finish)
        self._enable()
        self.progress.setRange(0, 0)
        self.progress.show()
        self.statusBar().showMessage(message)
        self.job.start()

    @Slot(int, str)
    def _progress(self, value, message):
        if self.job is not None and not self.job.stop.is_set():
            self.progress.setRange(0, 100)
            self.progress.setValue(value)
            self.statusBar().showMessage(message)

    @Slot()
    def _finish(self):
        job = self.job
        self.job = None
        self.progress.hide()
        job.deleteLater()
        if self.closing:
            self.close()
            return
        if job.stop.is_set() or isinstance(job.error, InterruptedError):
            self.statusBar().showMessage("해석을 취소했습니다.")
        elif job.error is not None:
            self._error(str(job.error) or type(job.error).__name__)
        else:
            job.done(job.value)
        self._enable()

    def _error(self, text):
        self.statusBar().showMessage("작업을 완료하지 못했습니다.")
        box = QMessageBox(QMessageBox.Icon.Warning, "작업 확인", "", parent=self)
        box.setTextFormat(Qt.TextFormat.PlainText)
        box.setText(text)
        box.exec()

    def cancel(self):
        if self.job is not None and self.job.cancellable:
            self.job.stop.set()
            self.statusBar().showMessage("현재 계산을 정리하고 있습니다.")
            self._enable()

    def closeEvent(self, event):
        if self.job is None:
            event.accept()
            return
        self.closing = True
        self.cancel()
        self.statusBar().showMessage("진행 중인 작업을 정리한 후 종료합니다.")
        event.ignore()

    def dragEnterEvent(self, event):
        urls = event.mimeData().urls()
        if (
            self.job is None
            and len(urls) == 1
            and urls[0].isLocalFile()
            and urls[0].toLocalFile().lower().endswith(".spd")
            and event.possibleActions() & Qt.DropAction.CopyAction
        ):
            event.setDropAction(Qt.DropAction.CopyAction)
            event.accept()
        else:
            event.ignore()

    def dropEvent(self, event):
        self.dragEnterEvent(event)
        if event.isAccepted():
            self.load_file(Path(event.mimeData().urls()[0].toLocalFile()))

    def _open(self):
        name, _ = QFileDialog.getOpenFileName(self, "SPD 파일 열기", "", "SPD (*.spd)")
        if name:
            self.load_file(Path(name))

    def _demo(self):
        self.load_file(api.demo_path())

    def load_file(self, path: Path):
        path = Path(path)
        if path.suffix.lower() != ".spd":
            self._error("SPD 파일을 선택하세요.")
            return
        self._run(
            f"{path.name}에서 포트와 조건을 읽는 중…",
            lambda _: api.inspect_spd(path),
            lambda info: self._loaded(path, info),
        )

    def _loaded(self, path, info):
        self.path = path
        self.info = info
        self.result = None
        self.filename.set_path(path)
        self.setWindowTitle(f"{path.name}  —  SPD PI Analyzer   v{__version__}")
        self.responses.set_ports(info.names)
        self.reset()
        self.pages.setCurrentIndex(1)
        self._notes()
        self.statusBar().showMessage("입력 확인 완료 · 조건을 확인하고 Ctrl+Enter로 해석을 실행하세요.")

    def reset(self):
        self.start.setText(frequency(self.info.start_hz, 15))
        self.stop.setText(frequency(self.info.stop_hz, 15))
        self.points.setValue(self.info.points)
        self.scale.setCurrentIndex(0 if getattr(self.info, "logarithmic", True) else 1)
        self.z0.setValue(self.info.z0)

    def run_analysis(self):
        if self.job is not None or self.info is None:
            return
        try:
            start, stop = hertz(self.start.text()), hertz(self.stop.text())
            if stop <= start:
                raise ValueError("종료 주파수를 시작 주파수보다 크게 입력하세요.")
        except ValueError as exc:
            self._error(str(exc))
            return
        log = self.scale.currentIndex() == 0
        sweep = np.geomspace if log else np.linspace
        frequencies = sweep(start, stop, self.points.value())
        backend = ("auto", "cpu", "cuda")[self.backend.currentIndex()]
        path, workers, z0 = self.path, self.workers.value(), self.z0.value()
        settings = self._settings_key()
        started = time.monotonic()

        def solve(job):
            return api.analyze(
                path,
                frequencies,
                z0=z0,
                backend=backend,
                workers=workers,
                progress=job.progress.emit,
                cancelled=job.stop.is_set,
            )

        def done(result):
            self.result = result
            self.last_settings = settings
            self.responses.set_result(result, log)
            self._notes()
            self.statusBar().showMessage(
                f"해석 완료 · {time.monotonic() - started:.1f}초 · {frequency(frequencies[0])} – "
                f"{frequency(frequencies[-1])} · 전체 S 행렬을 저장할 수 있습니다."
            )

        self._run("해석 준비 중…", solve, done, cancellable=True)

    def save(self):
        if self.result is None or not self.save_button.isEnabled():
            return
        result = self.result
        ext = f".s{len(result.names)}p"
        folder = self.path.parent
        if self.path == api.demo_path():
            folder = Path(
                QStandardPaths.writableLocation(QStandardPaths.StandardLocation.DocumentsLocation)
            )
        target = folder / (self.path.stem + ext)
        name, _ = QFileDialog.getSaveFileName(
            self,
            "전체 포트 Touchstone 저장",
            str(target),
            f"Touchstone (*{ext})",
            options=QFileDialog.Option.DontConfirmOverwrite,
        )
        if not name:
            return
        path = Path(name if name.lower().endswith(ext) else name + ext)
        if (
            path.exists()
            and QMessageBox.question(
                self,
                "덮어쓰기 확인",
                f"{path.name} 파일을 교체하시겠습니까?",
                QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
                QMessageBox.StandardButton.No,
            )
            != QMessageBox.StandardButton.Yes
        ):
            return
        self._run(
            "Touchstone 저장 중…",
            lambda _: api.write_touchstone(path, result),
            lambda _: self.statusBar().showMessage(f"Touchstone 저장 완료 · {path}"),
        )

    def _notes(self):
        warnings = list(self.info.warnings)
        self.compute.setVisible(self.result is not None)
        if self.result is not None:
            self.compute.setText("\n".join(self.result.details[-2:]))
            warnings.extend(self.result.warnings)
        self.warnings = list(dict.fromkeys(warnings))
        self.info_button.setText(
            f"해석 정보  ·  주의 {len(self.warnings)}건" if self.warnings else "해석 정보"
        )
        self.info_button.setObjectName("warning" if self.warnings else "")
        self.info_button.style().polish(self.info_button)

    def _text_dialog(self, title, text):
        dialog = QDialog(self)
        dialog.setWindowTitle(title)
        layout = QVBoxLayout(dialog)
        view = QPlainTextEdit()
        view.setReadOnly(True)
        view.setPlainText(text)
        layout.addWidget(view)
        buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Close)
        buttons.rejected.connect(dialog.reject)
        layout.addWidget(buttons)
        dialog.resize(min(self.width() - 40, 680), min(self.height() - 80, 520))
        dialog.exec()

    def details(self):
        lines = [str(self.path), "", LIMITS]
        if self.warnings:
            lines.extend(["", "주의 사항", *(f"• {note}" for note in self.warnings)])
        if self.result is not None:
            r = self.result
            lines.extend(
                [
                    "",
                    "완료된 해석",
                    f"{len(r.names)}개 포트 · 기준 임피던스 {r.z0:g} Ω",
                    f"{frequency(r.frequencies[0])} – {frequency(r.frequencies[-1])} · {len(r.frequencies)}개 주파수",
                    *r.details,
                ]
            )
        self._text_dialog("해석 정보", "\n".join(lines))

    def _help(self):
        self._text_dialog(
            f"SPD PI Analyzer   v{__version__}",
            (
                f"전원망 주파수 응답 해석\n{LIMITS}\n\n"
                "1. 파일 열기   Ctrl+O\n"
                "포트와 모델이 준비된 SPD 파일 하나를 선택하세요. Ctrl+D로 예제를 열 수 있습니다.\n\n"
                "2. 전체 포트 해석   Ctrl+Enter\n"
                "주파수는 Hz, kHz, MHz, GHz 또는 지수 표기법으로 입력하세요. 단위 생략 시 Hz입니다. "
                "해석점 수에는 시작과 종료 주파수가 포함됩니다. Esc로 해석을 취소할 수 있습니다. "
                "해석 후 Ctrl+I로 주의 사항과 계산 내역을 확인하세요.\n\n"
                "3. 그래프 읽기\n"
                "입력 포트 j를 지정하면 선택한 응답 포트 i의 Z(i, j) 또는 S(i, j)를 표시합니다. "
                "자체 응답은 i와 j가 같은 대각 원소입니다. 목록에서 더블클릭하면 해당 곡선만 표시합니다. "
                "Ctrl+F로 포트를 검색하세요. 최소·최대 값 위에 마우스를 올리면 주파수를 확인할 수 있습니다.\n\n"
                "휠로 확대하고 드래그로 이동하세요. 클릭하면 가까운 해석점에 커서가 고정됩니다. "
                "Alt+← 또는 Alt+→로 해석점을 한 칸씩 이동하세요. 다시 클릭하면 고정이 풀립니다. "
                "로그 축의 0, −∞ dB, 0의 위상은 곡선에서 제외됩니다.\n\n"
                "4. 결과 저장   Ctrl+S\n"
                "체크한 곡선 수와 무관하게 모든 포트의 S 파라미터를 .sNp 형식으로 저장합니다."
            ),
        )


def main() -> int:
    app = QApplication(sys.argv)
    app.setApplicationName("SPD PI Analyzer")
    apply_theme(app)
    window = MainWindow()
    window.show()
    if len(sys.argv) == 2 and sys.argv[1].lower().endswith(".spd"):
        window.load_file(Path(sys.argv[1]))
    return app.exec()
