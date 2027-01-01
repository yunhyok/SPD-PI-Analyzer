"""Frequency response plotted from the same full matrices used for Touchstone export."""

import numpy as np
import pyqtgraph as pg
from PySide6.QtCore import QSignalBlocker, Qt
from PySide6.QtGui import QColor, QIcon, QKeySequence, QPixmap, QShortcut
from PySide6.QtWidgets import (
    QAbstractItemView,
    QCheckBox,
    QComboBox,
    QHeaderView,
    QLineEdit,
    QSizePolicy,
    QSplitter,
    QStackedWidget,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from .theme import Impedance, button, label, row

CHECKED = Qt.CheckState.Checked
COLORS = ("#7db9ff", "#ffbd77", "#57dfc9", "#d5abff", "#ff8293", "#b6e37d", "#f8dd74", "#96e0ff")
MODES = ("|Z|  (mΩ)", "∠Z  (°)", "|S|  (dB)", "∠S  (°)")
UNITS = ("mΩ", "°", "dB", "°")
IDLE = "왼쪽에서 조건을 확인한 뒤 해석을 실행하세요."


def frequency(value, precision=7):
    for factor, suffix in ((1e12, "T"), (1e9, "G"), (1e6, "M"), (1e3, "k")):
        if abs(value) >= factor:
            return f"{value / factor:.{precision}g} {suffix}Hz"
    return f"{value:.{precision}g} Hz"


def values(result, mode, source):
    """Return all responses by port and sample, using source=-1 for the diagonal."""
    matrix = result.z if mode < 2 else result.s
    data = matrix.diagonal(axis1=1, axis2=2) if source < 0 else matrix[:, :, source]
    if mode % 2:
        return np.where(data.T == 0, np.nan, np.angle(data.T, deg=True))
    if mode == 0:
        return np.abs(data.T) * 1000
    with np.errstate(divide="ignore"):
        return 20 * np.log10(np.abs(data.T))


def number(value, precision=6):
    if np.isnan(value):
        return "—"
    if np.isneginf(value):
        return "−∞"
    return f"{value:.{precision}g}"


def peak(series):
    """Index of the highest resonance peak of |Z|, or of the largest value when there is none.

    The largest value alone is usually an end of the sweep, on a capacitive or inductive slope.
    """
    k = 1 + np.flatnonzero((series[1:-1] > series[:-2]) & (series[1:-1] >= series[2:]))
    # Ripple is no resonance: a peak has to clear the lowest point on either side by 1 %.
    floor = np.maximum(
        np.minimum.accumulate(series)[k - 1], np.minimum.accumulate(series[::-1])[::-1][k + 1]
    )
    k = k[series[k] > 1.01 * floor]
    return k[np.argmax(series[k])] if len(k) else np.nanargmax(series)


class Axis(pg.AxisItem):
    def __init__(self, orientation):
        super().__init__(orientation)
        self.enableAutoSIPrefix(False)
        self.setPen("#6f7e90")
        self.setTextPen("#c4cfdd")
        self.setStyle(tickTextOffset=7, tickLength=-4)

    def logTickValues(self, minVal, maxVal, size, stdTicks):
        # Within a decade the round numbers are those of the linear axis.
        if maxVal - minVal < 0.85:
            self.logMode = False
            ticks = self.tickValues(10.0**minVal, 10.0**maxVal, size)
            self.logMode = True
            return [(step, np.log10(at).tolist()) for step, at in ticks]
        ticks = super().logTickValues(minVal, maxVal, size, stdTicks)
        if len(ticks) == 1:
            # The first level is always labelled, a later one only where its labels have room.
            decades = np.arange(np.floor(minVal), np.ceil(maxVal) + 1)
            levels = [
                np.add.outer(decades, np.log10(d)).ravel() for d in ([1], [2, 5], [3, 4, 6, 7, 8, 9])
            ]
            ticks = [(None, at[(at >= minVal) & (at <= maxVal)].tolist()) for at in levels]
        return ticks

    def tickStrings(self, values, scale, spacing):
        fmt = frequency if self.orientation == "bottom" else number
        ticks = [10.0**v if self.logMode else v for v in values]
        labels = [fmt(v) for v in ticks]
        if len(labels) != len(set(labels)):
            return [fmt(v, 12) for v in ticks]
        return labels


class Responses(QSplitter):
    def __init__(self):
        super().__init__(Qt.Orientation.Vertical)
        self.setChildrenCollapsible(False)
        self.setHandleWidth(8)
        self.result = None
        self.curves = {}
        self.pinned = False
        top = QWidget()
        layout = QVBoxLayout(top)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(7)
        self.mode = QComboBox()
        self.mode.addItems(MODES)
        self.mode.setAccessibleName("표시할 응답과 단위")
        self.source = QComboBox()
        self.source.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
        self.source.setMinimumContentsLength(8)
        self.source.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
        self.source.setAccessibleName("입력 포트 j")
        self.source.setToolTip("각 포트 자체 응답은 대각 원소, 입력 j 선택 시 모든 응답 i의 (i, j) 원소")
        self.xlog = QCheckBox("X 로그")
        self.ylog = QCheckBox("Y 로그")
        self.ylog.setToolTip("임피던스 크기 |Z|에만 적용")
        self.xlog.setChecked(True)
        self.ylog.setChecked(True)
        self.use_log_z = True
        self.target = Impedance()
        self.target.setRange(0, 100000)
        self.target.setDecimals(3)
        # Applied on Enter: the digits on the way to 150 are no targets to bring into view.
        self.target.setKeyboardTracking(False)
        self.target.setAccessibleName("목표 임피던스 (mΩ)")
        self.target.setToolTip("|Z| 그래프에 표시할 목표 임피던스 선 · Enter로 적용 · 0은 표시 안 함")
        self.target.valueChanged.connect(self._goal)
        self.fit_button = button("맞춤", self.fit)
        self.fit_button.setToolTip("표시한 곡선 전체 보기")
        self.controls = QWidget()
        controls = row(
            label("주파수 응답", "heading"),
            self.mode,
            self.source,
            self.xlog,
            self.ylog,
            # The unit stands outside the box: text around the number takes the caret of a click.
            label("목표 (mΩ)"),
            self.target,
            self.fit_button,
        )
        controls.setContentsMargins(0, 0, 0, 0)
        self.controls.setLayout(controls)
        layout.addWidget(self.controls)
        self.stack = QStackedWidget()
        self.empty = label(IDLE, "muted")
        self.empty.setWordWrap(True)
        self.empty.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.empty.setStyleSheet("background: #15181d; border: 1px solid #414751")
        self.stack.addWidget(self.empty)
        self.chart = pg.PlotWidget(
            background="#15181d",
            axisItems={"bottom": Axis("bottom"), "left": Axis("left")},
            enableMenu=False,
        )
        self.chart.setAccessibleName("주파수에 따른 포트별 응답 곡선")
        self.chart.hideButtons()
        self.chart.showGrid(x=True, y=True, alpha=0.25)
        self.chart.setMinimumHeight(130)
        # Its keys are window shortcuts, so a tab stop here would only hide the focus.
        self.chart.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        self.stack.addWidget(self.chart)
        layout.addWidget(self.stack, 1)
        self.readout = label("", "accent")
        self.hint = label("휠 확대 · 드래그 이동 · 클릭 고정", "muted")
        self.hint.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Preferred)
        self.hint.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        layout.addLayout(row(self.readout, self.hint))
        self.addWidget(top)
        self.cursor = pg.InfiniteLine(
            angle=90, pen=pg.mkPen("#c1cfdf", style=Qt.PenStyle.DashLine, width=self.devicePixelRatioF())
        )
        self.dots = pg.ScatterPlotItem(size=8, pen=pg.mkPen("#15181d", width=1.5))
        self.goal = pg.InfiniteLine(
            angle=0,
            pen=pg.mkPen("#ffcd89", style=Qt.PenStyle.DashLine, width=self.devicePixelRatioF()),
            label="",
            labelOpts={"position": 0.02, "anchors": [(0, 1), (0, 1)], "color": "#ffcd89"},
        )
        for item in (self.cursor, self.dots, self.goal):
            item.setZValue(2)
            self.chart.addItem(item, ignoreBounds=True)
        scene = self.chart.scene()
        self.motion = pg.SignalProxy(scene.sigMouseMoved, rateLimit=30, slot=self._move)
        scene.sigMouseClicked.connect(self._click)
        QShortcut(QKeySequence("Alt+Left"), self, lambda: self._step(-1))
        QShortcut(QKeySequence("Alt+Right"), self, lambda: self._step(1))

        lower = QWidget()
        table_area = QVBoxLayout(lower)
        table_area.setContentsMargins(0, 0, 0, 0)
        table_area.setSpacing(7)
        self.count = label("", "accent")
        self.search = QLineEdit()
        self.search.setPlaceholderText("포트 검색")
        self.search.setAccessibleName("포트 이름과 번호 검색")
        self.search.setClearButtonEnabled(True)
        self.search.textChanged.connect(self._filter)
        self.search.setToolTip("검색은 포트 목록에만 적용됩니다. Ctrl+F")
        self.select = button("모두 표시", lambda: self._check(True))
        self.clear = button("표시 해제", lambda: self._check(False))
        table_area.addLayout(
            row(label("응답 포트", "heading"), self.count, self.search, self.select, self.clear)
        )
        self.table = QTableWidget(0, 5)
        self.table.setAccessibleName("응답 포트 i와 커서 값, 최소·최대 응답")
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        self.table.setAlternatingRowColors(True)
        self.table.setShowGrid(False)
        self.table.setWordWrap(False)
        self.table.setTextElideMode(Qt.TextElideMode.ElideMiddle)
        self.table.verticalHeader().hide()
        self.table.verticalHeader().setDefaultSectionSize(max(28, self.fontMetrics().height() + 10))
        self.table.horizontalHeader().setSectionResizeMode(0, QHeaderView.ResizeMode.Stretch)
        self.table.horizontalHeader().setMinimumSectionSize(76)
        # A value drawn with its middle cut out reads as another value, so the columns hold the
        # longest text of their format. 18 is the margin of a cell and a pixel to spare.
        # shortcut: 1000 ports give longer texts that are cut, widen if seen
        for k, text in enumerate(("S888,888", "-0.000123456"), 1):
            self.table.setColumnWidth(k, self.table.fontMetrics().horizontalAdvance(text) + 18)
        self.table.setMinimumHeight(84)
        # Tab would otherwise walk the cells for ever and never leave the table.
        self.table.setTabKeyNavigation(False)
        self.table.itemChanged.connect(self.redraw)
        self.table.cellDoubleClicked.connect(lambda i, _: self._check(True, i))
        self.table.currentCellChanged.connect(self._highlight)
        table_area.addWidget(self.table)
        self.addWidget(lower)
        self.setSizes([490, 230])
        self.mode.currentIndexChanged.connect(self._update)
        self.source.currentIndexChanged.connect(self._update)
        self.xlog.toggled.connect(self.redraw)
        self.ylog.toggled.connect(self.redraw)

    def set_ports(self, names):
        self.result = None
        self.names = names
        self.stack.setCurrentIndex(0)
        self.waiting()
        self.controls.setEnabled(False)
        self.readout.setText("전체 포트를 해석합니다. 체크한 곡선만 표시합니다.")
        self.hint.clear()
        self.search.clear()
        self.mode.setCurrentIndex(0)
        self.source.clear()
        self.source.addItem("각 포트 자체 응답")
        self.source.addItems([f"입력 P{i + 1}  ·  {name}" for i, name in enumerate(names)])
        self.colors = [
            QColor(COLORS[i]) if i < len(COLORS) else QColor.fromHsv((137 * i) % 360, 122, 247)
            for i in range(len(names))
        ]
        self.table.setHorizontalHeaderLabels(["포트 이름", "항목", "커서", "최소", "최대"])
        self.table.horizontalHeaderItem(0).setToolTip("항목을 더블클릭하면 해당 곡선만 표시합니다.")
        self.table.horizontalHeaderItem(4).setToolTip(
            "|Z|는 가장 높은 공진 피크와 그 주파수 · 피크가 없으면 해석 범위의 최댓값"
        )
        with QSignalBlocker(self.table):
            self.table.setRowCount(0)
            self.table.setRowCount(len(names))
            for i, name in enumerate(names):
                item = QTableWidgetItem(f"P{i + 1}   {name}")
                item.setToolTip(f"P{i + 1}   {name}\n더블클릭하면 해당 곡선만 표시합니다.")
                icon = QPixmap(14, 4)
                icon.fill(self.colors[i])
                item.setIcon(QIcon(icon))
                item.setCheckState(CHECKED if i < 3 else Qt.CheckState.Unchecked)
                self.table.setItem(i, 0, item)
                for k in range(1, 5):
                    cell = QTableWidgetItem("—")
                    cell.setTextAlignment(Qt.AlignmentFlag.AlignCenter)
                    self.table.setItem(i, k, cell)
            self.table.setCurrentCell(0, 0)
        self._filter("")
        self.redraw()

    def waiting(self, stage=None):
        """Before the first result: the hint, or the latest stages of the analysis that is running."""
        if self.result is None:
            if stage is None:
                self.stages = []
            elif [stage] != self.stages[-1:]:
                self.stages = [*self.stages[-5:], stage]
            self.empty.setText("\n".join(self.stages) or IDLE)

    def _filter(self, query):
        for i in range(self.table.rowCount()):
            self.table.setRowHidden(i, query.casefold() not in self.table.item(i, 0).text().casefold())
        self.select.setText("검색 결과 표시" if query else "모두 표시")
        self.clear.setText("결과 체크 해제" if query else "표시 해제")
        self.clear.setToolTip("목록에 보이는 포트의 체크 해제")

    def _check(self, on, only=None):
        with QSignalBlocker(self.table):
            for i in range(self.table.rowCount()):
                if only is not None or not self.table.isRowHidden(i):
                    enabled = on if only is None else i == only
                    self.table.item(i, 0).setCheckState(CHECKED if enabled else Qt.CheckState.Unchecked)
        self.redraw()

    def _highlight(self, current, _column, previous, _previous_column):
        for i in (previous, current):
            if i in self.curves:
                active = i == current
                self.curves[i].setPen(self._pen(i, active))
                self.curves[i].setZValue(int(active))

    def _pen(self, i, active=False):
        # pyqtgraph uses cosmetic pens measured in physical pixels.
        return pg.mkPen(self.colors[i], width=(2.5 if active else 1.6) * self.devicePixelRatioF())

    def set_result(self, result, log):
        if self.names != result.names:
            self.set_ports(result.names)
        self.controls.setEnabled(True)
        with QSignalBlocker(self.xlog):
            self.xlog.setChecked(log)
        self.result = result
        self.pinned = False
        self.index = len(result.frequencies) // 2
        self.axes = None
        self._update()

    def _update(self):
        if self.result is None:
            return
        mode = self.mode.currentIndex()
        if self.ylog.isEnabled():
            self.use_log_z = self.ylog.isChecked()
        with QSignalBlocker(self.ylog):
            self.ylog.setEnabled(mode == 0)
            self.ylog.setChecked(mode == 0 and self.use_log_z)
        source = self.source.currentIndex() - 1
        self.source.setToolTip(
            self.source.currentText() + "\n입력 j 선택 시 응답 포트별 (i, j) 원소를 표시합니다."
        )
        self.data = values(self.result, mode, source)
        unit = UNITS[mode]
        top = "최대" if mode else "최대 피크"
        self.table.setHorizontalHeaderLabels(
            ["포트 이름", "항목", f"커서 ({unit})", f"최소 ({unit})", f"{top} ({unit})"]
        )
        self.chart.setLabel("left", MODES[mode], color="#c4cfdd")
        with QSignalBlocker(self.table):
            for i, series in enumerate(self.data):
                j = i if source < 0 else source
                self.table.item(i, 1).setText(f"{'Z' if mode < 2 else 'S'}{i + 1},{j + 1}")
                for col, fn in ((3, np.nanargmin), (4, np.nanargmax if mode else peak)):
                    cell = self.table.item(i, col)
                    if np.isnan(series).all():
                        cell.setText("—")
                        cell.setToolTip("")
                    else:
                        k = fn(series)
                        at = self.result.frequencies[k]
                        # Where the maximum lies decides what it means, so the cell says it.
                        cell.setText(number(series[k]) + (f" · {frequency(at, 4)}" if col == 4 else ""))
                        tip = f"{series[k]:.9g} {unit}  ·  {frequency(at)}"
                        if fn is peak and series[k] < np.nanmax(series):
                            tip += f"\n공진 피크 · 해석 범위 끝은 {np.nanmax(series):.9g} {unit}"
                        cell.setToolTip(tip)
        # Only as wide as the values of all rows ask for, hidden ones included: names need the room.
        advance, head = self.table.fontMetrics().horizontalAdvance, self.table.horizontalHeader()
        for k in (3, 4):
            longest = max(advance(self.table.item(i, k).text()) for i in range(self.table.rowCount()))
            self.table.setColumnWidth(k, max(head.sectionSizeHint(k), longest + 18))
        self.redraw()

    def _goal(self, typed=None):
        goal = self.target.value()
        self.goal.setVisible(self.mode.currentIndex() == 0 and goal > 0)
        if goal:
            self.goal.setPos(np.log10(goal) if self.chart.getAxis("left").logMode else goal)
            self.goal.label.setFormat(f"목표 {number(goal)} mΩ")
            at, (bottom, top) = self.goal.value(), self.chart.getViewBox().viewRange()[1]
            # A line that was just asked for has to be seen. The zoom along the frequency stays.
            if typed and self.goal.isVisible() and not bottom <= at <= top:
                self.chart.setYRange(min(bottom, at), max(top, at), padding=0.08)

    def _in_view(self):
        """True when a segment of a shown curve can cross the current view."""
        (left, right), (bottom, top) = self.chart.getViewBox().viewRange()
        y = self.y[self.shown]
        low, high = np.fmin(y[:, :-1], y[:, 1:]), np.fmax(y[:, :-1], y[:, 1:])
        return bool(
            ((self.x[1:] >= left) & (self.x[:-1] <= right) & (high >= bottom) & (low <= top)).any()
        )

    def redraw(self):
        self.shown = [
            i for i in range(self.table.rowCount()) if self.table.item(i, 0).checkState() == CHECKED
        ]
        self.count.setText(f"{len(self.shown)} / {self.table.rowCount()}")
        for curve in self.curves.values():
            self.chart.removeItem(curve)
        self.curves.clear()
        if self.result is None:
            return
        xlog = self.xlog.isChecked()
        ylog = self.mode.currentIndex() == 0 and self.ylog.isChecked()
        self.chart.getAxis("bottom").setLogMode(xlog)
        self.chart.getAxis("left").setLogMode(ylog)
        self._goal()
        f = self.result.frequencies
        self.x = np.log10(f) if xlog else f
        with np.errstate(divide="ignore"):
            y = np.log10(self.data) if ylog else self.data
        self.y = np.where(np.isfinite(y), y, np.nan)
        for i in self.shown:
            connect = "finite"
            if self.mode.currentIndex() % 2:
                # A phase wrap at ±180° is not a response through 0°.
                connect = np.abs(np.diff(self.y[i], append=np.nan)) <= 180
            self.curves[i] = self.chart.plot(
                self.x,
                self.y[i],
                pen=self._pen(i),
                connect=connect,
                antialias=len(self.shown) < 20,
            )
        self._highlight(self.table.currentRow(), 0, -1, 0)
        displayed = self.y[self.shown]
        valid = np.isfinite(displayed)
        self.stack.setCurrentIndex(int(valid.any()))
        if not self.shown:
            self.empty.setText("아래 목록에서 표시할 포트를 체크하세요.")
        elif not valid.any():
            self.empty.setText("이 축에 표시할 수 있는 응답이 없습니다. 단위나 로그 축을 변경하세요.")
        self.skipped = not valid.all()
        axes = (self.mode.currentIndex(), self.source.currentIndex(), xlog, ylog)
        # Ticking ports keeps the zoom, unless nothing that is shown would be in it.
        if axes != self.axes or not self._in_view():
            self.fit()
        # With nothing to fit, the view is still the one of the axes it was last fitted for.
        if valid.any():
            self.axes = axes
        self._cursor(self.index)

    def fit(self):
        if self.result is None or not self.shown:
            return
        y = self.y[self.shown]
        if np.isfinite(y).any():
            low, high = np.nanmin(y), np.nanmax(y)
            if self.goal.isVisible():
                low, high = min(low, self.goal.value()), max(high, self.goal.value())
            margin = max((high - low) * 0.08, abs(low) * 1e-5, 1e-12)
            if low == high:
                margin = 0.05 if self.ylog.isChecked() or low == 0 else abs(low) * 0.05
            pad = (self.x[-1] - self.x[0]) * min(0.085, 38 / max(self.chart.width(), 1))
            self.chart.setRange(
                xRange=(self.x[0] - pad, self.x[-1] + pad),
                yRange=(low - margin, high + margin),
                padding=0,
            )

    def _move(self, args):
        if not self.pinned:
            self._at(args[0])

    def _step(self, offset):
        if self.result is not None:
            self.pinned = True
            self._cursor(min(max(0, self.index + offset), len(self.x) - 1))

    def _click(self, event):
        if event.button() == Qt.MouseButton.LeftButton and self._at(event.scenePos()):
            self.pinned = not self.pinned
            self._cursor(self.index)

    def _at(self, pos):
        view = self.chart.getViewBox()
        if self.result is None or not view.sceneBoundingRect().contains(pos):
            return False
        x = view.mapSceneToView(pos).x()
        k = int(np.argmin(np.abs(self.x - x)))
        if k != self.index:
            self._cursor(k)
        return True

    def _cursor(self, k):
        self.index = k
        self.cursor.setPos(self.x[k])
        rows = [i for i in self.shown if np.isfinite(self.y[i, k])]
        self.dots.setData(
            x=np.full(len(rows), self.x[k]), y=self.y[rows, k], brush=[self.colors[i] for i in rows]
        )
        at = frequency(self.result.frequencies[k])
        self.readout.setText(
            f"{'고정' if self.pinned else '커서'}   {at}     ·     {k + 1} / {len(self.x)}"
        )
        hint = "클릭해 고정 해제" if self.pinned else "휠 확대 · 드래그 이동 · 클릭 고정"
        self.hint.setText(("축 범위 밖 값 제외   ·   " if self.skipped else "") + hint)
        with QSignalBlocker(self.table):
            for i, value in enumerate(self.data[:, k]):
                self.table.item(i, 2).setText(number(value))
