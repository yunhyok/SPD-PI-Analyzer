from pathlib import Path

from PySide6.QtCore import QLibraryInfo, QLocale, Qt, QTranslator
from PySide6.QtGui import QColor, QFont, QIcon, QPalette
from PySide6.QtWidgets import QDoubleSpinBox, QHBoxLayout, QLabel, QPushButton


class Impedance(QDoubleSpinBox):
    def textFromValue(self, value):
        return self.locale().toString(value, "g", 10)


def label(text, style=""):
    widget = QLabel(text)
    widget.setTextFormat(Qt.TextFormat.PlainText)
    widget.setObjectName(style)
    return widget


def button(text, fn, style=""):
    widget = QPushButton(text)
    widget.setObjectName(style)
    widget.clicked.connect(fn)
    return widget


def row(*widgets):
    layout = QHBoxLayout()
    layout.setSpacing(8)
    for w in widgets:
        if w is None:
            layout.addStretch()
        else:
            layout.addWidget(w)
    return layout


def apply_theme(app):
    app.setStyle("Fusion")
    app.setWindowIcon(QIcon(str(Path(__file__).with_name("icon.svg"))))
    app.setFont(QFont("Malgun Gothic", 10))
    translator = QTranslator(app)
    # Qt's own OK, Close, Yes and No. They stay English when the build lacks the file.
    if translator.load(
        QLocale("ko_KR"), "qtbase", "_", QLibraryInfo.path(QLibraryInfo.LibraryPath.TranslationsPath)
    ):
        app.installTranslator(translator)
    palette = QPalette()
    for name, color in {
        "Window": "#202226",
        "WindowText": "#eceef1",
        "Base": "#1d2025",
        "AlternateBase": "#23272d",
        "Text": "#eceef1",
        "Button": "#383e47",
        "ButtonText": "#eceef1",
        "Highlight": "#345d8c",
        "HighlightedText": "#ffffff",
        "PlaceholderText": "#adb7c5",
        "Light": "#646b76",
        "Mid": "#535962",
        "Dark": "#15181d",
        "ToolTipBase": "#30343a",
        "ToolTipText": "#eceef1",
    }.items():
        palette.setColor(getattr(QPalette.ColorRole, name), QColor(color))
    for role in ("Text", "ButtonText", "WindowText"):
        palette.setColor(
            QPalette.ColorGroup.Disabled, getattr(QPalette.ColorRole, role), QColor("#99a5b4")
        )
    app.setPalette(palette)
    app.setStyleSheet("""
        QLabel { background: transparent; border: none; }
        QLabel#brand { font-size: 20pt; font-weight: 700; }
        QLabel#heading { font-size: 11pt; font-weight: 700; }
        QLabel#accent { color: #99c8ff; font-weight: 600; }
        QLabel#muted { color: #bbc5d2; }
        QLabel#warning, QPushButton#warning { color: #ffcd89; }
        QFrame#panel { background: #2b2e34; border: 1px solid #464d58; border-radius: 6px; }
        QFrame#rule { background: #494e57; }
        QScrollArea { border: none; background: transparent; }
        QLineEdit, QComboBox {
            background: #1d2025; border: 1px solid #6f7a88; border-radius: 4px;
            padding: 4px 6px; min-height: 19px; selection-background-color: #345d8c;
        }
        QComboBox QAbstractItemView { background: #292d33; }
        QPushButton {
            padding: 5px 10px; min-height: 18px; border-radius: 4px; font-weight: 600;
            border: 1px solid #6f7a88; background: #383e47;
        }
        QPushButton:hover { background: #454e59; border-color: #919dae; }
        QPushButton:pressed { background: #202733; }
        QPushButton#primary { background: #386cb0; border-color: #6794ce; color: white; }
        QPushButton#primary:hover { background: #4077be; }
        QPushButton#primary:pressed { background: #2e5b96; }
        QPushButton:disabled, QPushButton#primary:disabled, QLineEdit:disabled,
        QComboBox:disabled, QDoubleSpinBox:disabled, QSpinBox:disabled {
            background: #292d33; color: #99a5b4; border-color: #464f5b;
        }
        QTableView, QPlainTextEdit {
            background: #191c21; alternate-background-color: #21252b;
            border: 1px solid #474f5b; selection-background-color: #314e73;
        }
        QTableView::item { border: none; padding: 0px 5px; }
        QTableView::indicator:unchecked, QCheckBox::indicator:unchecked {
            border: 1px solid #8996a9; border-radius: 2px; background: #15181d;
        }
        QHeaderView::section {
            background: #343941; color: #e2e8f1; padding: 5px; font-weight: 600;
            border: none; border-right: 1px solid #49505b;
        }
        QTableView:focus, QComboBox:focus,
        QDoubleSpinBox:focus, QSpinBox:focus, QPlainTextEdit:focus { border-color: #8fc1ff; }
        /* One pixel more than at rest, taken from the padding so that the text stays in place.
           On a QComboBox it would also cut the last row of the open list. */
        QLineEdit:focus { border: 2px solid #8fc1ff; padding: 3px 5px; }
        QPushButton:focus { border: 2px solid #8fc1ff; padding: 4px 9px; }
        QPushButton#primary:focus { border-color: #ffffff; }
        QCheckBox:focus { color: #8fc1ff; }
        QPushButton#warning:disabled { color: #99a5b4; }
        QProgressBar {
            border: 1px solid #6f7a88; background: #171a1f; border-radius: 4px;
            text-align: center; color: #ffffff; font-weight: 600;
        }
        QProgressBar::chunk { background: #386cb0; }
        QStatusBar { background: #191c21; border-top: 1px solid #383d44; padding: 2px; }
        QStatusBar::item { border: none; }
        QMenuBar { background: #1b1d21; border-bottom: 1px solid #383d44; }
        QMenuBar::item { background: transparent; padding: 5px 10px; }
        QMenuBar::item:selected, QMenuBar::item:pressed { background: #383e47; }
        QMenu { background: #292d33; border: 1px solid #535962; padding: 4px; }
        QMenu::item { padding: 5px 28px 5px 26px; }
        QMenu::item:selected { background: #345d8c; }
        QMenu::item:disabled { color: #99a5b4; }
        QSplitter::handle:hover { background: #6287b4; }
        QToolTip { background: #363b43; color: #ffffff; border: 1px solid #737d88; padding: 5px; }
    """)
