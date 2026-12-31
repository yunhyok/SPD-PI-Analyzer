"""Collect notices from the exact wheels in this build and rasterize the application icon."""

import shutil
import sys
from importlib.metadata import distribution
from pathlib import Path

from PySide6.QtCore import QSize
from PySide6.QtGui import QGuiApplication, QIcon, QImageWriter

root = Path(__file__).resolve().parents[1]
notices = root / "build" / "notices"
shutil.copytree(root / "packaging" / "notices", notices, dirs_exist_ok=True)
shutil.copyfile(Path(sys.base_prefix) / "LICENSE.txt", notices / "Python.txt")
for name in [
    "numpy",
    "scipy",
    "shapely",
    "psutil",
    "threadpoolctl",
    "pyqtgraph",
    "pyinstaller",
    "colorama",
    "packaging",
]:
    dist = distribution(name)
    licenses = next(p for p in dist.files if p.name.startswith(("COPYING", "LICENSE")))
    if licenses.parts[1] == "licenses":
        shutil.copytree(dist.locate_file(Path(*licenses.parts[:2])), notices / name, dirs_exist_ok=True)
    else:
        shutil.copyfile(dist.locate_file(licenses), notices / (name + ".txt"))

app = QGuiApplication([])
icon = QIcon(str(root / "pi_analyzer" / "icon.svg"))
writer = QImageWriter(str(root / "build" / "app.ico"), b"ico")
if not writer.write(icon.pixmap(QSize(256, 256)).toImage()):
    raise RuntimeError(writer.errorString())
