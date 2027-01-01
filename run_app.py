"""Windows GUI entry point and local, non-interactive installer check."""

import multiprocessing
import os
import sys
from pathlib import Path

# One BLAS team per worker would oversubscribe a many-core workstation.
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"


def self_test():
    import json
    from concurrent.futures import ProcessPoolExecutor
    from tempfile import TemporaryDirectory

    import numpy as np
    from PySide6.QtWidgets import QApplication

    from pi_analyzer import __version__, api
    from pi_analyzer.app import MainWindow
    from pi_analyzer.reduce import watch
    from pi_analyzer.theme import apply_theme

    app = QApplication([])
    apply_theme(app)
    window = MainWindow()
    path = Path(sys.argv[3]) if len(sys.argv) > 3 else api.demo_path()
    info = api.inspect_spd(path)
    sweep = np.geomspace if info.logarithmic else np.linspace
    hz = sweep(info.start_hz, info.stop_hz, info.points)
    result = api.analyze(path, hz)
    window.responses.set_ports(info.names)
    window.responses.set_result(result, info.logarithmic)
    app.processEvents()
    with TemporaryDirectory() as folder:
        file = Path(folder) / f"response.s{len(info.names)}p"
        api.write_touchstone(file, result)
        with file.open("r", encoding="ascii") as stream:
            numeric = (line for line in stream if not line.startswith(("!", "#")))
            width = 2 * len(info.names) ** 2 + 1
            for i, frequency in enumerate(hz):
                values = []
                while len(values) < width:
                    values.extend(map(float, next(numeric).split()))
                row = np.array(values)
                actual = row[1::2] + 1j * row[2::2]
                expected = result.s[i].T if len(info.names) == 2 else result.s[i]
                if row[0] != frequency or not np.array_equal(actual, expected.ravel()):
                    raise ValueError("Touchstone self-test failed")
            if next(numeric, None) is not None:
                raise ValueError("Unexpected extra records")
    if path == api.demo_path():
        # The demo is too small for worker processes, which nearly every other board needs.
        context = multiprocessing.get_context("spawn")
        with ProcessPoolExecutor(1, context, watch, (context.Semaphore(0),)) as pool:
            try:
                cpu = pool.submit(api.analyze, path, hz, backend="cpu", workers=1).result(timeout=120)
            finally:
                # Leaving the pool waits for its worker, also for one that hangs.
                for worker in multiprocessing.active_children():
                    worker.kill()
        if not np.allclose(result.z, cpu.z, rtol=1e-6, atol=1e-9):
            raise ValueError("CPU comparison failed")
    window.close()
    return json.dumps(
        {
            "version": __version__,
            "ports": len(result.names),
            "points": len(hz),
            "details": result.details,
            "warnings": result.warnings,
        },
        ensure_ascii=False,
    )


if __name__ == "__main__":
    multiprocessing.freeze_support()
    if sys.argv[1:2] == ["--self-test"]:
        import traceback

        try:
            message, code = self_test(), 0
        except Exception:  # noqa: BLE001 - preserve the traceback in the frozen installer test log
            message, code = traceback.format_exc(), 1
        if len(sys.argv) > 2:
            with Path(sys.argv[2]).open("x", encoding="utf-8") as output:
                output.write(message)
        elif sys.stdout:
            print(message)
        sys.exit(code)
    from pi_analyzer.app import main

    sys.exit(main())
