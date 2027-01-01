"""Run the repository's tests against the private copy with a chosen lumped part of the plane mass.

usage: run_tests_variant.py MASS TEST_FILE [pytest options]
Nothing is written under the repository: no cache, no bytecode, temporary files under out/pytest_tmp.
"""
import os
import sys

HERE = "/tmp/claude-0/s/861341289722/scratchpad/research/element"
REPO = "/home/user/SPD-PI-Analyzer"
sys.path.insert(0, HERE + "/variant")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
sys.dont_write_bytecode = True

import pi_analyzer.mesh as pm  # noqa: E402

assert pm.__file__.startswith(HERE), pm.__file__
pm.MASS = float(sys.argv[1])
pm.MODAL = os.environ.get("ELEMENT_MODAL", "lumped")  # "pattern" for the variant of expH

import pytest  # noqa: E402

os.chdir(REPO)
sys.exit(pytest.main([f"tests/{sys.argv[2]}", "-p", "no:cacheprovider", f"--basetemp={HERE}/out/pytest_tmp", "-q", "-x" if False else "-rf",
                      "--tb=line", *sys.argv[3:]]))
