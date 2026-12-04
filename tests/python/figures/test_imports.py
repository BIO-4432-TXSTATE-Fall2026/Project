"""The figures need no scipy: the ``figures`` environment does not carry it.

The test environments do, so a stray import would pass every other test. Here scipy is
blocked in a fresh interpreter before the figure modules are imported.
"""

import subprocess
import sys

import pytest

pytest.importorskip("matplotlib")
pytest.importorskip("pandas")


def test_figure_modules_import_without_scipy():
    code = (
        "import sys\n"
        "sys.modules['scipy'] = None\n"
        "import hmp_project.figures.data, hmp_project.figures.plots\n"
    )
    done = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
