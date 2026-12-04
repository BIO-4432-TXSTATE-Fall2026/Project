"""The command line loads no heavy library until a subcommand needs it.

Every process calls the CLI out of a stage image, and most images carry only the CLI's own
dependency (boto3) plus their stage's tools: ``hmp_project.cli`` imports every subcommand
module to build its parser, so one module-level ``import pandas`` breaks every image.
"""

import subprocess
import sys

HEAVY = ("pandas", "numpy", "scipy", "matplotlib", "statsmodels", "sklearn", "lightgbm", "shap")


def test_importing_the_cli_loads_no_heavy_library():
    code = f"import sys, hmp_project.cli\nprint(','.join(m for m in {HEAVY!r} if m in sys.modules))"
    loaded = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True, check=True
    ).stdout.strip()
    assert loaded == "", f"importing hmp_project.cli loads {loaded}"


def test_help_builds_every_parser_without_heavy_libraries():
    code = (
        "import sys\n"
        "from hmp_project.cli import main\n"
        "try:\n"
        "    main(['--help'])\n"
        "except SystemExit:\n"
        "    pass\n"
        f"print('loaded:' + ','.join(m for m in {HEAVY!r} if m in sys.modules))"
    )
    out = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True, check=True
    ).stdout.splitlines()
    assert out[-1] == "loaded:", f"building the parser loads {out[-1]}"
