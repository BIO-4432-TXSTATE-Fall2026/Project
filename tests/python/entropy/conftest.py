"""The entropy tests need numpy and scipy, which only some pixi environments carry."""

import importlib.util

collect_ignore_glob = (
    [] if all(importlib.util.find_spec(m) for m in ("numpy", "scipy")) else ["test_*.py"]
)
