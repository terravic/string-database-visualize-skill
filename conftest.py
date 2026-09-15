"""Pytest bootstrap: make the skill scripts and the test harness importable.

Ensures ``from string_cli import ...``, ``from dashboard_builder import ...`` and
``from harness import ...`` work regardless of the working directory pytest is
invoked from.
"""

import os
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))

for path in (
    os.path.join(ROOT, "tests"),
    os.path.join(ROOT, "skills", "string_database", "scripts"),
):
    if path not in sys.path:
        sys.path.insert(0, path)
