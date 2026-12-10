"""Shared test harness: real CLI invocation and live-service gating.

Design rules for this suite:
- No mocking libraries, no canned API payloads, no committed fixtures posing as
  API responses. Tests either exercise pure functions with inputs they generate
  themselves, or run the real CLI against the live STRING/UniProt services.
- Live tests skip (rather than fail) when the network is unavailable or when
  ``RUN_LIVE_TESTS=0``, so the suite is usable in air-gapped CI.
"""

import functools
import os
import subprocess
import sys
import unittest
import urllib.request

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)
SCRIPTS_DIR = os.path.join(REPO_ROOT, "skills", "string_database", "scripts")
CLI_PATH = os.path.join(SCRIPTS_DIR, "string_cli.py")
SAMPLE_DATA_DIR = os.path.join(REPO_ROOT, "sample_data")

if SCRIPTS_DIR not in sys.path:
    sys.path.insert(0, SCRIPTS_DIR)


def run_cli(*args, check: bool = False, timeout: int = 300, env=None) -> subprocess.CompletedProcess:
    """Run the real CLI in a subprocess and return the completed process."""
    command = [sys.executable, CLI_PATH, *[str(arg) for arg in args]]
    proc = subprocess.run(
        command,
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
        timeout=timeout,
        cwd=REPO_ROOT,
        env=env,
    )
    if check and proc.returncode != 0:
        raise AssertionError(
            f"CLI command failed ({proc.returncode}): {' '.join(command)}\n"
            f"stdout:\n{proc.stdout}\nstderr:\n{proc.stderr}"
        )
    return proc


def read_tsv(path: str):
    """Return ``(header_columns, data_rows)`` for a TSV file written by the CLI."""
    with open(path, "r", encoding="utf-8") as handle:
        lines = [line for line in handle.read().splitlines() if line.strip()]
    if not lines:
        return [], []
    return lines[0].split("\t"), lines[1:]


def _reachable(url: str) -> bool:
    try:
        with urllib.request.urlopen(url, timeout=15):
            return True
    except Exception:  # noqa: BLE001 - any failure means "treat as offline"
        return False


@functools.lru_cache(maxsize=1)
def string_api_reachable() -> bool:
    """True when live STRING tests should run."""
    if os.getenv("RUN_LIVE_TESTS", "1") != "1":
        return False
    return _reachable("https://string-db.org/api/tsv/version")


@functools.lru_cache(maxsize=1)
def uniprot_api_reachable() -> bool:
    """True when live UniProt annotation tests should run."""
    if os.getenv("RUN_LIVE_TESTS", "1") != "1":
        return False
    return _reachable("https://rest.uniprot.org/uniprotkb/P04637?fields=accession&format=json")


def _skip_unless_lazy(predicate, reason: str):
    """Skip a TestCase class or test method lazily at execution time (not import time)."""
    def decorator(obj):
        if isinstance(obj, type) and issubclass(obj, unittest.TestCase):
            orig_setup_class = obj.setUpClass.__func__

            @classmethod
            def _gated_setup_class(cls):
                if not predicate():
                    raise unittest.SkipTest(reason)
                orig_setup_class(cls)

            obj.setUpClass = _gated_setup_class
            return obj

        @functools.wraps(obj)
        def wrapper(*args, **kwargs):
            if not predicate():
                raise unittest.SkipTest(reason)
            return obj(*args, **kwargs)

        return wrapper

    return decorator


live_string = _skip_unless_lazy(
    string_api_reachable, "STRING API unreachable or RUN_LIVE_TESTS=0"
)
live_uniprot = _skip_unless_lazy(
    uniprot_api_reachable, "UniProt API unreachable or RUN_LIVE_TESTS=0"
)
#: The asynchronous Values/Ranks job is the slowest live test (a real STRING job
#: typically completes in 1-2 minutes, but the queue can be much slower). It runs
#: with the rest of the live suite by default; export RUN_LIVE_VALUESRANKS=0 to
#: skip it when STRING's queue is backed up.
slow_async = _skip_unless_lazy(
    lambda: string_api_reachable() and os.getenv("RUN_LIVE_VALUESRANKS", "1") == "1",
    "STRING API unreachable, RUN_LIVE_TESTS=0, or RUN_LIVE_VALUESRANKS=0",
)
