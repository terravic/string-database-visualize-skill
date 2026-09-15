"""Verification tests that keep the suite and the skill free of fabricated data.

These guard the project's core promise: every value the skill reports comes from
a live service or a user-supplied file.
"""

import glob
import os
import unittest

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)
SCRIPTS_DIR = os.path.join(REPO_ROOT, "skills", "string_database", "scripts")

BANNED_TEST_TOKENS = (
    "unittest.mock",
    "from mock",
    "import mock",
    "@patch",
    "MagicMock",
    "responses.add",
    "requests_mock",
    "vcr.use_cassette",
)

BANNED_SKILL_TOKENS = (
    "COMMON_PROTEIN_ANNOTATIONS",
    "generateProceduralBackbone",
    "|| 'P04637'",
    "|| '1TUP'",
)


def _python_files(directory: str, pattern: str = "*.py"):
    return sorted(glob.glob(os.path.join(directory, pattern)))


class TestNoMocking(unittest.TestCase):
    def test_test_suite_contains_no_mocking_or_recorded_responses(self):
        this_file = os.path.abspath(__file__)
        for path in _python_files(TESTS_DIR, "test_*.py"):
            if os.path.abspath(path) == this_file:
                continue  # this module names the banned tokens in order to ban them
            with open(path, "r", encoding="utf-8") as handle:
                source = handle.read()
            for token in BANNED_TEST_TOKENS:
                self.assertNotIn(
                    token, source,
                    f"{os.path.basename(path)} uses mocking ({token}); tests must hit real code/services",
                )

    def test_skill_scripts_contain_no_fabricated_data(self):
        for path in _python_files(SCRIPTS_DIR):
            with open(path, "r", encoding="utf-8") as handle:
                source = handle.read()
            for token in BANNED_SKILL_TOKENS:
                self.assertNotIn(
                    token, source,
                    f"{os.path.basename(path)} reintroduced fabricated data ({token})",
                )

    def test_skill_scripts_log_instead_of_printing(self):
        for path in _python_files(SCRIPTS_DIR):
            with open(path, "r", encoding="utf-8") as handle:
                lines = handle.read().splitlines()
            for number, line in enumerate(lines, 1):
                stripped = line.strip()
                if stripped.startswith("#") or "LOGGER" in stripped:
                    continue
                self.assertNotIn(
                    "print(", stripped,
                    f"{os.path.basename(path)}:{number} uses print(); use the module LOGGER instead",
                )
                self.assertNotIn(
                    "sys.stderr.write", stripped,
                    f"{os.path.basename(path)}:{number} writes to stderr directly; use the module LOGGER",
                )


if __name__ == "__main__":
    unittest.main()
