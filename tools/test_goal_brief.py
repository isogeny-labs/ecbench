"""Regression checks for the session goal brief."""

import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("goal_brief.py")

# More active-item lines than any cap used below, in one file, so that the
# brief's ACTIVE.md section is a single long string rather than many elements.
ACTIVE = (
    "# Active goal and items\n\n"
    "## Current goal\n\n"
    "**Something pinned** (pinned 2026-12-29).\n\n"
    "## Active items (top = next)\n"
    + "".join("- [ ] item %d\n" % n for n in range(40))
)


def brief(root, *args):
    # goal_brief.py takes its repository root from CLAUDE_PROJECT_DIR.
    env = dict(os.environ, CLAUDE_PROJECT_DIR=str(root))
    return subprocess.run(
        [sys.executable, str(SCRIPT), *args],
        check=True, capture_output=True, text=True, env=env,
    ).stdout


class GoalBriefTests(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.root = Path(self._tmp.name)
        (self.root / "docs").mkdir()
        (self.root / "docs" / "ACTIVE.md").write_text(ACTIVE)
        self.addCleanup(self._tmp.cleanup)

    def test_max_lines_caps_printed_lines_not_list_elements(self):
        uncapped = brief(self.root, "--max-lines", "10000").splitlines()
        self.assertGreater(len(uncapped), 20)
        for cap in (20, 30):
            printed = brief(self.root, "--max-lines", str(cap)).splitlines()
            self.assertLessEqual(len(printed), cap, printed)

    def test_truncation_keeps_the_protocol_block(self):
        printed = brief(self.root, "--max-lines", "20")
        self.assertIn("## Protocol", printed)
        self.assertIn("truncated at 20 lines", printed)

    def test_a_brief_under_the_cap_is_printed_whole(self):
        self.assertEqual(brief(self.root, "--max-lines", "10000"),
                         brief(self.root, "--max-lines", "1000"))
        self.assertNotIn("truncated at", brief(self.root, "--max-lines", "10000"))


if __name__ == "__main__":
    unittest.main()
