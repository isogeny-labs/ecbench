"""Regression checks for the pinned crypto sparse-checkout input scanner."""

import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("crypto_inputs.py")


class CryptoInputsTests(unittest.TestCase):
    def test_external_rust_sources_and_their_embedded_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            repo = Path(tmp)
            files = {
                "Cargo.toml": '[package]\nname = "root"\nversion = "0.1.0"\n'
                '[dependencies]\nhelper = { path = "crates/helper" }\n',
                "src/lib.rs": '#[path = "../research/external.rs"]\nmod external;\n',
                "research/external.rs": 'include!("nested.rs");\n'
                'const DATA: &str = include_str!("fixture.txt");\n',
                "research/nested.rs": "pub const VALUE: u8 = 1;\n",
                "research/fixture.txt": "test data\n",
                "crates/helper/Cargo.toml": '[package]\nname = "helper"\nversion = "0.1.0"\n',
                "crates/helper/src/lib.rs": 'const DATA: &str = include_str!('
                'concat!(env!("CARGO_MANIFEST_DIR"), "/data/extra.txt"));\n',
                "crates/helper/data/extra.txt": "helper data\n",
            }
            for name, content in files.items():
                path = repo / name
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text(content)
            subprocess.run(["git", "init", "-q", str(repo)], check=True)
            subprocess.run(["git", "-C", str(repo), "add", "."], check=True)
            subprocess.run(
                ["git", "-C", str(repo), "-c", "user.name=Test",
                 "-c", "user.email=test@example.invalid", "commit", "-qm", "fixture"],
                check=True,
            )

            result = subprocess.run(
                [sys.executable, str(SCRIPT), str(repo)],
                check=True, capture_output=True, text=True,
            )
            patterns = set(result.stdout.splitlines())
            self.assertTrue({
                "/research/external.rs",
                "/research/nested.rs",
                "/research/fixture.txt",
                "/crates/helper/data/extra.txt",
            }.issubset(patterns))

    def test_missing_manifest_and_nested_crates_and_escape_rejection(self):
        import crypto_inputs

        with self.assertRaises(SystemExit):
            crypto_inputs.norm("../outside.rs")
        self.assertEqual(crypto_inputs.norm("./a/b/../c/./d.rs"), "a/c/d.rs")

        with tempfile.TemporaryDirectory() as tmp:
            repo = Path(tmp)
            files = {
                "Cargo.toml": '[package]\nname = "root"\nversion = "0.1.0"\n'
                '[dependencies]\na = { path = "crates/a" }\nghost = { path = "crates/ghost" }\n',
                "src/lib.rs": 'const BIN: &[u8] = include_bytes!("../fixtures/blob.bin");\n',
                "fixtures/blob.bin": "raw-bytes",
                "crates/a/Cargo.toml": '[package]\nname = "a"\nversion = "0.1.0"\n'
                '[dependencies]\nb = { path = "nested/b" }\n',
                "crates/a/src/lib.rs": "pub fn f() -> u32 { 7 }\n",
                "crates/a/nested/b/Cargo.toml": '[package]\nname = "b"\nversion = "0.1.0"\n',
                "crates/a/nested/b/src/lib.rs": 'const D: &str = include_str!('
                'concat!(env!("CARGO_MANIFEST_DIR"), "/assets/table.json"));\n',
                "crates/a/nested/b/assets/table.json": "{}\n",
            }
            for name, content in files.items():
                path = repo / name
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text(content)
            subprocess.run(["git", "init", "-q", str(repo)], check=True)
            subprocess.run(["git", "-C", str(repo), "add", "."], check=True)
            subprocess.run(
                ["git", "-C", str(repo), "-c", "user.name=Test",
                 "-c", "user.email=test@example.invalid", "commit", "-qm", "fixture"],
                check=True,
            )

            result = subprocess.run(
                [sys.executable, str(SCRIPT), str(repo)],
                check=True, capture_output=True, text=True,
            )
            lines = result.stdout.splitlines()
            self.assertIn("/fixtures/blob.bin", lines)
            self.assertIn("/crates/a/nested/b/Cargo.toml", lines)
            # First-seen crate prefix ownership (`crates/a` precedes `crates/a/nested/b`),
            # matching the reference implementation's `next(c for c in crates if ...)`.
            crates_by_dir = {"crates/a": "crates/a", "crates/a/nested/b": "crates/a/nested/b"}
            self.assertEqual(
                crypto_inputs.owner_crate("crates/a/nested/b/src/lib.rs", crates_by_dir),
                "crates/a/nested/b",
            )

    def test_goal_brief_dated_logs_and_open_threads(self):
        import goal_brief

        with tempfile.TemporaryDirectory() as tmp:
            logs = Path(tmp)
            for idx in range(1, 10):
                day = f"2026-12-0{idx}"
                (logs / f"{day}.md").write_text(
                    f"# {day}\n## Session A\n### Open threads\n- None.\n"
                )
            (logs / "2026-12-09-topic.md").write_text(
                "# Topic\n## Entry 1\n### Open threads\n- Follow up on batch reader\n"
            )
            recent = goal_brief.dated_logs(logs, latest_dates=2)
            self.assertEqual(sorted(recent.keys()), ["2026-12-08", "2026-12-09"])
            # Topic log precedes daily shared log.
            self.assertEqual(
                [p.name for p in recent["2026-12-09"]],
                ["2026-12-09-topic.md", "2026-12-09.md"],
            )
            self.assertEqual(goal_brief.open_threads(logs / "2026-12-09.md"), [])
            threads = goal_brief.open_threads(logs / "2026-12-09-topic.md")
            self.assertEqual(len(threads), 1)
            self.assertEqual(threads[0][1], ["- Follow up on batch reader"])


if __name__ == "__main__":
    unittest.main()
