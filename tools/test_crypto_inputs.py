"""Regression and Python-vs-Rust equivalence checks for ecbench tools."""

import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("crypto_inputs.py")
GOAL_SCRIPT = Path(__file__).with_name("goal_brief.py")


def _init_repo(repo: Path, files: dict[str, str]) -> None:
    for name, content in files.items():
        path = repo / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(content, encoding="utf-8")
    subprocess.run(["git", "init", "-q", str(repo)], check=True)
    subprocess.run(["git", "-C", str(repo), "add", "."], check=True)
    subprocess.run(
        [
            "git",
            "-C",
            str(repo),
            "-c",
            "user.name=Test",
            "-c",
            "user.email=test@example.invalid",
            "commit",
            "-qm",
            "fixture",
        ],
        check=True,
    )


class CryptoInputsTests(unittest.TestCase):
    def test_external_rust_sources_and_their_embedded_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            repo = Path(tmp)
            _init_repo(
                repo,
                {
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
                },
            )

            result = subprocess.run(
                [sys.executable, str(SCRIPT), str(repo)],
                check=True,
                capture_output=True,
                text=True,
            )
            patterns = set(result.stdout.splitlines())
            self.assertTrue(
                {
                    "/research/external.rs",
                    "/research/nested.rs",
                    "/research/fixture.txt",
                    "/crates/helper/data/extra.txt",
                }.issubset(patterns)
            )

    def test_missing_manifest_and_nested_crates_and_escape_rejection(self):
        import crypto_inputs

        with self.assertRaises(SystemExit):
            crypto_inputs.norm("../outside.rs")
        self.assertEqual(crypto_inputs.norm("./a/b/../c/./d.rs"), "a/c/d.rs")

        with tempfile.TemporaryDirectory() as tmp:
            repo = Path(tmp)
            _init_repo(
                repo,
                {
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
                },
            )

            result = subprocess.run(
                [sys.executable, str(SCRIPT), str(repo)],
                check=True,
                capture_output=True,
                text=True,
            )
            lines = result.stdout.splitlines()
            self.assertIn("/fixtures/blob.bin", lines)
            self.assertIn("/crates/a/nested/b/Cargo.toml", lines)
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
                    f"# {day}\n## Session A\n### Open threads\n- None.\n",
                    encoding="utf-8",
                )
            (logs / "2026-12-09-topic.md").write_text(
                "# Topic\n## Entry 1\n### Open threads\n- Follow up on batch reader\n",
                encoding="utf-8",
            )
            recent = goal_brief.dated_logs(logs, latest_dates=2)
            self.assertEqual(sorted(recent.keys()), ["2026-12-08", "2026-12-09"])
            self.assertEqual(
                [p.name for p in recent["2026-12-09"]],
                ["2026-12-09-topic.md", "2026-12-09.md"],
            )
            self.assertEqual(goal_brief.open_threads(logs / "2026-12-09.md"), [])
            threads = goal_brief.open_threads(logs / "2026-12-09-topic.md")
            self.assertEqual(len(threads), 1)
            self.assertEqual(threads[0][1], ["- Follow up on batch reader"])

    def test_python_and_native_rust_equivalence_for_crypto_inputs(self):
        import crypto_inputs

        rust_bin = crypto_inputs._ensure_rust_binary(force=True)
        self.assertIsNotNone(rust_bin, "expected rustc to build native ecbench_tools_rs binary")

        py_env = {**os.environ, "ECBENCH_TOOLS_NO_RUST": "1"}
        rs_env = {k: v for k, v in os.environ.items() if k != "ECBENCH_TOOLS_NO_RUST"}

        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)

            # Case 1: complex multi-crate repo with #[path], include!, include_str!, include_bytes!, CARGO_MANIFEST_DIR
            repo1 = base / "repo1"
            _init_repo(
                repo1,
                {
                    "Cargo.toml": '[package]\nname = "root"\nversion = "0.1.0"\n'
                    '[dependencies]\na = { version = "0.1", path = "crates/a" }\n'
                    'ghost = { path = "crates/missing" }\n',
                    "src/lib.rs": '#[ path = "../research/ext.rs" ]\nmod ext;\n'
                    'const B: &[u8] = include_bytes!("../fixtures/raw.bin");\n'
                    'my_include!("not_a_macro.rs");\n',
                    "research/ext.rs": 'include!( "sub/part.rs" );\n'
                    'const S: &str = include_str!("table.txt");\n',
                    "research/sub/part.rs": "pub const K: usize = 3;\n",
                    "research/table.txt": "123\n",
                    "fixtures/raw.bin": "abc",
                    "crates/a/Cargo.toml": '[package]\nname = "a"\nversion = "0.1.0"\n'
                    '[dependencies]\nb = { path = "nested/b" }\n',
                    "crates/a/src/lib.rs": "pub fn a() {}\n",
                    "crates/a/nested/b/Cargo.toml": '[package]\nname = "b"\nversion = "0.1.0"\n',
                    "crates/a/nested/b/src/lib.rs": 'const J: &str = include_str!(\n'
                    '    concat!(env!("CARGO_MANIFEST_DIR"), "/data/cfg.json")\n);\n',
                    "crates/a/nested/b/data/cfg.json": '{"ok": true}\n',
                },
            )
            out_py = subprocess.run(
                [sys.executable, "-I", str(SCRIPT), str(repo1)],
                check=True,
                capture_output=True,
                text=True,
                env=py_env,
            ).stdout
            out_shim = subprocess.run(
                [sys.executable, "-I", str(SCRIPT), str(repo1)],
                check=True,
                capture_output=True,
                text=True,
                env=rs_env,
            ).stdout
            out_rs = subprocess.run(
                [rust_bin, "crypto-inputs", str(repo1)],
                check=True,
                capture_output=True,
                text=True,
                env=rs_env,
            ).stdout
            self.assertEqual(out_py, out_rs)
            self.assertEqual(out_py, out_shim)

            # Case 2: empty pattern output
            repo2 = base / "repo2"
            _init_repo(
                repo2,
                {
                    "Cargo.toml": '[package]\nname = "empty"\nversion = "0.1.0"\n',
                    "src/lib.rs": "pub fn noop() {}\n",
                },
            )
            self.assertEqual(
                subprocess.run(
                    [sys.executable, str(SCRIPT), str(repo2)],
                    check=True,
                    capture_output=True,
                    text=True,
                    env=py_env,
                ).stdout,
                subprocess.run(
                    [rust_bin, "crypto-inputs", str(repo2)],
                    check=True,
                    capture_output=True,
                    text=True,
                ).stdout,
            )

            # Case 3: escaping `..` path must fail non-zero with identical error text
            repo3 = base / "repo3"
            _init_repo(
                repo3,
                {
                    "Cargo.toml": '[package]\nname = "bad"\nversion = "0.1.0"\n',
                    "src/lib.rs": 'const X: &str = include_str!("../../escape.txt");\n',
                },
            )
            err_py = subprocess.run(
                [sys.executable, str(SCRIPT), str(repo3)],
                capture_output=True,
                text=True,
                env=py_env,
            )
            err_rs = subprocess.run(
                [rust_bin, "crypto-inputs", str(repo3)],
                capture_output=True,
                text=True,
            )
            self.assertNotEqual(err_py.returncode, 0)
            self.assertNotEqual(err_rs.returncode, 0)
            self.assertIn("path escapes the crypto checkout:", err_py.stderr)
            self.assertEqual(err_py.stderr.strip(), err_rs.stderr.strip())

    def test_python_and_native_rust_equivalence_for_goal_brief_and_fallback(self):
        import goal_brief

        rust_bin = goal_brief._ensure_rust_binary(force=True)
        self.assertIsNotNone(rust_bin)

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "proj"
            logs = root / "docs" / "session-logs"
            logs.mkdir(parents=True)
            (root / "docs" / "ACTIVE.md").write_text(
                "Header preamble\n## Current goal\nCheck every #[test] — no false green 🚀.\n\n"
                "## Active items\n- [ ] Audit shim\n",
                encoding="utf-8",
            )
            (logs / "2026-12-07.md").write_text(
                "# Old\n## Old entry\n### Open threads\n- Should not show\n",
                encoding="utf-8",
            )
            (logs / "2026-12-08.md").write_text(
                "# Day 8\n## Session 1\n### Open threads\n-\n--\n* None.\n## Session 2\n### Open threads\n- Keep item A\n",
                encoding="utf-8",
            )
            (logs / "2026-12-09.md").write_text(
                "# Day 9\n## Daily work\n### What was done\n- Stuff\n### Open threads\n- Daily thread B\n",
                encoding="utf-8",
            )
            (logs / "2026-12-09-topic.md").write_text(
                "# Topic\n## Topic entry\n### Open threads\n- Topic thread C\n",
                encoding="utf-8",
            )

            py_env = {**os.environ, "ECBENCH_TOOLS_NO_RUST": "1", "CLAUDE_PROJECT_DIR": str(root)}
            rs_env = {
                **{k: v for k, v in os.environ.items() if k != "ECBENCH_TOOLS_NO_RUST"},
                "CLAUDE_PROJECT_DIR": str(root),
            }

            for flag_list in [
                [],
                ["--entries", "2"],
                ["--max-lines", "8"],
                ["--hook-json"],
                ["--entries=1", "--max-lines=6", "--hook-json"],
            ]:
                py_out = subprocess.run(
                    [sys.executable, str(GOAL_SCRIPT), *flag_list],
                    check=True,
                    capture_output=True,
                    text=True,
                    env=py_env,
                ).stdout
                shim_out = subprocess.run(
                    [sys.executable, str(GOAL_SCRIPT), *flag_list],
                    check=True,
                    capture_output=True,
                    text=True,
                    env=rs_env,
                ).stdout
                rs_out = subprocess.run(
                    [rust_bin, "goal-brief", *flag_list],
                    check=True,
                    capture_output=True,
                    text=True,
                    env=rs_env,
                ).stdout
                self.assertEqual(py_out, rs_out, f"mismatch for flags {flag_list}")
                self.assertEqual(py_out, shim_out, f"shim mismatch for flags {flag_list}")

            # Verify fallback when rustc is absent and cache dir is empty
            empty_cache = Path(tmp) / "empty-cache"
            no_rustc_env = {
                **rs_env,
                "ECBENCH_TOOLS_CACHE_DIR": str(empty_cache),
                "PATH": "/nonexistent-dir",
            }
            fallback_out = subprocess.run(
                [sys.executable, str(GOAL_SCRIPT), "--hook-json"],
                check=True,
                capture_output=True,
                text=True,
                env=no_rustc_env,
            ).stdout
            expected_out = subprocess.run(
                [sys.executable, str(GOAL_SCRIPT), "--hook-json"],
                check=True,
                capture_output=True,
                text=True,
                env=py_env,
            ).stdout
            self.assertEqual(fallback_out, expected_out)

    def test_rust_crate_unit_tests(self):
        import shutil

        self.assertIsNotNone(shutil.which("cargo"), "cargo toolchain must be available")
        manifest = Path(__file__).with_name("ecbench_tools_rs") / "Cargo.toml"
        with tempfile.TemporaryDirectory() as target_tmp:
            env = {
                **os.environ,
                "CARGO_TARGET_DIR": target_tmp,
                "CARGO_PROFILE_TEST_DEBUG": "0",
                "CARGO_INCREMENTAL": "0",
            }
            res = subprocess.run(
                ["cargo", "test", "--locked", "--release", "--manifest-path", str(manifest)],
                capture_output=True,
                text=True,
                env=env,
            )
            self.assertEqual(res.returncode, 0, res.stderr + "\n" + res.stdout)
            self.assertIn("4 passed; 0 failed", res.stdout)


if __name__ == "__main__":
    unittest.main()
