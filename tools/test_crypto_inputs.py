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

    def test_nested_path_crate_owns_its_manifest_dir_embed(self):
        # `crates/helper` is discovered before `crates/helper/inner`, so a
        # first-match prefix scan attributes the inner crate's
        # CARGO_MANIFEST_DIR embed to the outer crate.
        with tempfile.TemporaryDirectory() as tmp:
            repo = Path(tmp)
            files = {
                "Cargo.toml": '[package]\nname = "root"\nversion = "0.1.0"\n'
                '[dependencies]\nhelper = { path = "crates/helper" }\n',
                "src/lib.rs": "pub mod nothing;\n",
                "crates/helper/Cargo.toml": '[package]\nname = "helper"\n'
                'version = "0.1.0"\n[dependencies]\n'
                'inner = { path = "inner" }\n',
                "crates/helper/src/lib.rs": "pub const A: u8 = 1;\n",
                "crates/helper/inner/Cargo.toml": '[package]\nname = "inner"\n'
                'version = "0.1.0"\n',
                "crates/helper/inner/src/lib.rs": 'const DATA: &str = include_str!('
                'concat!(env!("CARGO_MANIFEST_DIR"), "/data/inner.txt"));\n',
                "crates/helper/inner/data/inner.txt": "inner data\n",
                "crates/helper/data/inner.txt": "outer data\n",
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
            self.assertIn("/crates/helper/inner/data/inner.txt", patterns)
            self.assertNotIn("/crates/helper/data/inner.txt", patterns)


if __name__ == "__main__":
    unittest.main()
