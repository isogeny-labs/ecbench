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


if __name__ == "__main__":
    unittest.main()
