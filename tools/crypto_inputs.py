#!/usr/bin/env python3
"""Print the sparse-checkout patterns the pinned crypto crate needs to build.

Usage: crypto_inputs.py DEPS_CRYPTO_DIR

The crate is a path dependency, so Cargo needs every path crate it names
(followed through each crate's own manifest), Rust sources referenced by
#[path] or include!, and files embedded with include_str!/include_bytes!.
These are read from the checked-out source, so the list follows the pin
instead of going stale. Paths come from the source tree of `HEAD`; nothing
is executed.

Dispatches to the zero-dependency native Rust implementation in
`tools/ecbench_tools_rs` (cached under `~/.cache/isogeny-labs/ecbench-tools/`),
with automatic fallback to the Python implementation when `rustc` is
unavailable or `ECBENCH_TOOLS_NO_RUST=1` is set.
"""

import os
import sys


def _ensure_rust_binary(force=False):
    if not force and os.environ.get("ECBENCH_TOOLS_NO_RUST") == "1":
        return None
    import hashlib

    src_dir = os.path.join(
        os.path.dirname(os.path.realpath(__file__)), "ecbench_tools_rs", "src"
    )
    lib_rs = os.path.join(src_dir, "lib.rs")
    main_rs = os.path.join(src_dir, "main.rs")
    try:
        with open(lib_rs, "rb") as f1, open(main_rs, "rb") as f2:
            h = hashlib.sha256()
            h.update(f1.read())
            h.update(b"\0")
            h.update(f2.read())
            h.update(b"\0")
            mach = os.uname().machine if hasattr(os, "uname") else ""
            h.update(f"{sys.platform}:{mach}".encode("utf-8"))
            digest = h.hexdigest()[:16]
    except OSError:
        return None
    cache_dir = os.environ.get("ECBENCH_TOOLS_CACHE_DIR") or os.path.join(
        os.path.expanduser("~"), ".cache", "isogeny-labs", "ecbench-tools"
    )
    bin_path = os.path.join(cache_dir, f"ecbench_tools_rs-{digest}")
    if os.path.isfile(bin_path) and os.access(bin_path, os.X_OK):
        return bin_path
    import subprocess

    tmp_path = f"{bin_path}.tmp.{os.getpid()}"
    try:
        os.makedirs(cache_dir, exist_ok=True)
        res = subprocess.run(
            [
                "rustc",
                "--edition",
                "2021",
                "-C",
                "opt-level=3",
                "-C",
                "strip=symbols",
                "--cfg",
                "rustc_direct",
                main_rs,
                "-o",
                tmp_path,
            ],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
        if res.returncode != 0:
            try:
                os.unlink(tmp_path)
            except OSError:
                pass
            return None
        os.chmod(tmp_path, 0o755)
        os.replace(tmp_path, bin_path)
        return bin_path
    except OSError:
        try:
            os.unlink(tmp_path)
        except OSError:
            pass
        return None


def _try_exec_rust():
    bin_path = _ensure_rust_binary()
    if not bin_path:
        return
    try:
        os.execv(bin_path, [bin_path, "crypto-inputs", *sys.argv[1:]])
    except OSError:
        return


if __name__ == "__main__":
    _try_exec_rust()

import re
import subprocess
from collections import deque

PATH_DEP = re.compile(r'=\s*\{[^}\n]*\bpath\s*=\s*"([^"\n]+)"')
EMBED = re.compile(r'include_(?:str|bytes)!\(\s*"([^"\n]+)"')
EMBED_ROOT = re.compile(
    r'include_(?:str|bytes)!\(\s*concat!\(\s*env!\("CARGO_MANIFEST_DIR"\),\s*"([^"\n]+)"'
)
PATH_SOURCE = re.compile(r'#\[\s*path\s*=\s*"([^"\n]+)"\s*\]')
INCLUDE_SOURCE = re.compile(r'\binclude!\(\s*"([^"\n]+)"\s*\)')


def git(repo, *args):
    return subprocess.run(
        ["git", "-C", repo, *args], check=True, capture_output=True, text=True
    ).stdout


class BatchGitReader:
    """Read many HEAD:<path> blobs through one persistent `git cat-file --batch` pipe."""

    def __init__(self, repo: str):
        self._proc = subprocess.Popen(
            ["git", "-C", repo, "cat-file", "--batch"],
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
        )

    def show(self, path: str):
        assert self._proc.stdin is not None and self._proc.stdout is not None
        self._proc.stdin.write(f"HEAD:{path}\n".encode("utf-8"))
        self._proc.stdin.flush()
        header = self._proc.stdout.readline().decode("utf-8", errors="replace").rstrip("\n")
        if not header or header.endswith(" missing"):
            return None
        parts = header.rsplit(" ", 2)
        if len(parts) != 3:
            return None
        size = int(parts[2])
        data = self._proc.stdout.read(size)
        self._proc.stdout.read(1)  # trailing LF emitted by cat-file --batch
        return data.decode("utf-8", errors="replace")

    def close(self):
        if self._proc.stdin is not None:
            try:
                self._proc.stdin.close()
            except BrokenPipeError:
                pass
        if self._proc.stdout is not None:
            self._proc.stdout.close()
        self._proc.wait()

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc, tb):
        self.close()


def norm(path: str) -> str:
    parts: list[str] = []
    for part in path.split("/"):
        if not part or part == ".":
            continue
        if part == "..":
            if not parts:
                raise SystemExit(f"path escapes the crypto checkout: {path}")
            parts.pop()
        else:
            parts.append(part)
    return "/".join(parts)


def parent_dir(path: str) -> str:
    idx = path.rfind("/")
    return path[:idx] if idx >= 0 else "."


def owner_crate(path: str, crates_by_dir: dict[str, str]) -> str:
    idx = path.rfind("/")
    while idx > 0:
        prefix = path[:idx]
        hit = crates_by_dir.get(prefix)
        if hit is not None:
            return hit
        idx = path.rfind("/", 0, idx)
    return ""


def main():
    repo = sys.argv[1]
    tracked_lines = git(repo, "ls-tree", "-r", "--name-only", "HEAD").splitlines()
    tracked = set(tracked_lines)

    with BatchGitReader(repo) as reader:
        crates: list[str] = []
        crates_seen: set[str] = set()
        crate_queue = deque(["."])
        while crate_queue:
            crate = crate_queue.popleft()
            manifest = reader.show("Cargo.toml" if crate == "." else f"{crate}/Cargo.toml")
            if not manifest or "path" not in manifest:
                continue
            for rel in PATH_DEP.findall(manifest):
                dep = norm(f"{crate}/{rel}")
                if dep not in crates_seen:
                    crates_seen.add(dep)
                    crates.append(dep)
                    crate_queue.append(dep)

        patterns = []
        crates_by_dir: dict[str, str] = {}
        for crate in crates:
            patterns += [
                f"/{crate}/Cargo.toml",
                f"/{crate}/Cargo.lock",
                f"/{crate}/build.rs",
                f"/{crate}/src/",
            ]
            # Preserve first-seen crate match semantics when nested crates exist.
            crates_by_dir.setdefault(crate, crate)

        roots_tuple = ("src/",) + tuple(f"{crate}/src/" for crate in crates)
        rs_files = sorted(
            f for f in tracked_lines if f.endswith(".rs") and f.startswith(roots_tuple)
        )

        inputs: set[str] = set()
        queue = deque((file, owner_crate(file, crates_by_dir)) for file in rs_files)
        seen: set[tuple[str, str]] = set()
        while queue:
            file, crate = queue.popleft()
            key = (file, crate)
            if key in seen:
                continue
            seen.add(key)
            text = reader.show(file)
            if not text:
                continue
            has_path = "path" in text
            has_include = "include" in text
            if not has_path and not has_include:
                continue
            pdir = parent_dir(file)
            rels = []
            if has_path:
                rels.extend(PATH_SOURCE.findall(text))
            if has_include:
                rels.extend(INCLUDE_SOURCE.findall(text))
            for rel in rels:
                source = norm(f"{pdir}/{rel}")
                if source in tracked:
                    inputs.add(source)
                    if source.endswith(".rs"):
                        queue.append((source, crate))
            if has_include and "include_" in text:
                for rel in EMBED.findall(text):
                    inputs.add(norm(f"{pdir}/{rel}"))
                if "CARGO_MANIFEST_DIR" in text:
                    for rel in EMBED_ROOT.findall(text):
                        stripped = rel.lstrip("/")
                        inputs.add(norm(f"{crate}/{stripped}" if crate else stripped))

    patterns += [f"/{p}" for p in sorted(inputs) if p in tracked and not p.startswith("src/")]
    print("\n".join(patterns))


if __name__ == "__main__":
    main()
