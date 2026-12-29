#!/usr/bin/env python3
"""Print the sparse-checkout patterns the pinned crypto crate needs to build.

Usage: crypto_inputs.py DEPS_CRYPTO_DIR

The crate is a path dependency, so Cargo needs every path crate it names
(followed through each crate's own manifest), Rust sources referenced by
#[path] or include!, and files embedded with include_str!/include_bytes!.
These are read from the checked-out source, so the list follows the pin
instead of going stale. Paths come from the source tree of `HEAD`; nothing
is executed.
"""

import re
import subprocess
import sys
from collections import deque
from pathlib import PurePosixPath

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


def show(repo, path):
    try:
        return git(repo, "show", f"HEAD:{path}")
    except subprocess.CalledProcessError:
        return None


def norm(path):
    parts = []
    for part in PurePosixPath(path).parts:
        if part == "..":
            if not parts:
                raise SystemExit(f"path escapes the crypto checkout: {path}")
            parts.pop()
        elif part != ".":
            parts.append(part)
    return "/".join(parts)


def main():
    repo = sys.argv[1]
    tracked = set(git(repo, "ls-tree", "-r", "--name-only", "HEAD").split("\n"))

    crates, queue = [], ["."]
    while queue:
        crate = queue.pop(0)
        manifest = show(repo, "Cargo.toml" if crate == "." else f"{crate}/Cargo.toml")
        for rel in PATH_DEP.findall(manifest or ""):
            dep = norm(f"{crate}/{rel}")
            if dep not in crates:
                crates.append(dep)
                queue.append(dep)

    patterns = []
    for crate in crates:
        patterns += [f"/{crate}/Cargo.toml", f"/{crate}/Cargo.lock", f"/{crate}/build.rs", f"/{crate}/src/"]

    roots = ["src/"] + [f"{crate}/src/" for crate in crates]
    inputs = set()
    queue = deque(
        # A file in a nested path crate matches both crates' prefixes; the
        # longest one owns it, and owns its CARGO_MANIFEST_DIR.
        (file, max((c for c in crates if file.startswith(f"{c}/")),
                   key=len, default=""))
        for file in sorted(tracked)
        if file.endswith(".rs") and any(file.startswith(r) for r in roots)
    )
    seen = set()
    while queue:
        file, crate = queue.popleft()
        if (file, crate) in seen:
            continue
        seen.add((file, crate))
        text = show(repo, file) or ""
        for rel in PATH_SOURCE.findall(text) + INCLUDE_SOURCE.findall(text):
            source = norm(f"{PurePosixPath(file).parent}/{rel}")
            if source in tracked:
                inputs.add(source)
                if source.endswith(".rs"):
                    queue.append((source, crate))
        for rel in EMBED.findall(text):
            inputs.add(norm(f"{PurePosixPath(file).parent}/{rel}"))
        for rel in EMBED_ROOT.findall(text):
            inputs.add(norm(f"{crate}/{rel.lstrip('/')}" if crate else rel.lstrip("/")))
    patterns += [f"/{p}" for p in sorted(inputs) if p in tracked and not p.startswith("src/")]
    print("\n".join(patterns))


if __name__ == "__main__":
    main()
