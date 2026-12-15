#!/usr/bin/env python3
"""Generate or check counting_topologies-22/SHA256SUMS using Python 3.

Run from the directory containing the clean release folder:
    python generate_sha256.py counting_topologies-22 --write
    python generate_sha256.py counting_topologies-22 --check

The working tree is read directly. New files, including this script if placed
inside the release folder, are included even before they are added to Git.
"""

import argparse
import hashlib
from pathlib import Path
from tempfile import TemporaryDirectory


# Keep these exclusions in sync with the T(22) project's .gitignore.
ROOT_SKIP = {".lake", ".vscode", ".idea", "rebuilt", "shapes.in",
             "count_wheel", "count_wheel.exe", "W22.raw.tsv", "SHA256SUMS"}
SKIP = {".git", "__pycache__", ".DS_Store", "Thumbs.db"}
SUFFIXES = (".olean", ".ilean", ".olean.private", ".olean.server", ".trace", ".pyc")


def files(root, folder):
    for path in folder.iterdir():
        if folder == root and path.name in ROOT_SKIP:
            continue
        if path.name in SKIP or path.name.endswith(SUFFIXES):
            continue
        name = path.relative_to(root).as_posix()
        if path.is_symlink() or (hasattr(path, "is_junction") and path.is_junction()):
            raise ValueError(f"Unexpected link in release folder: {name!r}")
        if path.is_dir():
            yield from files(root, path)
        elif path.is_file() and not any(c in name for c in "\r\n\\"):
            yield name
        else:
            raise ValueError(f"Unsupported file: {name!r}")


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as source:
        for block in iter(lambda: source.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("folder", type=Path, nargs="?", default=Path("."))
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--write", action="store_true", help="Create or replace SHA256SUMS")
    mode.add_argument("--check", action="store_true", help="Check without writing (default)")
    args = parser.parse_args()
    root = args.folder.resolve()
    if not all((root / name).is_file() for name in ("lakefile.toml", "T22.lean")):
        parser.error(f"Expected the counting_topologies-22 project folder, got {root}")

    target = root / "SHA256SUMS"
    names = sorted(files(root, root), key=lambda s: (s.casefold(), s))
    content = "".join(f"{digest(root / name)}  {name}\n" for name in names).encode("utf-8")
    if not args.write:
        if not target.is_file() or target.read_bytes() != content:
            parser.exit(1, f"Missing or out of date: {target}\n")
        print(f"OK: {len(names)} files match {target}")
        return

    # Replace only after all files have been hashed and the new list has been written.
    with TemporaryDirectory(dir=root) as tmp:
        temp = Path(tmp) / target.name
        temp.write_bytes(content)
        temp.replace(target)
    print(f"Wrote {len(names)} entries to {target}")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError) as error:
        raise SystemExit(str(error))
