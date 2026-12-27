#!/usr/bin/env python3
"""Build or verify SHA-256 manifest.json for PC-1993 repository.

License: Apache-2.0 (Copyright 2026 Xiao Huang / xiaohuang-6)
Refuses python3 -O so runtime assertions remain active.
"""
if not __debug__:
    raise RuntimeError("Refusing to run under python3 -O; assertions must remain active.")

import hashlib
import json
import pathlib
import sys

EXCLUDE_NAMES = {"manifest.json", "check_output.txt"}
EXCLUDE_SUFFIXES = {".pyc", ".pyo"}
EXCLUDE_BINARIES = {"src/top_mass_crosscheck"}


def collect_files(repo_root: pathlib.Path) -> dict:
    entries = {}
    for p in sorted(repo_root.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(repo_root).as_posix()
        parts = p.relative_to(repo_root).parts
        if ".git" in parts or "__pycache__" in parts:
            continue
        if rel in EXCLUDE_NAMES or rel in EXCLUDE_BINARIES:
            continue
        if p.suffix in EXCLUDE_SUFFIXES:
            continue
        raw = p.read_bytes()
        entries[rel] = {
            "bytes": len(raw),
            "sha256": hashlib.sha256(raw).hexdigest(),
        }
    return entries


def main() -> None:
    repo_root = pathlib.Path(__file__).resolve().parent.parent
    manifest_path = repo_root / "manifest.json"
    entries = collect_files(repo_root)

    if "--verify" in sys.argv:
        if not manifest_path.exists():
            raise FileNotFoundError("manifest.json missing")
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        recorded = manifest["files"]
        if set(recorded.keys()) != set(entries.keys()):
            missing = sorted(set(entries.keys()) - set(recorded.keys()))
            extra = sorted(set(recorded.keys()) - set(entries.keys()))
            raise AssertionError(f"Manifest file-set mismatch: missing={missing} extra={extra}")
        for rel, meta in entries.items():
            if recorded[rel] != meta:
                raise AssertionError(f"Manifest SHA-256/size mismatch on {rel}")
        if manifest.get("file_count") != len(entries):
            raise AssertionError("Manifest file_count mismatch")
        print(f"MANIFEST_OK={len(entries)}/{len(entries)}")
    else:
        payload = {
            "problem": "PC-001993",
            "file_count": len(entries),
            "files": entries,
        }
        manifest_path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        print(f"WROTE manifest.json files={len(entries)}")


if __name__ == "__main__":
    main()
