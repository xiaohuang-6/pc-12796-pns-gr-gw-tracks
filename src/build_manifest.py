#!/usr/bin/env python3
"""
SHA-256 manifest builder/verifier and strict repository hygiene/leak gate.
Refuses forbidden extensions (.pdf, .tex, .pyc, .pyo, .o, .so) and local path leaks.
"""
import argparse
import hashlib
import json
import os
import pathlib
import re

if not __debug__ or (os.environ.get("PYTHONOPTIMIZE", "0") not in ("", "0")):
    __import__("sys").stderr.write("ERROR: Python optimization (-O / PYTHONOPTIMIZE) is refused.\n")
    raise SystemExit(2)

ROOT = pathlib.Path(__file__).resolve().parent.parent
FORBIDDEN_EXTS = {".pdf", ".tex", ".pyc", ".pyo", ".o", ".so", ".a", ".aux", ".bbl"}
SKIP_DIRS = {".git"}
SKIP_FILES = {"manifest.json", "src/pns_qnm_solver"}
LEAK_PATTERNS = [
    re.compile("/" + "pscr" + "atch/"),
    re.compile("/" + "glob" + "al/homes/"),
    re.compile("/" + "glob" + "al/cfs/"),
    re.compile("gh" + "p_[A-Za-z0-9]{20,}"),
    re.compile("github_" + "pat_[A-Za-z0-9_]{20,}"),
    re.compile("AK" + "IA[0-9A-Z]{16}"),
]


def scan_files():
    items = []
    for dirpath, dirnames, filenames in os.walk(ROOT):
        dirnames[:] = sorted(d for d in dirnames if d not in SKIP_DIRS)
        for fn in sorted(filenames):
            p = pathlib.Path(dirpath) / fn
            rel = p.relative_to(ROOT).as_posix()
            if rel in SKIP_FILES:
                continue
            ext = p.suffix.lower()
            if ext in FORBIDDEN_EXTS:
                raise SystemExit(f"FORBIDDEN_FILE: {rel}")
            raw = p.read_bytes()
            # Scan text files for path/token leaks (ignore binary executables if any)
            if ext in {".py", ".sh", ".md", ".json", ".jsonl", ".cpp", ".h", ".txt", ".yml", ".yaml", ""}:
                txt = raw.decode("utf-8", errors="ignore")
                for pat in LEAK_PATTERNS:
                    if pat.search(txt):
                        raise SystemExit(f"LEAK_HIT ({pat.pattern}) in {rel}")
            items.append({
                "path": rel,
                "bytes": len(raw),
                "sha256": hashlib.sha256(raw).hexdigest(),
            })
    return items


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()
    items = scan_files()
    manifest = {
        "schema": "pc-manifest/1",
        "pc": "PC-12796",
        "n_files": len(items),
        "files": items,
    }
    target = ROOT / "manifest.json"
    rendered = json.dumps(manifest, indent=2) + "\n"
    if args.verify:
        assert target.exists(), "manifest.json missing"
        assert target.read_text() == rendered, "manifest.json SHA-256 mismatch!"
        print(f"MANIFEST_VERIFY_PASS=YES ({len(items)} files, LEAK_HITS=0)")
    else:
        target.write_text(rendered)
        print(f"WROTE manifest.json ({len(items)} files, LEAK_HITS=0)")


if __name__ == "__main__":
    main()
