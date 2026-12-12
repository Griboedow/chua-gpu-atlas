"""Record the tracked atlas files or verify an existing checkout, including ZIPs."""

import argparse
import hashlib
import json
import subprocess
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "results/chua-layer-atlas/manifest.json"
TEXT = {
    ".py", ".cl", ".txt", ".md", ".json", ".html", ".csv", ".js", ".cjs", ".svg",
    ".lean", ".toml", ".yml", ".ps1", ".log", ".cff", ".cpp", ".h", ".sh",
}


def digest(path):
    raw = path.read_bytes()
    if path.suffix in TEXT or path.name == "lean-toolchain":
        raw = raw.replace(b"\r\n", b"\n")
    return hashlib.sha256(raw).hexdigest()


def tracked():
    # The index selects the files. Hash their contents on disk. Untracked
    # solver output, local caches and release archives are never included.
    paths = subprocess.check_output(["git", "ls-files", "-z"], cwd=ROOT)
    return set(paths.decode().split("\0")) - {"", MANIFEST.relative_to(ROOT).as_posix()}


def check():
    known = json.loads(MANIFEST.read_text(encoding="utf-8"))["sha256"]
    errors = []
    if (ROOT / ".git").exists():
        paths = tracked()
        for name in sorted(paths - known.keys()):
            errors.append(f"Missing from manifest: {name}")
        for name in sorted(known.keys() - paths):
            errors.append(f"No longer tracked: {name}")
    for name, expected in known.items():
        path = ROOT / name
        if not path.is_file() or digest(path) != expected:
            errors.append(f"Checksum mismatch: {name}")
    if errors:
        raise SystemExit("\n".join(errors))
    print("Verified", len(known), "tracked files")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Verify without writing files")
    if parser.parse_args().check:
        check()
        return

    head = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True)
    data = {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "base_commit": head.strip(),
        "sha256": {name: digest(ROOT / name) for name in sorted(tracked())},
        "text_hash_normalization": (
            "CRLF is converted to LF for " + ", ".join(sorted(TEXT))
            + " and lean-toolchain. All other files are hashed as bytes."
        ),
        "scope": (
            "All tracked files except this manifest. Historical checksums in study "
            "records refer to the revision that produced them."
        ),
    }
    MANIFEST.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8", newline="\n")
    print("Hashed", len(data["sha256"]), "files")


if __name__ == "__main__":
    main()
