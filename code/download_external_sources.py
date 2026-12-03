#!/usr/bin/env python3
"""List or download the external source files needed by GIPCA and BIDIFAC.

These two methods are not installable packages, so their R source files are fetched from fixed
GitHub commits listed in config/external_sources.json. Without --download, the sources are only
listed. With --download, each file is saved under external_sources/ (ignored by Git) after its
SHA-256 checksum has been verified.
"""

from pathlib import Path
import argparse
import hashlib
import json
import urllib.request

ROOT = Path(__file__).resolve().parents[1]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--download", action="store_true",
        help="Retrieve the pinned public source files for local use"
    )
    a = p.parse_args()

    # Without --download, only print what would be fetched
    entries = json.loads((ROOT / "config/external_sources.json").read_text())
    if not a.download:
        for e in entries:
            print(e["method"], e["url"], e["sha256"])
        return
    # Download each file, verify its checksum, and never overwrite a different local copy
    for e in entries:
        data = urllib.request.urlopen(e["url"], timeout=60).read()
        if hashlib.sha256(data).hexdigest() != e["sha256"]:
            raise ValueError("Source checksum mismatch: " + e["file"])
        dest = ROOT / e["file"]
        dest.parent.mkdir(parents=True, exist_ok=True)
        if dest.exists() and dest.read_bytes() != data:
            raise ValueError("Refusing to replace a different local source: " + e["file"])
        dest.write_bytes(data)
        print("Verified", e["file"])


if __name__ == "__main__":
    main()
