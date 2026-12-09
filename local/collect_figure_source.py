#!/usr/bin/env python3
"""Copy the final-page source files for one figure into a clean deposit directory."""
import argparse
import os
from pathlib import Path
import shutil
import tempfile


def collect(destination, sources):
    destination = Path(destination)
    sources = [Path(source) for source in sources]
    names = [source.name for source in sources]
    if len(names) != len(set(names)):
        raise ValueError(f"Duplicate figure-source filename for {destination}")
    missing = [str(source) for source in sources if not source.is_file()]
    if missing:
        raise FileNotFoundError(f"Missing figure-source files: {', '.join(missing)}")
    if destination.exists():
        unexpected = sorted(p.name for p in destination.iterdir() if p.name not in names)
        if unexpected:
            raise ValueError(f"Unexpected files in {destination}: {', '.join(unexpected)}")
    for name in names:
        if (destination / name).is_symlink():
            raise ValueError(f"Refusing to overwrite symlink: {destination / name}")
    destination.mkdir(parents=True, exist_ok=True)
    for source in sources:
        with tempfile.NamedTemporaryFile(dir=destination, prefix=".figure-source-", delete=False) as temp:
            temporary = Path(temp.name)
        try:
            shutil.copy2(source, temporary)
            os.replace(temporary, destination / source.name)
        finally:
            temporary.unlink(missing_ok=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--destination", required=True)
    parser.add_argument("sources", nargs="+")
    args = parser.parse_args()
    collect(args.destination, args.sources)
