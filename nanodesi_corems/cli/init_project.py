#!/usr/bin/env python
"""Set up the current folder (or the one given) as a project folder.

    nanodesi-init                # here
    nanodesi-init ~/data/run7    # somewhere else

Copies the default config.toml and creates raw/. Existing files are left alone.
The bundled reference mass list is found automatically, so it is not copied.
"""

from __future__ import annotations

import argparse
import shutil
from pathlib import Path

from nanodesi_corems.config import REPO_ROOT


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("folder", nargs="?", type=Path, default=Path.cwd())
    args = parser.parse_args()

    folder = args.folder.expanduser().resolve()
    template = REPO_ROOT / "config.toml"
    target = folder / "config.toml"
    if not template.exists():
        parser.error(f"{template} not found; copy a config.toml into {folder} by hand")
    (folder / "raw").mkdir(parents=True, exist_ok=True)
    if target.exists():
        print(f"kept     {target} (already there)")
    else:
        shutil.copyfile(template, target)
        print(f"created  {target}")
    print(f"ready    put RAW files in {folder / 'raw'}, then run nanodesi-batch from {folder}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
