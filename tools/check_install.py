#!/usr/bin/env python
"""Same as the installed command ``nanodesi-check``; see ``nanodesi-check --help``."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from nanodesi_corems.cli.check_install import main  # noqa: E402

if __name__ == "__main__":
    sys.exit(main())
