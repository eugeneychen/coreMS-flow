#!/usr/bin/env python
"""Same as the installed command ``nanodesi-compare-samples``; see ``nanodesi-compare-samples --help``."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from nanodesi_corems.cli.compare_samples import main  # noqa: E402

if __name__ == "__main__":
    sys.exit(main())
