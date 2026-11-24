#!/usr/bin/env python
"""Same as the installed command ``nanodesi-noise-methods``; see ``nanodesi-noise-methods --help``."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from nanodesi_corems.cli.noise_methods import main  # noqa: E402

if __name__ == "__main__":
    sys.exit(main())
