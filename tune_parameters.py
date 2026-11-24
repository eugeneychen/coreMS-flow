#!/usr/bin/env python
"""Same as the installed command ``nanodesi-tune``; see ``nanodesi-tune --help``."""

import sys

from nanodesi_corems.cli.tune import main

if __name__ == "__main__":
    sys.exit(main())
