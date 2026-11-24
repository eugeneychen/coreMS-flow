#!/usr/bin/env python
"""Same as the installed command ``nanodesi-batch``; see ``nanodesi-batch --help``."""

import sys

from nanodesi_corems.cli.batch import main

if __name__ == "__main__":
    sys.exit(main())
