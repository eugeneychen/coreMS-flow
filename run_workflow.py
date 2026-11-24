#!/usr/bin/env python
"""Same as the installed command ``nanodesi-run``; see ``nanodesi-run --help``."""

import sys

from nanodesi_corems.cli.workflow import main

if __name__ == "__main__":
    sys.exit(main())
