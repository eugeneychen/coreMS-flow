"""Command-line entry points, installed as ``nanodesi-*`` commands.

Every command reads ``config.toml`` from the current folder unless ``--config``
is given, so one installation serves any number of project folders.
"""

from __future__ import annotations

from pathlib import Path

from ..config import find_config, load_config


def load_and_report(path: Path | None = None, overrides: dict | None = None) -> dict:
    """Load the config and print which file it came from."""
    print(f"Config      {find_config(path)}", flush=True)
    return load_config(path, overrides)
