"""Load the .NET runtime CoreMS needs to read Thermo RAW files.

On macOS/Linux the Thermo RawFileReader assemblies run under mono (the .NET 8
"coreclr" build cannot open RAW files on macOS because it needs named memory
maps).  Call :func:`init_thermo_runtime` once, before importing
``corems.mass_spectra.input.rawFileReader``.
"""

from __future__ import annotations

import importlib.util
import os
import sys
from pathlib import Path

_MONO_CANDIDATES = (
    "/opt/homebrew/opt/mono/lib/libmonosgen-2.0.dylib",
    "/usr/local/opt/mono/lib/libmonosgen-2.0.dylib",
    "/Library/Frameworks/Mono.framework/Versions/Current/lib/libmonosgen-2.0.dylib",
    "/usr/lib/libmonosgen-2.0.so.1",
    "/usr/lib/x86_64-linux-gnu/libmonosgen-2.0.so.1",
)

_initialised = False


def find_mono(mono_lib: str | None = None) -> str:
    """Path of the mono runtime library, or raise with install advice."""
    lib = mono_lib or os.environ.get("MONO_LIB") or next(
        (p for p in _MONO_CANDIDATES if Path(p).exists()), None
    )
    if lib is None or not Path(lib).exists():
        raise RuntimeError(
            "mono was not found. Install it (macOS: `brew install mono`) or set "
            "paths.mono_lib in the config / the MONO_LIB environment variable."
        )
    return lib


def init_thermo_runtime(mono_lib: str | None = None) -> None:
    global _initialised
    if _initialised:
        return

    # CoreMS ships two sets of Thermo DLLs: ext_lib/ (.NET Framework 4.7.1, for
    # mono) and ext_lib/dotnet/ (.NET 8).  Put the mono-compatible set first.
    corems_root = Path(importlib.util.find_spec("corems").origin).parent.parent
    sys.path.insert(0, str(corems_root / "ext_lib"))

    if sys.platform != "win32":
        from clr_loader import get_mono
        from pythonnet import set_runtime

        set_runtime(get_mono(libmono=find_mono(mono_lib)))
    _initialised = True
