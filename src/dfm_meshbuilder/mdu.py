"""Minimal MDU editing: point a D-Flow FM model at a new net file (or change any key) keeping layout and comments."""
from __future__ import annotations

import re
from pathlib import Path


def set_mdu_value(mdu: str | Path, key: str, value, backup: bool = True) -> Path:
    """Set `key = value` in an .mdu file (first occurrence, case-insensitive, comment kept); error if absent."""
    mdu = Path(mdu)
    text = mdu.read_text(encoding="utf-8")
    pat = re.compile(rf"^(\s*{re.escape(key)}\s*=\s*)([^#\r\n]*?)(\s*(#.*)?)$", re.M | re.I)
    m = pat.search(text)
    if not m:
        raise KeyError(f"{key} not found in {mdu}")
    new = str(value).ljust(len(m.group(2))) if m.group(4) else str(value)   # keep the comment column
    text = text[:m.start(2)] + new + text[m.end(2):]
    if backup:
        mdu.with_suffix(mdu.suffix + ".bak").write_text(mdu.read_text(encoding="utf-8"), encoding="utf-8")
    mdu.write_text(text, encoding="utf-8", newline="\n")
    return mdu


def set_netfile(mdu: str | Path, net_file: str, backup: bool = True) -> Path:
    """Set [geometry] NetFile to the new *_net.nc (name relative to the MDU folder)."""
    return set_mdu_value(mdu, "NetFile", net_file, backup)
