"""Progress messages. The original printed ``[HH:MM:SS] msg`` to stdout; we keep the format but
send it to stderr so stdout stays clean."""
from __future__ import annotations

import sys
import time

_quiet = False


def set_quiet(quiet: bool) -> None:
    global _quiet
    _quiet = quiet


def info(msg: str) -> None:
    if not _quiet:
        sys.stderr.write("[%s] %s\n" % (time.strftime('%H:%M:%S'), msg))
        sys.stderr.flush()


def warn(msg: str) -> None:
    sys.stderr.write("WARNING: %s\n" % msg)


def error(msg: str) -> None:
    sys.stderr.write("ERROR: %s\n" % msg)
