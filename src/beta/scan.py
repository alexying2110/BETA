"""Known-motif scanning with ``misp`` (the original C scanner, vendored in ``beta/misp``)."""
from __future__ import annotations

import os
import shutil
import subprocess

_HERE = os.path.dirname(os.path.abspath(__file__))


def _misp_binary() -> str:
    exe = os.environ.get('BETA_MISP') or shutil.which('misp')
    if not exe:
        raise RuntimeError("misp not found (set BETA_MISP)")
    return exe


def scan_fasta(fasta: str, db: str, pvalue: float, out_path: str, threads: int = 1) -> None:
    """Run ``misp <fasta> <db> <p> all <prefix>`` and leave its output at ``out_path``."""
    prefix = out_path[:-len('_all')] if out_path.endswith('_all') else out_path
    subprocess.run([_misp_binary(), fasta, db, str(pvalue), 'all', prefix], check=True,
                   stdout=subprocess.DEVNULL)
