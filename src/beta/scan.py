"""Known-motif scanning with BETA's ``misp`` algorithm, run in-process by the C extension
:mod:`beta._misp` (``misp/misp_core.c``), multi-threaded over motifs.

Output equals what the original read from ``misp <fa> cistrome.db 0.001 all <prefix>``: for each
motif (database order, last record excluded as in misp) the "%.2f" max hit score minus the
threshold for every sequence at least as long as the motif (0 when there is no hit).
"""
from __future__ import annotations

from typing import Dict, List, Sequence

import numpy as np

from . import _misp


def read_fasta_for_misp(path: str) -> List[bytes]:
    """Sequences of a FASTA file as kseq (used by misp) reads them: printable characters only."""
    seqs: List[bytes] = []
    cur: List[bytes] = []
    started = False
    keep = bytes(range(33, 127))
    with open(path, 'rb') as fh:
        for line in fh:
            if line.startswith(b'>'):
                if started:
                    seqs.append(b''.join(cur))
                cur, started = [], True
            elif started:
                cur.append(line.translate(None, bytes(set(range(256)) - set(keep))))
    if started:
        seqs.append(b''.join(cur))
    return seqs


def scan_sequences(seqs: Sequence[bytes], db: str, pvalue: float = 0.001, threads: int = 1) -> Dict[str, np.ndarray]:
    """motif ID -> scores (float64 array, one per sequence long enough for the motif)."""
    names, counts, values, _pcg = _misp.scan(db, list(seqs), pvalue, threads)
    counts = np.frombuffer(counts, dtype=np.int32)
    vals = np.frombuffer(values, dtype=np.float64).reshape(len(names), len(seqs)) if len(seqs) else \
        np.zeros((len(names), 0))
    return {name.strip(): vals[m, :counts[m]] for m, name in enumerate(names)}
