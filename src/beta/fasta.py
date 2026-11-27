"""Region sequence extraction: original ``BETA/fastafrombed.py`` (bug-compatible).

The original indexed the genome FASTA by reading it line by line (once per extracted BED file,
nine times per ``beta plus`` run) and computed seek offsets from that index. Two bugs are kept
because they change which sequence is extracted (see BUGS.md):

* the line width used for the offset includes the newline (``start // 51`` for 50-bp lines
  instead of ``start // 50``), shifting regions by ``start/2550`` bp downstream;
* widths are derived from the *name-sorted* chromosome order, not the file order.

Here the index is built once with a fast byte scan and reused for all regions.
"""
from __future__ import annotations

import mmap
import os
from dataclasses import dataclass
from typing import Dict, Iterable, List, Optional, Tuple


@dataclass
class _Entry:
    header: bytes      # e.g. b'>chr1\n'
    linum: int         # 1-based line number of the header line
    seq_start: int     # byte offset just after the header line
    width: int = 0     # the original's (buggy) "line width"


class GenomeIndex:
    """Index of a FASTA file equivalent to ``fastafrombed.get_length``."""

    def __init__(self, path: str):
        self.path = path
        self._fh = open(path, 'rb')
        size = os.fstat(self._fh.fileno()).st_size
        self._mm = mmap.mmap(self._fh.fileno(), 0, access=mmap.ACCESS_READ) if size else None
        self.entries: Dict[str, _Entry] = {}
        self._build(size)

    def _build(self, size: int) -> None:
        mm = self._mm
        found: List[_Entry] = []
        if mm is not None:
            pos = 0
            lines_before = 0  # number of complete lines before `pos`
            while True:
                if pos == 0 and mm[:1] == b'>':
                    h = 0
                else:
                    h = mm.find(b'\n>', pos)
                    if h < 0:
                        break
                    h += 1
                lines_before += mm[pos:h].count(b'\n')
                eol = mm.find(b'\n', h)
                end = size if eol < 0 else eol + 1
                found.append(_Entry(mm[h:end], lines_before + 1, end))
                lines_before += 1 if eol >= 0 else 0
                pos = end
                if end >= size:
                    break
            total_lines = lines_before + mm[pos:size].count(b'\n') + (1 if size and mm[size - 1:size] != b'\n' else 0)
        else:
            total_lines = 0
        # py2 dict keyed by header line: a repeated header keeps the last position
        by_header: Dict[bytes, _Entry] = {}
        for e in found:
            by_header[e.header] = e
        b = sorted(by_header.values(), key=lambda e: e.header)
        for i in range(len(b) - 1):
            totalline = b[i + 1].linum - b[i].linum - 1
            totalbase = b[i + 1].seq_start - b[i].seq_start - len(b[i].header)
            b[i].width = totalbase // totalline
        if b:
            b[-1].width = (size - b[-1].seq_start) // (total_lines - b[-1].linum)
        self.entries = {e.header[1:].rstrip(b'\n').decode('latin-1'): e for e in b}
        self._size = size

    def fetch(self, chrom: str, start: int, end: int) -> str:
        """``fastafrombed.seeker``: the (shifted) sequence for [start, end) or '' if chrom unknown."""
        e = self.entries.get(chrom)
        if e is None or self._mm is None:
            return ''
        region = end - start
        st = e.seq_start + start + start // e.width
        if st < 0:
            raise ValueError("negative file offset for %s:%d-%d (the original crashed here)" % (chrom, start, end))
        n = region * 2
        if n <= 0:
            return ''
        raw = self._mm[st:st + n]
        return raw.replace(b'\n', b'')[0:region].decode('latin-1')

    def close(self) -> None:
        if self._mm is not None:
            self._mm.close()
        self._fh.close()


def write_regions_fasta(index: GenomeIndex, regions: Iterable[Tuple[str, int, int]], out_path: str) -> int:
    """``runfastafrombed``: write '>chrom:start-end' records; empty sequences are skipped."""
    n = 0
    with open(out_path, 'w') as out:
        for chrom, start, end in regions:
            seq = index.fetch(chrom, start, end)
            if seq != '':
                out.write('>%s:%s-%s\n' % (chrom, start, end))
                out.write(seq + '\n')
                n += 1
    return n


def three_regions(peaks: Iterable[tuple]) -> Dict[str, List[Tuple[str, int, int]]]:
    """Middle (-100, +100), left (-300, -101) and right (+101, +300) windows around peak centres
    (the original's ``select_peak.bed`` + awk)."""
    mid, left, right = [], [], []
    for p in peaks:
        c = (int(p[1]) + int(p[2])) // 2
        mid.append((p[0], c - 100, c + 1 + 99))
        left.append((p[0], c - 300, c - 101))
        right.append((p[0], c + 1 + 100, c + 1 + 299))
    return {'middle': mid, 'left': left, 'right': right}
