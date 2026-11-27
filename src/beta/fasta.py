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

    CHUNK = 1 << 26  # 64 MiB reads keep memory flat (the genome is never mapped as a whole)

    def __init__(self, path: str):
        self.path = path
        self._fd = os.open(path, os.O_RDONLY)
        self._size = os.fstat(self._fd).st_size
        self.entries: Dict[str, _Entry] = {}
        found = self._from_fai()
        if found is None:
            found, total_lines = self._scan()
        else:
            found, total_lines = found
        self._finish(found, total_lines)

    def _header_line(self, h: int) -> bytes:
        """Bytes of the line starting at offset ``h`` (including its newline, if any)."""
        out = b''
        pos = h
        while True:
            block = os.pread(self._fd, 4096, pos)
            if not block:
                return out
            k = block.find(b'\n')
            if k >= 0:
                return out + block[:k + 1]
            out += block
            pos += len(block)

    def _from_fai(self):
        """Derive the same index from ``<fasta>.fai`` (samtools) when it exactly describes the file.

        Every record's header line is re-read and checked, and the records must tile the file, so
        an index that does not match byte-for-byte falls back to the full scan."""
        fai = self.path + '.fai'
        if not os.path.isfile(fai) or os.path.getmtime(fai) < os.path.getmtime(self.path):
            return None
        found: List[_Entry] = []
        pos = 0
        linum = 0
        try:
            with open(fai) as fh:
                for line in fh:
                    name, length, offset, linebases, linewidth = line.split('\t')[:5]
                    length, offset, lb, lw = int(length), int(offset), int(linebases), int(linewidth)
                    header = os.pread(self._fd, offset - pos, pos)
                    if (not header.startswith(b'>') or not header.endswith(b'\n') or header.count(b'\n') != 1
                            or header[1:].split()[0].decode('latin-1') != name):
                        return None
                    nlines = -(-length // lb) if length else 0
                    linum += 1
                    found.append(_Entry(header, linum, offset))
                    linum += nlines
                    pos = offset + length + nlines * (lw - lb)
        except (ValueError, IndexError, UnicodeDecodeError):
            return None
        if pos != self._size or not found:
            return None
        last = os.pread(self._fd, 1, self._size - 1)
        if last != b'\n':
            return None
        return found, linum

    def _scan(self):
        size = self._size
        found: List[_Entry] = []
        newlines = 0          # newlines seen before `off`
        off = 0
        prev_last = b'\n'    # byte before the current chunk (start of file counts as a line start)
        skip_until = -1       # header bytes already accounted for
        while off < size:
            chunk = os.pread(self._fd, min(self.CHUNK, size - off), off)
            k = chunk.find(b'>')
            while k >= 0:
                gpos = off + k
                before = chunk[k - 1:k] if k > 0 else prev_last
                if before == b'\n' and gpos >= skip_until:
                    header = self._header_line(gpos)
                    linum = newlines + chunk.count(b'\n', 0, k) + 1
                    found.append(_Entry(header, linum, gpos + len(header)))
                    skip_until = gpos + len(header)
                k = chunk.find(b'>', k + 1)
            newlines += chunk.count(b'\n')
            prev_last = chunk[-1:]
            off += len(chunk)
        total_lines = newlines + (1 if size and prev_last != b'\n' else 0)
        return found, total_lines

    def _finish(self, found: List[_Entry], total_lines: int) -> None:
        size = self._size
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

    def fetch(self, chrom: str, start: int, end: int) -> str:
        """``fastafrombed.seeker``: the (shifted) sequence for [start, end) or '' if chrom unknown."""
        e = self.entries.get(chrom)
        if e is None:
            return ''
        region = end - start
        st = e.seq_start + start + start // e.width
        if st < 0:
            raise ValueError("negative file offset for %s:%d-%d (the original crashed here)" % (chrom, start, end))
        if region <= 0:
            return ''
        raw = os.pread(self._fd, region * 2, st)
        return raw.replace(b'\n', b'')[0:region].decode('latin-1')

    def close(self) -> None:
        os.close(self._fd)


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
