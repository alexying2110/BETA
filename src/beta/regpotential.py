"""Regulatory potential (RP) scoring: original ``BETA/PScore.py``.

For every RefSeq transcript the regulatory potential is

    Sg = sum_i exp(-0.5 - 4 * d_i),   d_i = |peak_center_i - TSS| / distance,

over peaks whose centre lies strictly within ``distance`` bp of the TSS (and, with ``--bl``, inside
the CTCF boundaries that flank the gene). The original looped over all peaks of the chromosome
for each gene (O(genes x peaks)) and deduplicated peaks with ``x in list`` (O(peaks^2)); here
the window is found with a binary search on sorted peak centres, which yields identical results.

Floating point: the original summed with Python's ``sum`` over the ascending sorted distances and
called ``math.exp``; we do exactly the same (sequential accumulation, ``math.exp``) so scores are
bit-identical.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from .log import info
from .py2compat import py2_order, py2_str_float

#: Chromosomes kept from the RefSeq annotation (order irrelevant, chrM and random contigs dropped).
SCORE_CHROMS = frozenset(
    ['chrY', 'chrX', 'chr13', 'chr12', 'chr11', 'chr10', 'chr17', 'chr16', 'chr15', 'chr14',
     'chr19', 'chr18', 'chr22', 'chr20', 'chr21', 'chr7', 'chr6', 'chr5', 'chr4', 'chr3', 'chr2',
     'chr1', 'chr9', 'chr8'])

#: Upper bound used by the original when no downstream CTCF boundary exists ("bigger than chr1").
NO_DOWN_LIMIT = 250000000
#: The original kept at most this many peaks per gene.
MAX_PEAKS_PER_GENE = 10000

Peak = list  # [chrom, start:int, end:int, name, score:float]
GeneKey = Tuple[str, str, str, str, str, str]  # (chrom, refseq, txStart, txEnd, strand, symbol)


def read_peaks(peakfile: str, peaknumber: int) -> Tuple[Dict[str, List[Peak]], List[str]]:
    """Read the 5-column peak BED, keep the top ``peaknumber`` peaks by score (column 5).

    Returns ``(peaklist, chrom_insertion_order)``: per-chromosome peak lists sorted like Python
    lists (chrom, start, end, name, score), and the order in which chromosomes were first seen
    (needed to reproduce py2 dict iteration order later).
    """
    peaks = []
    with open(peakfile) as fh:
        for line in fh:
            if line.startswith('#') or not line.strip():
                continue
            peaks.append(line.strip().split('\t'))
    # stable sort, descending score: ties keep file order (same as py2 sorted(reverse=True))
    peaks = sorted(peaks, key=lambda p: float(p[4]), reverse=True)[:peaknumber]
    peaklist: Dict[str, List[Peak]] = {}
    order: List[str] = []
    for p in peaks:
        row = [p[0], int(p[1]), int(p[2]), p[3], float(p[4])]
        if row[0] not in peaklist:
            peaklist[row[0]] = []
            order.append(row[0])
        peaklist[row[0]].append(row)
    for rows in peaklist.values():
        rows.sort()
    info("Read file <%s> OK! All <%d> peaks." % (peakfile, len(peaks)))
    return peaklist, order


def read_boundaries(boundaryfile: str) -> Dict[str, Tuple[np.ndarray, np.ndarray]]:
    """CTCF boundary BED (6 columns required, like the original) -> per chrom sorted (starts, ends)."""
    starts: Dict[str, list] = {}
    ends: Dict[str, list] = {}
    if not boundaryfile:
        return {}
    with open(boundaryfile) as fh:
        for line in fh:
            if line.startswith('#') or not line.strip():
                continue
            f = line.strip().split('\t')
            # the original converted all 6 fields; keep the same failure modes for malformed files
            _ = [f[0], int(f[1]), int(f[2]), f[3], float(f[4]), f[5]]
            starts.setdefault(f[0], []).append(int(f[1]))
            ends.setdefault(f[0], []).append(int(f[2]))
    return {c: (np.sort(np.array(starts[c], dtype=np.int64)), np.sort(np.array(ends[c], dtype=np.int64)))
            for c in starts}


def read_refseq(reference: str) -> List[list]:
    """RefSeq annotation (name, chrom, strand, txStart, txEnd, name2) -> gene rows.

    Row layout (as in the original): [chrom, refseq, txStart(str), txEnd(str), strand, symbol].
    """
    genes = []
    with open(reference) as fh:
        for line in fh:
            if line.startswith('#') or line == '\n' or not line:
                continue
            f = line.strip().split('\t')
            if f[1] in SCORE_CHROMS:
                genes.append([f[1], f[0], str(f[3]), str(f[4]), f[2], f[5]])
    return genes


@dataclass
class _ChromIndex:
    """Peaks of one chromosome, indexed by centre for window queries."""
    peaks: List[Peak]
    starts: np.ndarray
    ends: np.ndarray
    centers_sorted: np.ndarray
    by_center: np.ndarray  # peak indices ordered by centre (stable)

    @classmethod
    def build(cls, peaks: List[Peak]) -> "_ChromIndex":
        starts = np.fromiter((p[1] for p in peaks), dtype=np.int64, count=len(peaks))
        ends = np.fromiter((p[2] for p in peaks), dtype=np.int64, count=len(peaks))
        centers = (starts + ends) // 2  # py2 int division of non-negative ints
        order = np.argsort(centers, kind='stable')
        return cls(peaks, starts, ends, centers[order], order)


@dataclass
class ScoreResult:
    """Output of :func:`score_genes`."""
    genes: List[list]                      # rows + score appended, sorted by score (desc, stable)
    genepeaks: Dict[GeneKey, List[Peak]]   # insertion order == annotation order
    peaks_out_of_distance: List[Peak]
    distance: int


def _limits(bounds: Optional[Tuple[np.ndarray, np.ndarray]], tss: int, tts: int) -> Tuple[int, int]:
    """Nearest CTCF limits as computed by the original: max boundary end < TSS, min start > TTS."""
    if bounds is None:
        return 0, NO_DOWN_LIMIT
    bstarts, bends = bounds
    k = np.searchsorted(bends, tss, side='left')  # ends strictly < tss are bends[:k]
    uplimit = int(bends[k - 1]) if k > 0 else 0
    k = np.searchsorted(bstarts, tts, side='right')  # starts strictly > tts are bstarts[k:]
    downlimit = int(bstarts[k]) if k < len(bstarts) else NO_DOWN_LIMIT
    return uplimit, downlimit


def score_genes(genes: List[list], peaklist: Dict[str, List[Peak]], chrom_order: Sequence[str],
                boundaries: Dict[str, Tuple[np.ndarray, np.ndarray]], distance: int) -> ScoreResult:
    """Compute the RP score of every gene and the peaks associated with it (``PScore.ScoreCalc``)."""
    index = {c: _ChromIndex.build(p) for c, p in peaklist.items()}
    genepeaks: Dict[GeneKey, List[Peak]] = {}
    exp = math.exp
    dist_f = float(distance)
    gtss = gtts = None
    for g in genes:
        if g[4] == '+':
            gtss, gtts = int(g[2]), int(g[3])
        if g[4] == '-':
            gtss, gtts = int(g[3]), int(g[2])
        # (any other strand silently reuses the previous gene's TSS, as in the original)
        uplimit, downlimit = _limits(boundaries.get(g[0]), gtss, gtts)
        ci = index.get(g[0])
        within: List[Peak] = []
        dists: List[float] = []
        if ci is not None and len(ci.peaks):
            lo = np.searchsorted(ci.centers_sorted, gtss - distance, side='right')
            hi = np.searchsorted(ci.centers_sorted, gtss + distance, side='left')
            if hi > lo:
                idx = np.sort(ci.by_center[lo:hi])  # back to the original (sorted-list) order
                keep = ~((ci.ends[idx] < uplimit) | (ci.starts[idx] > downlimit))
                idx = idx[keep]
                peaks = ci.peaks
                within = [peaks[i] for i in idx.tolist()]
                dists = sorted(abs((p[1] + p[2]) // 2 - gtss) * 1.0 / dist_f for p in within)
        g.append(sum([exp(-0.5 - 4 * t) for t in dists[:MAX_PEAKS_PER_GENE]]))
        genepeaks[tuple(g[:-1])] = within[:MAX_PEAKS_PER_GENE]
    info('Process <%d> genes' % len(genes))
    genes.sort(key=lambda x: x[-1], reverse=True)

    # Peaks not associated with any gene, in py2 dict order of chromosomes, deduplicated.
    within_ids = set()
    for plist in genepeaks.values():
        for p in plist:
            within_ids.add(tuple(p))
    seen = set()
    out_of_distance = []
    for chrom in py2_order(chrom_order):
        for p in peaklist[chrom]:
            t = tuple(p)
            if t in seen:
                continue
            seen.add(t)
            if t not in within_ids:
                out_of_distance.append(p)
    return ScoreResult(genes, genepeaks, out_of_distance, distance)


def options_header(name: str, peakfile: str, distance: int) -> str:
    return ("# Argument List:\n" + "# Name = %s\n" % name + "# peak file = %s\n" % peakfile
            + "# distance = %d bp\n" % distance)


def write_score_table(path: str, genes: List[list], header: str) -> None:
    """``<name>.txt``: genes ranked by score (``PScore.Output2File``); zero-score genes get rank NA."""
    with open(path, 'w') as out:
        out.write(header)
        out.write('#chrom\ttxStart\ttxEnd\trefseq\tscore\tstrand\tsymbol\trank\n')
        for r, g in enumerate(genes, start=1):
            rank = 'NA' if '%.3f' % g[6] == '0.000' else '%d' % r
            out.write('%s\t%d\t%d\t%s\t%.3f\t%s\t%s\t%s\n' % (g[0], int(g[2]), int(g[3]), g[1], g[6], g[4], g[5], rank))


def write_minus_targets(path: str, genes: List[list], header: str) -> None:
    """``<name>_targets.txt`` of BETA minus (``PScore.noexpreoutput``)."""
    with open(path, 'w') as out:
        out.write(header)
        out.write('#Chromsome\tTSS\tTTS\tRefseqID\tScore\tStrand\tGeneSymbol\n')
        for g in genes:
            if float(g[6]) != 0:
                out.write('%s\t%s\t%s\t%s\t%.3f\t%s\t%s\n' % (g[0], g[2], g[3], g[1], float(g[6]), g[4], g[5]))


def write_minus_peaks(path: str, genepeaks: Dict[GeneKey, List[Peak]], distance: int) -> None:
    """``<name>_targets_associated_peaks.txt`` (``PScore.noexprepeaks``), genes in py2 dict order."""
    with open(path, 'w') as out:
        out.write('chrome\tstart\tend\tpeak\trefseqID\tGene_Symbol\tdistance\tscore\n')
        for gene in py2_order(genepeaks.keys()):
            if gene[4] == '+':
                gtss = int(gene[2])
            if gene[4] == '-':
                gtss = int(gene[3])
            for p in genepeaks[gene]:
                d = (int(p[2]) + int(p[1])) // 2 - gtss
                ps = math.exp(-0.5 - 4 * (abs(float(d)) / float(distance)))
                out.write('%s\t%s\t%s\t%s\t%s\t%s\t%d\t%s\n' % (p[0], p[1], p[2], p[3], gene[1], gene[5], d,
                                                              py2_str_float(ps)))
