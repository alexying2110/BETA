"""Target-associated peaks: first half of the original ``BETA/motif_scan.py`` (``get_gene_list`` and
``getpeaks``), which runs in every mode with expression data.

Writes ``<name>_uptarget_associate_peaks.bed`` / ``<name>_downtarget_associate_peaks.bed`` and builds
the peak groups (up / down / non-target) used by the motif analysis of ``beta plus``.
"""
from __future__ import annotations

import math
import os
from typing import Dict, List, Sequence, Tuple

from .expression import DOWN, UP
from .log import info
from .py2compat import py2_order, py2_str_float


def read_target_genes(path: str) -> Tuple[List[tuple], List[tuple]]:
    """Genes of a target file and the subset used for motif analysis (top part of the list).

    Note: the original counted the header line in ``totalnumber`` (kept).
    """
    with open(path) as fh:
        lines = fh.readlines()
    total = len(lines)
    if total <= 500:
        top = total
    elif total <= 1000:
        top = 250 + 0.5 * total
    else:
        top = 0.5 * total
    genes = []
    for line in lines:
        if line.startswith('Chroms'):
            continue
        f = line.strip().split('\t')
        genes.append((f[0], f[3], f[1], f[2], f[5], f[6]))  # chrom, refseq, start, end, strand, symbol
    return genes, genes[:int(top)]


def associate_peaks(selected: Sequence[str], target_files: Sequence[str], assoc_files: Sequence[str],
                    genepeaks: Dict[tuple, list], peaks_out_of_distance: List[list], distance: int) -> List[List[tuple]]:
    """``Motif_Scan.getpeaks``: write associated-peak tables; return peak groups for motif scanning.

    Groups returned: one per selected list (up, down), each a list of peak tuples in py2 dict
    order, plus the non-target peaks last.
    """
    info("pick out the peaks %sbp around the selected genes" % str(distance))
    peakdist: List[Dict[tuple, list]] = []
    for tf, af in zip(target_files, assoc_files):
        genes, motifgenes = read_target_genes(tf)
        motifset = set(motifgenes)
        dist: Dict[tuple, list] = {}
        with open(af, 'w') as out:
            out.write('chrom\tpStart\tpEnd\tRefseq\tSymbol\tDistance\tScore\n')
            for gene in genes:
                tss = gene[2] if gene[4] == '+' else gene[3]
                peaks = genepeaks.get(gene)
                if peaks is None:
                    continue
                for p in peaks:
                    d = (int(p[1]) + int(p[2])) // 2 - int(tss)
                    if d <= distance:
                        rs = math.exp(-0.5 - 4 * (abs(float(d)) / float(distance)))
                        out.write('%s\t%s\t%s\t%s\t%s\t%d\t%s\n' % (p[0], p[1], p[2], gene[1], gene[5], d,
                                                                   py2_str_float(rs)))
                        if gene in motifset:
                            dist[tuple(p)] = [gene, d]
        peakdist.append(dist)
    info("Finished: Find target gene associated peaks")
    groups: List[List[tuple]] = []
    if len(peakdist) == 2:
        up, down = peakdist
        up_order = py2_order(up.keys())
        down_order = py2_order(down.keys())
        for peak in up_order:
            if peak in down:
                u, dn = up[peak][-1], down[peak][-1]
                if u > dn:
                    del up[peak]
                elif dn > u:
                    del down[peak]
                else:
                    del up[peak]
                    del down[peak]
        # deleting from a py2 dict leaves the order of the remaining keys unchanged
        groups.append([k for k in up_order if k in up])
        groups.append([k for k in down_order if k in down])
    elif len(peakdist) == 1:
        groups.append(py2_order(peakdist[0].keys()))
    groups.append([tuple(p) for p in peaks_out_of_distance])
    return groups
