"""The three BETA workflows (``basic``, ``plus``, ``minus``); original ``BETA/runbeta.py``.

Each run works on a resolved :class:`Config` (built by :mod:`beta.cli`), writes final outputs to
``cfg.outdir`` and keeps temporaries in a private scratch directory (the original wrote them to
the current directory).
"""
from __future__ import annotations

import os
import re
import shutil
import sys
import tempfile
import time
from dataclasses import dataclass, field
from typing import List, Optional

from . import resources
from .associate import associate_peaks
from .expression import (DOWN, UP, BetaError, ExprColumns, classify_genes, combine, rank_genes,
                         write_target_files)
from .function_test import distance_test, render_pdf, score_test
from .log import info, warn
from .regpotential import (options_header, read_boundaries, read_peaks, read_refseq, score_genes,
                           write_minus_peaks, write_minus_targets, write_score_table)

#: Default ``--info`` columns per expression kind
DEFAULT_INFO = {'LIM': '1,2,6', 'CUF': '2,10,13', 'BSF': '1,2,3'}


@dataclass
class Config:
    """Fully resolved run parameters (see ``docs/*.md`` for meanings)."""
    mode: str                       # basic | plus | minus
    peakfile: str
    outdir: str
    name: str = 'NA'
    genome: Optional[str] = None    # hg38 hg19 hg18 mm10 mm9 (hg/mm only for plus)
    reference: Optional[str] = None
    exprfile: Optional[str] = None
    kind: Optional[str] = None      # LIM CUF BSF O
    expr_info: Optional[str] = None
    gname2: bool = False
    boundary: bool = False
    boundaryfile: Optional[str] = None
    peaknumber: int = 10000
    distance: int = 100000
    method: str = 'score'
    diff_fdr: float = 1.0
    diff_amount: float = 0.5
    cutoff: float = 0.001
    genome_fasta: Optional[str] = None
    motifnumber: float = 10
    plot: bool = True
    rscript: Optional[str] = None
    misp: Optional[str] = None
    threads: int = 1
    extra: dict = field(default_factory=dict)


# ------------------------------------------------------------------------------------------
# input checks (original fileformat_check.py)
# ------------------------------------------------------------------------------------------

_IS_5COL = re.compile(r"chr\S+\s\d+\s\d+\s\S+\s\d+[.]*[\d]*")
_IS_3COL = re.compile(r"chr\S+\s\d+\s\d+$")


def check_peak_file(peakfile: str, scratch: str) -> str:
    """``checkfileformat.bed_format``: accept 5-column BED, convert 3-column BED.

    As in the original only the *last* line is inspected. A 3-column file is converted to
    ``<file>.5c.bed`` (name ``unknown_peak_<n>``, score 1.0); we write it to the scratch dir
    instead of next to the input.
    """
    with open(peakfile) as fh:
        lines = fh.readlines()
    if not lines:
        raise BetaError("peak file %s is empty" % peakfile)
    last = lines[-1]
    if _IS_5COL.search(last):
        info("Check %s successfully!" % peakfile)
        return peakfile
    if _IS_3COL.search(last):
        warn("You input a 3 column bed file like this:\t\t%s" % last[:50])
        out = os.path.join(scratch, os.path.basename(peakfile) + '.5c.bed')
        with open(out, 'w') as o:
            for n, line in enumerate(lines):
                o.write(line.strip() + "\tunknown_peak_%d\t1.0\n" % n)
        info("[3 Column to 5 Column] %s ==> %s" % (peakfile, out))
        return out
    raise BetaError("The input bed file %s has a wrong format! Wrong line: %s\nRight format: "
                    "chr1\t567577\t567578\tMACS_peak_1\t119.00 (or 3-column chr1\t567577\t567578)"
                    % (peakfile, last[:50].rstrip()))


_IS_REFSEQ = re.compile(r'[A-Z][A-Z]_\d+(_at)?')
_IS_SYMBOL = re.compile(r'\w+')
_IS_VALUE = re.compile(r'\"*(\-*)(\d+)\.*(\d*)\"*')


def check_expr_file(exprfile: str, expr_info: str, gname2: bool) -> ExprColumns:
    """``checkfileformat.check_expr``: validate the first data line against ``--info`` columns."""
    cols = [int(x) - 1 for x in expr_info.split(',')]
    with open(exprfile) as fh:
        first = fh.readline()
        example = fh.readline() if first.startswith('#') else first
    f = example.split('\t')
    gid, status, fdr = f[cols[0]], f[cols[1]], f[cols[2]]
    id_ok = _IS_SYMBOL.search(gid) if gname2 else _IS_REFSEQ.search(gid)
    if not id_ok or not _IS_VALUE.search(status) or not _IS_VALUE.search(fdr):
        what = 'official gene symbol' if gname2 else 'refseq gene ID'
        raise BetaError("BETA cannot recognize the %s, status value(logFC) or FDR in: %s\nGive the "
                        "column numbers via --info, e.g. 1,2,6 for LIMMA; 2,10,13 for Cuffdiff; 1,2,3 "
                        "for BETA specific format." % (what, example.rstrip()))
    info("Differential Expression file format successful passed")
    return ExprColumns(cols[0], cols[1], cols[2])


def check_fasta(path: str) -> None:
    """``checkfileformat.check_fasta_dna`` (the original only logged; it never stopped the run)."""
    with open(path) as fh:
        first = fh.readline()
        second = fh.readline()
    if not first.startswith('>'):
        warn("The input fasta file %s has a wrong format! First line: %s" % (path, first[:50]))
    elif not re.search("[AGCTN]+", second):
        warn("The input fasta file %s has a wrong format! Second line: %s" % (path, second[:50]))


# ------------------------------------------------------------------------------------------
# workflows
# ------------------------------------------------------------------------------------------

def _score(cfg: Config, peakfile: str):
    ref = resources.refseq_path(cfg.genome, cfg.reference)
    bfile = resources.boundary_path(cfg.genome, cfg.boundary, cfg.boundaryfile)
    peaklist, chrom_order = read_peaks(peakfile, cfg.peaknumber)
    bounds = read_boundaries(bfile)
    genes = read_refseq(ref)
    res = score_genes(genes, peaklist, chrom_order, bounds, cfg.distance)
    return ref, res


def run_minus(cfg: Config) -> List[str]:
    """``beta minus``: RP score of every gene from peaks only."""
    with tempfile.TemporaryDirectory(prefix='.beta_tmp_', dir=cfg.outdir) as scratch:
        peakfile = check_peak_file(cfg.peakfile, scratch)
        _, res = _score(cfg, peakfile)
        header = options_header(cfg.name, peakfile, cfg.distance)
        t = os.path.join(cfg.outdir, '%s_targets.txt' % cfg.name)
        p = os.path.join(cfg.outdir, '%s_targets_associated_peaks.txt' % cfg.name)
        write_minus_targets(t, res.genes, header)
        write_minus_peaks(p, res.genepeaks, cfg.distance)
    info("Finished! result output to <%s>" % t)
    return [t, p]


def _targets(cfg: Config, scratch: str):
    """Shared part of basic and plus: scoring, function test, rank product, target files."""
    peakfile = check_peak_file(cfg.peakfile, scratch)
    cols = check_expr_file(cfg.exprfile, cfg.expr_info, cfg.gname2)
    ref, res = _score(cfg, peakfile)
    score_table = os.path.join(scratch, cfg.name + '.txt')
    write_score_table(score_table, res.genes, options_header(cfg.name, peakfile, cfg.distance))

    cls = classify_genes(cfg.exprfile, cols)
    bgtotal = cls.totals
    ranked = rank_genes(cls, cfg.diff_amount, cfg.diff_fdr)
    if cfg.method == 'score':
        ft = score_test(score_table, ranked.notdiff, ranked.up_list, ranked.down_list, cfg.name, cfg.gname2)
    else:
        ft = distance_test(peakfile, resources.expr_refseq_path(cfg.genome, cfg.reference), ranked.notdiff, ranked.up_list, ranked.down_list, cfg.name,
                           cfg.gname2, cfg.rscript)
    rfile = os.path.join(cfg.outdir, cfg.name + '_function_prediction.R')
    with open(rfile, 'w') as fh:
        fh.write(ft.r_script)
    if cfg.plot:
        render_pdf(ft.r_script, cfg.name, cfg.outdir, cfg.rscript)
    with open(os.path.join(cfg.outdir, cfg.name + '_function_prediction.txt'), 'w') as fh:
        fh.write('#list\tks_pvalue\tselected(p<=%g)\n' % cfg.cutoff)
        sel = ft.selected(cfg.cutoff)
        for lab, p in ft.pvalues:
            fh.write('%s\t%.15g\t%s\n' % (lab, p, 'yes' if '"%s"' % lab in sel else 'no'))
    for lab, p in ft.pvalues:
        info("Function prediction (%s): %s KS p = %.3g" % (cfg.method, lab, p))
    if not sel:
        info("Both upregualte and downregualte gene list are not closer than the background, "
             "please cheak your data or looser the cutoff!")
        return None
    comb = combine(sel, ranked, bgtotal, score_table, cfg.gname2)
    prefix = os.path.join(cfg.outdir, cfg.name)
    target_files = write_target_files(comb, prefix, cfg.gname2)
    assoc = [prefix + ('_uptarget_associate_peaks.bed' if s == UP else '_downtarget_associate_peaks.bed')
             for s in comb.selected]
    groups = associate_peaks(comb.selected, target_files, assoc, res.genepeaks, res.peaks_out_of_distance,
                             cfg.distance)
    return comb, groups


def run_basic(cfg: Config) -> None:
    """``beta basic``: function prediction + direct target genes."""
    with tempfile.TemporaryDirectory(prefix='.beta_tmp_', dir=cfg.outdir) as scratch:
        _targets(cfg, scratch)


def run_plus(cfg: Config) -> None:
    """``beta plus``: basic + motif analysis of target-associated peaks."""
    from .motif import run_motif_analysis  # heavy imports only when needed
    check_fasta(cfg.genome_fasta)
    with tempfile.TemporaryDirectory(prefix='.beta_tmp_', dir=cfg.outdir) as scratch:
        r = _targets(cfg, scratch)
        if r is None:
            return
        comb, groups = r
        run_motif_analysis(cfg, comb.selected, groups, scratch)
