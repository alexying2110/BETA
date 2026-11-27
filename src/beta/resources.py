"""Bundled reference files (RefSeq annotations, CTCF boundaries, motif DB, HTML templates)."""
from __future__ import annotations

import os
from typing import Optional

from .expression import BetaError
from .log import info

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data')
BUNDLED_GENOMES = ('hg38', 'hg19', 'hg18', 'mm10', 'mm9')
BUNDLED_CTCF = {'hg19': 'hg19_CTCF_bound.bed', 'mm9': 'mm9_CTCF_bound.bed'}


def ref(*parts: str) -> str:
    """Path of a bundled data file, e.g. ``ref('references', 'hg19.refseq')``."""
    return os.path.join(DATA_DIR, *parts)


def refseq_path(genome: Optional[str], reference: Optional[str]) -> str:
    """Annotation used for scoring (PScore): ``-r`` overrides the bundled genome annotation."""
    if genome in BUNDLED_GENOMES and not reference:
        return ref('references', genome + '.refseq')
    if not reference:
        raise BetaError("a genome (%s) or a RefSeq annotation (-r) is required" % ', '.join(BUNDLED_GENOMES))
    return reference


def expr_refseq_path(genome: Optional[str], reference: Optional[str]) -> str:
    """Annotation used by ``--method distance``: the original always took the bundled one for a
    known genome, even when ``-r`` was given."""
    if genome in BUNDLED_GENOMES:
        return ref('references', genome + '.refseq')
    return reference


def boundary_path(genome: Optional[str], use_boundary: bool, boundaryfile: Optional[str]) -> str:
    """CTCF boundary file, or '' when ``--bl`` is off (original PScore.__init__ logic)."""
    if not use_boundary:
        info('You do not like filter peak by CFCT boundary, it will be filtered only by the distance')
        return ''
    if boundaryfile:
        return boundaryfile
    if genome in BUNDLED_CTCF:
        return ref('references', BUNDLED_CTCF[genome])
    raise BetaError("No CTCF boundary file is bundled for %s, please give one via --bf" % genome)
