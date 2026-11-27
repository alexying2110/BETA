"""Differential expression handling: original ``BETA/expr_combine.py`` (+ ``permp.py``).

Steps (all kept bug-compatible with BETA 1.0.7, see ``BUGS.md``):

1. :func:`classify_genes` splits the DE table into up / down / unchanged by the sign of the
   status column (logFC or t).
2. :func:`rank_genes` ranks up and down genes by FDR, keeps the top ``--da`` of each and picks a
   background ("not differentially expressed") list.
3. The activating/repressive test (KS test on RP ranks) lives in :mod:`beta.function_test`.
4. :func:`combine` intersects binding and expression ranks into a rank product per gene.
5. :func:`write_target_files` writes ``<name>_uptarget.txt`` / ``<name>_downtarget.txt``.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

from .log import info
from .py2compat import py2_order, py2_str_float

UP = '"upregulate"'
DOWN = '"downregulate"'

#: chromosomes accepted when reading back the score table in ``combine`` (original list)
COMBINE_CHROMS = frozenset(['chr%d' % i for i in range(1, 23)] + ['chrX', 'chrY'])

_VERSION_RE = re.compile(r'\.\d')


class BetaError(RuntimeError):
    """A condition under which the original crashed or exited; carries a message for the user."""


@dataclass
class ExprColumns:
    refseq: int
    tscore: int
    fdr: int


@dataclass
class Classified:
    up: List[list] = field(default_factory=list)       # [gene, fdr]
    down: List[list] = field(default_factory=list)
    nochange: List[list] = field(default_factory=list)

    @property
    def totals(self) -> List[int]:
        return [len(self.up), len(self.down)]


def clean_gene_id(raw: str) -> str:
    """The original's ID normalisation: ``strip('"_at"')`` (a *character set* strip!) and cut at
    the first ``.<digit>`` (RefSeq version)."""
    gid = raw.strip('"_at"')
    m = _VERSION_RE.search(gid)
    return gid[:m.start()] if m else gid


def classify_genes(exprfile: str, cols: ExprColumns) -> Classified:
    """``expr_combine.gene_classify``."""
    res = Classified()
    with open(exprfile) as fh:  # universal newlines, like 'rU'
        for line in fh:
            if not line.strip() or line.startswith('AFFX') or line.startswith('#'):
                continue
            f = line.strip().split('\t')
            gid = str(clean_gene_id(f[cols.refseq]))
            if f[cols.tscore] != 'NA':
                t = float(f[cols.tscore])
                if t > 0:
                    res.up.append([gid, float(f[cols.fdr])])
                if t < 0:
                    res.down.append([gid, float(f[cols.fdr])])
                if t == 0:
                    res.nochange.append([gid, float(f[cols.fdr])])
            else:
                res.nochange.append([gid, 1.0])
    info("Genes were seprated to two parts: up regulated and down regulated. %s" % str(res.totals))
    return res


@dataclass
class Ranked:
    upranks: Dict[str, list]      # gene -> [fdr, rank | 'NA']   (insertion order kept)
    downranks: Dict[str, list]
    up_list: List[str]            # genes passed to the KS test
    down_list: List[str]
    notdiff: List[str]            # background genes


def _rank_one(genes: List[list], n_keep: int, diff_fdr: float) -> Tuple[Dict[str, list], List[str], int]:
    ranks: Dict[str, list] = {}
    ranked: List[str] = []
    if n_keep > len(genes):
        raise BetaError("--da asks for %d genes but only %d are available (the original crashed "
                        "with IndexError here)" % (n_keep, len(genes)))
    minq = genes[0][1] if genes else None
    rank, same = 1, 0
    for i in range(n_keep):
        gid, q = genes[i]
        if float(q) <= diff_fdr:
            if q == minq:
                same += 1
            else:
                rank += same
                same = 1
            minq = q
            ranks[gid] = [q, rank]
            ranked.append(gid)
        else:
            ranks[gid] = [q, 'NA']
    for i in range(n_keep, len(genes)):
        ranks[genes[i][0]] = [genes[i][1], 'NA']
    return ranks, ranked, len(ranked)


def rank_genes(cls: Classified, diff_amount: float, diff_fdr: float) -> Ranked:
    """``expr_combine.rank_genes``: rank by FDR, select the top genes and the background list."""
    up = sorted(cls.up, key=lambda x: x[1])
    down = sorted(cls.down, key=lambda x: x[1])
    nochange = sorted(cls.nochange, key=lambda x: x[1], reverse=True)
    if not up or not down:
        raise BetaError("no %s-regulated genes in the expression file (the original crashed with "
                        "IndexError here)" % ('up' if not up else 'down'))
    if diff_amount <= 1:
        c, d = int(len(up) * diff_amount), int(len(down) * diff_amount)
    else:
        c = d = int(diff_amount)
    upranks, up_list, newc = _rank_one(up, c, diff_fdr)
    downranks, down_list, newd = _rank_one(down, d, diff_fdr)
    # up_list.txt / down_list.txt were `cut -f1 | head -n` of upgene.txt; identical to the ranked
    # genes because the list is FDR-sorted.
    notdiffamount = int((newc + newd) // 2)
    if len(nochange) != 0 and len(nochange) > notdiffamount:
        notdiff = [g[0] for g in nochange[:notdiffamount]]
    elif len(nochange) != 0 and len(nochange) < notdiffamount:
        notdiff = [g[0] for g in nochange]
        extra = (notdiffamount - len(nochange)) // 2
        notdiff += [up[-m - 1][0] for m in range(extra)]
        notdiff += [down[-m - 1][0] for m in range(extra)]
    else:
        # `cut -f1 upgene.txt | tail -<newc/2>`; `tail -0` prints nothing
        notdiff = [g[0] for g in up[max(0, len(up) - newc // 2):]] if newc // 2 else []
        notdiff += [g[0] for g in down[max(0, len(down) - newd // 2):]] if newd // 2 else []
    info("Prepare file for the Up/Down Test")
    return Ranked(upranks, downranks, up_list, down_list, notdiff)


def _rank_sort_key(row: list):
    """py2 ``cmp`` on the rank column: ints sort before the string 'NA'."""
    r = row[-1]
    return (1, 0) if isinstance(r, str) else (0, r)


def read_prank(score_table: str, gname2: bool) -> Tuple[Dict[str, list], List[str]]:
    """Read ``<name>.txt`` back (as ``combine`` did): geneID -> best-ranked row; plus key order."""
    col = 6 if gname2 else 3
    prank: Dict[str, List[list]] = {}
    with open(score_table) as fh:
        for line in fh:
            if not line.strip():
                continue
            f = line.strip().split('\t')
            if f[0] not in COMBINE_CHROMS:
                continue
            rank = int(f[7]) if f[7] != 'NA' else f[7]
            prank.setdefault(f[col], []).append([f[0], f[1], f[2], f[3], f[4], f[5], f[6], rank])
    order = list(prank.keys())
    best = {}
    for g, rows in prank.items():
        rows.sort(key=_rank_sort_key)
        best[g] = rows[0]
    return best, order


@dataclass
class Combined:
    selected: List[str]
    counts: List[int]
    prank: Dict[str, list]
    nontarget: List[tuple]
    target_rows: Dict[str, List[Tuple[str, str, str, int]]]  # list -> rows (refseq, symbol, RP str, k)


def combine(selected: Sequence[str], ranked: Ranked, bgtotal: Sequence[int], score_table: str,
            gname2: bool) -> Combined:
    """``expr_combine.combine``: rank product of binding rank x expression rank."""
    prank, _ = read_prank(score_table, gname2)
    nontarget: List[tuple] = []
    upcounts = downcounts = 0
    target_rows: Dict[str, list] = {}
    for p, lst in enumerate(selected):
        info('Get the Rank Product of the %s genes' % lst)
        exprranks = ranked.upranks if lst == UP else ranked.downranks
        keys = py2_order(exprranks.keys())
        bindinggenes = [[g, prank[g][3], prank[g][6], prank[g][4]] for g in keys
                        if g in prank and prank[g][7] != 'NA']
        # BUG (kept): sorted by the score *string*, descending
        bindinggenes.sort(key=lambda x: x[-1], reverse=True)
        if not bindinggenes:
            raise BetaError("no %s gene has a binding rank (the original crashed with IndexError)" % lst)
        bindingrank: Dict[str, list] = {}
        rank = 1
        maxscore = bindinggenes[0][-1]
        for g in bindinggenes:
            if g[-1] != maxscore:
                rank += 1
            bindingrank[g[0]] = [g[1], g[2], rank]
            maxscore = g[-1]
        brank: Dict[str, list] = {}
        erank: Dict[str, list] = {}
        for gene in keys:
            if gene not in prank:
                continue
            e = exprranks[gene][1]
            pr = prank[gene]
            if e != 'NA' and pr[7] != 'NA':
                brank[gene] = [bindingrank[gene][0], bindingrank[gene][1], bindingrank[gene][2]]
                erank[gene] = [bindingrank[gene][0], bindingrank[gene][1], e]
                if lst == UP:
                    upcounts += 1
                else:
                    downcounts += 1
            elif e == 'NA' and pr[7] == 'NA':
                nontarget.append((pr[0], gene, pr[1], pr[2], pr[3], pr[5], pr[6]))
        n = bgtotal[p]  # BUG (kept): indexed by position in `selected`, not by direction
        data = []
        for gene in py2_order(brank.keys()):
            rp = (float(brank[gene][2]) / float(n)) * (float(erank[gene][2]) / float(n))
            data.append([brank[gene][0], brank[gene][1], rp])
        data.sort(key=lambda x: x[-1])
        target_rows[lst] = [(d[0], d[1], py2_str_float(d[2]), k) for k, d in enumerate(data, start=1)]
    return Combined(list(selected), [upcounts, downcounts], prank, nontarget, target_rows)


def write_target_files(comb: Combined, outprefix: str, gname2: bool) -> List[str]:
    """``permp.permutation.fdr``: ``<name>_uptarget.txt`` / ``<name>_downtarget.txt``."""
    written = []
    for lst in comb.selected:
        cnt = comb.counts[0] if lst == UP else comb.counts[1]
        if cnt == 0:
            raise BetaError("%s list selected but no gene has both ranks (the original crashed here)" % lst)
        path = outprefix + ('_uptarget.txt' if lst == UP else '_downtarget.txt')
        idcol = 1 if gname2 else 0
        rank: Dict[str, tuple] = {}
        ids: List[str] = []
        for row in comb.target_rows[lst]:
            rank[row[idcol]] = row
            ids.append(row[idcol])
        with open(path, 'w') as out:
            out.write('Chroms\ttxStart\ttxEnd\trefseqID\trank product\tStrands\tGeneSymbol\n')
            for g in ids:
                rp = float(rank[g][2])
                inf = comb.prank[g]
                out.write('%s\t%s\t%s\t%s\t%.3e\t%s\t%s\n' % (inf[0], inf[1], inf[2], inf[3], rp, inf[5], inf[6]))
        written.append(path)
    return written
