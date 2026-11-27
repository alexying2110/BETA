"""Activating / repressive function prediction: original ``Up_Down_score.py`` / ``Up_Down_distance.py``.

The up- and down-regulated gene sets are compared with the background (non-differential genes)
by a one-sided two-sample KS test, on either the RP *rank* of each gene (``--method score``,
default) or the log10 distance to the nearest peak (``--method distance``).

The original wrote an R script, ran it with ``Rscript`` (the script makes the PDF and writes the
p-values) and read the p-values back. We write the *identical* R script (needed for the plot and
kept as an output), but for ``score`` compute the KS p-value in Python with R's formula
(``exp(-2 n D^2)``, used by R <= 4.2 for one-sided tests), so the result no longer depends on the
installed R version (R >= 4.3 switched to exact p-values) and R is only needed for the PDF.
``distance`` uses ``jitter()`` (unseeded R RNG), so it still runs R for the p-values.
"""
from __future__ import annotations

import math
import os
import shutil
import subprocess
import tempfile
from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from .log import info, warn
from .py2compat import py2_order, py2_str_float

LABELS = ('upregulate', 'downregulate')


# --------------------------------------------------------------------------------------------
# score method
# --------------------------------------------------------------------------------------------

def _competition_ranks(items: List[Tuple[str, object]]) -> Dict[str, int]:
    """Rank already-sorted (gene, score) pairs: ties share the rank, next rank skips (1,1,3)."""
    ranks: Dict[str, int] = {}
    rank, same = 1, 0
    minscore = items[0][1]
    for gene, score in items:
        if score == minscore:
            same += 1
        else:
            rank += same
            same = 1
        minscore = score
        ranks[gene] = rank
    return ranks


def read_score_ranks(score_table: str) -> Tuple[Dict[str, int], Dict[str, int]]:
    """``read_score_file``: RP rank per RefSeq ID and per symbol.

    Keeps two original bugs (see BUGS.md): the ``try/except`` resets lists when a new RefSeq ID
    appears, and symbols are ranked by their *list* of scores rather than the max.
    """
    refscores: Dict[str, list] = {}
    symbolscores: Dict[str, list] = {}
    with open(score_table) as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            f = line.strip().split('\t')
            try:
                refscores[f[3]].append(float(f[4]))
                symbolscores[f[6]].append(float(f[4]))
            except KeyError:
                refscores[f[3]] = [float(f[4])]
                symbolscores[f[6]] = [float(f[4])]
    refscore = {g: max(v) for g, v in refscores.items()}
    ref_sorted = sorted(refscore.items(), key=lambda kv: kv[1], reverse=True)
    sym_sorted = sorted(symbolscores.items(), key=lambda kv: kv[1], reverse=True)
    return _competition_ranks(ref_sorted), _competition_ranks(sym_sorted)


def py2_set_list(genes: Sequence[str]) -> List[str]:
    """``list(set(genes))`` in Python 2 iteration order."""
    return py2_order(genes)


def score_r_script(bgscore: Sequence, genesets_score: Sequence[Sequence], label: Sequence[str], name: str) -> str:
    """``Up_Down_score.write_R_code``, verbatim."""
    r = '\n'
    r += 'options(warn = -1)\n'
    r += 'cr <- colorRampPalette(col=c("#C8524D", "#BDD791", "#447CBE", "#775A9C"), bias=1)\n'
    r += 'col <- cr(2)\n'
    r += 'scores <- list()\n'
    tempmaxs, tempmins = [], []
    for l in range(len(label)):
        tempmaxs.append(max(genesets_score[l]))
        tempmins.append(min([t for t in genesets_score[l] if float(t) > 0]))
    maxscore = max(max(bgscore), max(tempmaxs))
    bgnonzero = [t for t in bgscore if float(t) > 0]
    minscore = max(min(min(bgnonzero), min(tempmins)), 0.03)
    r += "\n"
    r += "vmax <- %f\n" % maxscore
    bg = 'd <- as.numeric(c(%f' % bgscore[0]
    for i in range(len(bgscore) - 2):
        bg += ',%f' % bgscore[i + 1]
    bg += ',%f))\n' % bgscore[-1]
    r += bg
    r += "bg <- d\n"
    r += "bg[bg == 'NA'] <- NA\n"
    for l in range(len(label)):
        g = genesets_score[l]
        group = 'd <- as.numeric(c(%s' % g[0]
        for j in range(len(g) - 2):
            group += ',%s' % g[j + 1]
        group += ',%s))\n' % g[-1]
        r += group
        r += 'scores[["%s"]] <- d\n' % label[l]
    r += "uplimit <- trunc(vmax) + 1\n"
    r += "\n"
    r += "breaks <- seq(0, uplimit, by = 1)\n"
    r += "hs <- list()\n"
    for i in range(len(label)):
        r += 'd <- as.vector(na.omit(scores[["%s"]]))\n' % label[i]
        r += 'd <- d[d >= 0 & d <= uplimit]\n'
        r += 'h <- hist(d, breaks = breaks, plot = FALSE)\n'
        r += 'hs[["%s"]] <- h\n' % label[i]
    r += "dbg <- as.vector(na.omit(bg))\n"
    r += "dbg <- dbg[dbg >= 0 & dbg <= uplimit]\n"
    r += "hbg <- hist(dbg, breaks=breaks, plot=FALSE)\n"
    r += "\n"
    r += "x <- h$mids\n"
    r += "chs <- list()\n"
    for i in label:
        r += 'c <- 100*cumsum(hs[["%s"]]$count)/sum(hs[["%s"]]$count)\n' % (i, i)
        r += 'chs[["%s"]] <- c\n' % i
    r += 'cbg <- 100* cumsum(hbg$count)/sum(hbg$count)\n'
    r += "\n"
    r += "p_values <- list()\n"
    for i in label:
        r += 'd <- as.vector(na.omit(scores[["%s"]]))\n' % i
        r += 'd <- d[d >= 0 & d <= uplimit]\n'
        r += 'ks <- ks.test(d, dbg, alternative = "greater")\n'
        r += 'p_values[["%s"]] <- ks$p.value\n' % i
    r += "\n"
    r += "ps = as.matrix(p_values)\n"
    r += "write.table(ps, file = '%s_pvalues.txt', sep = '\t', col.names = F)\n" % name
    r += 'pdf("%s_function_prediction.pdf", height = 7, width = 7)\n' % name
    r += 'downlimit <- %f\n' % minscore
    r += ('plot(x, cbg, type="l", lty=2, lwd=2, col="black", xlab="Rank of genes based on Regulatory '
          'Potential Score (from high to low)", ylab="Cumulative Fraction of Genes%%", main="%s '
          'Activating/Repressive Function Prediction", xlim=c(downlimit, uplimit), ylim=c(0, 100))\n' % name)
    r += "\n"
    r += "l <- c('static (background)')\n"
    for i in range(len(label)):
        r += 'lines(x, chs[["%s"]], lty=1, lwd=2, col=col[%d])\n' % (label[i], i + 1)
        r += 'l <- c(l, paste("%s (", format(p_values[["%s"]], digits=3), ")", sep=""))\n' % (label[i], label[i])
    r += "legend('topleft', legend=l, col=c('black',col), pch=15)\n"
    r += "dev.off()"
    return r


def r_number(text: str) -> float:
    """What ``as.numeric`` makes of a number we printed into the R script."""
    return float(text)


def ks_greater_pvalue(x: Sequence[float], y: Sequence[float]) -> float:
    """p-value of R 4.0.3 ``ks.test(x, y, alternative = "greater")`` (two-sample, asymptotic).

    R: ``D+ = max(F_x - F_y)`` evaluated at the end of each run of tied values, and
    ``p = exp(-2 * m*n/(m+n) * D^2)`` clipped to [0, 1]. D is computed exactly with integer
    arithmetic (R accumulates ``1/m`` steps with a long-double ``cumsum``; the results agree to
    ~1e-15 relative).
    """
    x = np.asarray([v for v in x if not math.isnan(v)], dtype=float)
    y = np.asarray([v for v in y if not math.isnan(v)], dtype=float)
    m, n = len(x), len(y)
    if m < 1:
        raise ValueError("not enough 'x' data")
    if n < 1:
        raise ValueError("not enough 'y' data")
    w = np.concatenate([x, y])
    order = np.argsort(w, kind='stable')
    is_x = order < m
    cx = np.cumsum(is_x)
    cy = np.cumsum(~is_x)
    ws = w[order]
    ends = np.flatnonzero(np.diff(ws) != 0)
    ends = np.append(ends, m + n - 1)
    num = cx[ends].astype(object) * n - cy[ends].astype(object) * m  # exact integers
    d = float(max(num)) / float(m * n) if m * n < 2 ** 53 else float(max(num) / (m * n))
    nn = m * n / (m + n)
    p = math.exp(-2 * nn * d ** 2)
    return min(1.0, max(0.0, p))


@dataclass
class FunctionResult:
    pvalues: List[Tuple[str, float]]    # (label, p) in R list order
    r_script: str
    method: str

    def selected(self, cutoff: float) -> List[str]:
        """Lists whose p <= cutoff, quoted like R's write.table row names (as the original)."""
        sel = []
        for lab, p in self.pvalues:
            # the original read write.table's 15-significant-digit text back with float()
            if float('%.15g' % p) <= cutoff:
                sel.append('"%s"' % lab)
        return sel


def score_test(score_table: str, notdiff: Sequence[str], up_list: Sequence[str], down_list: Sequence[str],
               name: str, gname2: bool) -> FunctionResult:
    """``Up_Down_score.scorerun`` with the KS test done in Python."""
    refrank, symrank = read_score_ranks(score_table)
    score = symrank if gname2 else refrank
    bgscore = [score[g] for g in notdiff if g in score]
    genesets = [py2_set_list(up_list), py2_set_list(down_list)]
    genesets_score = [[score[g] for g in gs if g in score] for gs in genesets]
    rscript = score_r_script(bgscore, genesets_score, LABELS, name)
    # Same data path as the R script: values printed (%f for bg, %s for sets), filtered to [0, uplimit]
    vmax = float('%f' % max(max(bgscore), *[max(g) for g in genesets_score]))
    uplimit = math.trunc(vmax) + 1
    bg = [r_number('%f' % v) for v in bgscore]
    bg = [v for v in bg if 0 <= v <= uplimit]
    pvals = []
    for lab, g in zip(LABELS, genesets_score):
        d = [r_number('%s' % v) for v in g]
        d = [v for v in d if 0 <= v <= uplimit]
        pvals.append((lab, ks_greater_pvalue(d, bg)))
    return FunctionResult(pvals, rscript, 'score')


# --------------------------------------------------------------------------------------------
# distance method
# --------------------------------------------------------------------------------------------

#: The original's roman-numeral chromosome map (later duplicate keys win, like the dict literal).
CHROM_CONVERT = {'chrI': 'chr1', 'chrII': 'chr2', 'chrIII': 'chr3', 'chrIV': 'chr4', 'chrV': 'chr5',
                 'chrVI': 'chr6', 'chrVII': 'chr7', 'chrVIII': 'chr8', 'chrIX': 'chr9', 'chrX': 'chr10',
                 'chrXI': 'chr11', 'chrXII': 'chr12', 'chrXIII': 'chr13', 'chrXIV': 'chr14',
                 'chrXV': 'chr15', 'chrXVI': 'chr16', 'chrXVII': 'chr17', 'chrXVIII': 'chr18',
                 'chrXIX': 'chr19', 'chrXX': 'chr20', 'chrXXI': 'chr21', 'chrXXII': 'chr22',
                 'chrX': 'chrX', 'chrY': 'chrY', 'chrM': 'chrM'}  # noqa: F601 (duplicate key is original)
DIST_CHROMS = frozenset(CHROM_CONVERT.values())


def nearest_distances(peakfile: str, reference: str) -> Tuple[Dict[str, object], Dict[str, object]]:
    """``get_the_nearest_dist``: log10 distance from txStart (any strand, sic) to nearest peak centre."""
    centers: Dict[str, list] = {}
    with open(peakfile) as fh:
        for line in fh:
            if line.startswith('#') or not line.strip():
                continue
            f = line.split()
            row = [f[0], int(f[1]), int(f[2]), f[3], float(f[4])]
            chrom = CHROM_CONVERT.get(row[0], row[0])
            centers.setdefault(chrom, []).append((row[1] + row[2]) // 2)
    sorted_c = {c: np.sort(np.array(v, dtype=np.int64)) for c, v in centers.items()}
    refd: Dict[str, list] = {}
    symd: Dict[str, list] = {}
    with open(reference) as fh:
        for line in fh:
            if line.startswith('#') or line == '\n' or not line:
                continue
            f = line.strip().split('\t')
            if f[1] not in DIST_CHROMS:
                continue
            tss = int(f[3])
            arr = sorted_c.get(f[1])
            if arr is None or len(arr) == 0:
                continue  # no peak on this chromosome: gene skipped
            k = np.searchsorted(arr, tss)
            cands = [abs(int(arr[j]) - tss) for j in (k - 1, k) if 0 <= j < len(arr)]
            v = math.log(min(cands) + 0.0001, 10)  # log is monotone: log(min) == min(log)
            nearest = v if v >= 0 else 0
            try:
                refd[f[0]].append(nearest)
                symd[f[5]].append(nearest)
            except KeyError:
                refd[f[0]] = [nearest]
                symd[f[5]] = [nearest]
    return ({g: sorted(v)[0] for g, v in refd.items()}, {g: sorted(v)[0] for g, v in symd.items()})


def _py2_str(v) -> str:
    return py2_str_float(v) if isinstance(v, float) else str(v)


def distance_r_script(alldist: Sequence, geneset_dists: Sequence[Sequence], label: Sequence[str], name: str) -> str:
    """``Up_Down_distance.write_R_code``, verbatim (values printed with py2 ``str``)."""
    s = _py2_str
    r = '\n'
    r += 'options(warn = -1)\n'
    r += 'cr <- colorRampPalette(col=c("#C8524D", "#BDD791", "#447CBE", "#775A9C"), bias=1)\n'
    r += 'col <- cr(2)\n'
    r += 'dist <- list()\n'
    bg = 'd <- as.numeric(c(%s' % s(alldist[0])
    for i in range(len(alldist) - 2):
        bg += ',%s' % s(alldist[i + 1])
    bg += ',%s))\n' % s(alldist[-1])
    r += bg
    r += "bg <- d\n"
    r += "bg[bg == 'NA'] <- NA\n"
    for l in range(len(label)):
        g = geneset_dists[l]
        group = 'd <- as.numeric(c(%s' % s(g[0])
        for j in range(len(g) - 2):
            group += ',%s' % s(g[j + 1])
        group += ',%s))\n' % s(g[-1])
        r += group
        r += 'dist[["%s"]] <- d\n' % label[l]
    r += "\n"
    r += "vmax <- max(bg)\n"
    r += "uplimit <- round(vmax) + 1\n"
    r += "\n"
    r += "breaks <- seq(0, uplimit, by = 0.05)\n"
    r += "hs <- list()\n"
    for i in range(len(label)):
        r += 'd <- as.vector(na.omit(dist[["%s"]]))\n' % label[i]
        r += 'd <- d[d >= 0 & d <= uplimit]\n'
        r += 'h <- hist(d, breaks = breaks, plot = FALSE)\n'
        r += 'hs[["%s"]] <- h\n' % label[i]
    r += "dbg <- as.vector(na.omit(bg))\n"
    r += "dbg <- dbg[dbg >= 0 & dbg <= uplimit]\n"
    r += "hbg <- hist(dbg, breaks=breaks, plot=FALSE)\n"
    r += "\n"
    r += "x <- h$mids\n"
    r += "chs <- list()\n"
    for i in label:
        r += 'c <- 100*cumsum(hs[["%s"]]$count)/sum(hs[["%s"]]$count)\n' % (i, i)
        r += 'chs[["%s"]] <- c\n' % i
    r += 'cbg <- 100* cumsum(hbg$count)/sum(hbg$count)\n'
    r += "\n"
    r += "p_values <- list()\n"
    for i in label:
        r += 'd <- as.vector(na.omit(dist[["%s"]]))\n' % i
        r += 'd <- d[d >= 0 & d <= uplimit]\n'
        r += 'ks <- ks.test(jitter(d), jitter(dbg), alternative = "greater")\n'
        r += 'p_values[["%s"]] <- ks$p.value\n' % i
    r += "\n"
    r += "ps = as.matrix(p_values)\n"
    r += "write.table(ps, file = '%s_pvalues.txt', sep = '\t', col.names = F)\n" % name
    r += 'pdf("%s_function_prediction.pdf", height = 6, width = 6)\n' % name
    r += ('plot(x, cbg, type="l", lty=2, lwd=2, col="black", xlab="Rank of genes based on log(10) distance '
          'to nearest peak", ylab="Cumulative Fraction of Genes%%", main="%s Activating/Repressive Function '
          'Prediction", xlim=c(0, uplimit), ylim=c(0, 100))\n' % name)
    r += "\n"
    r += "l <- c()\n"
    for i in range(len(label)):
        r += 'lines(x, chs[["%s"]], lty=1, lwd=2, col=col[%d])\n' % (label[i], i + 1)
        r += 'l <- c(l, paste("%s (", format(p_values[["%s"]], digits=3), ")", sep=""))\n' % (label[i], label[i])
    r += "legend('topleft', legend=l, col=col, pch=15)\n"
    r += "dev.off()"
    return r


def distance_test(peakfile: str, reference: str, notdiff: Sequence[str], up_list: Sequence[str],
                  down_list: Sequence[str], name: str, gname2: bool, rscript_bin: Optional[str]) -> FunctionResult:
    """``Up_Down_distance.distrun``; p-values come from R (the test jitters with R's RNG)."""
    refd, symd = nearest_distances(peakfile, reference)
    dist = symd if gname2 else refd
    bgdist = [dist[g] for g in notdiff if g in dist]
    genesets = [py2_set_list(up_list), py2_set_list(down_list)]
    geneset_dists = [[dist[g] for g in gs if g in dist] for gs in genesets]
    rscript = distance_r_script(bgdist, geneset_dists, LABELS, name)
    if not rscript_bin:
        raise RuntimeError("--method distance needs Rscript on PATH (the test uses R's jitter())")
    with tempfile.TemporaryDirectory(prefix='beta_r_') as tmp:
        rfile = os.path.join(tmp, 'test.R')
        with open(rfile, 'w') as fh:
            fh.write(rscript)
        subprocess.run([rscript_bin, rfile], cwd=tmp, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        pvals = []
        with open(os.path.join(tmp, '%s_pvalues.txt' % name)) as fh:
            for line in fh:
                f = line.strip().split('\t')
                if len(f) == 2:
                    pvals.append((f[0].strip('"'), float(f[1])))
    return FunctionResult(pvals, rscript, 'distance')


# --------------------------------------------------------------------------------------------
# plot
# --------------------------------------------------------------------------------------------

def render_pdf(rscript: str, name: str, outdir: str, rscript_bin: Optional[str]) -> Optional[str]:
    """Run the R script in a scratch dir to draw ``<name>_function_prediction.pdf``."""
    if not rscript_bin:
        warn("Rscript not found: skipping %s_function_prediction.pdf" % name)
        return None
    with tempfile.TemporaryDirectory(prefix='beta_r_') as tmp:
        rfile = os.path.join(tmp, '%s_function_prediction.R' % name)
        with open(rfile, 'w') as fh:
            fh.write(rscript)
        subprocess.run([rscript_bin, rfile], cwd=tmp, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        pdf = os.path.join(tmp, '%s_function_prediction.pdf' % name)
        if os.path.exists(pdf):
            dst = os.path.join(outdir, os.path.basename(pdf))
            shutil.move(pdf, dst)
            return dst
    warn("R did not produce %s_function_prediction.pdf" % name)
    return None
