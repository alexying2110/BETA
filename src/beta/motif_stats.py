"""Motif enrichment statistics: original ``Motif_Scan.statistical_test`` (``motif_scan.py``).

For every motif the original wrote a small R script and ran ``Rscript`` two or three times
(``os.popen`` was called repeatedly), i.e. thousands of R start-ups per run. Here the same Welch
t-tests are computed in Python. What the original consumed was R's *printed* output (7
significant digits), which it then re-formatted with ``%.2f`` / ``%.2e``; we reproduce that
double rounding. R errors (too few observations, constant data) produced no output, which the
original mapped to p = 1000, t = 0; NaN results map the same way.
"""
from __future__ import annotations

import math
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy import stats


def _r_mean(x: np.ndarray) -> float:
    """R's ``mean``: sum/n refined by the mean of the residuals (R accumulates in long double;
    numpy's pairwise summation is accurate to ~1e-16 relative, far below the 7 printed digits)."""
    n = len(x)
    s = float(np.sum(x)) / n
    if math.isfinite(s):
        s += float(np.sum(x - s)) / n
    return s


def _r_var(x: np.ndarray, m: float) -> float:
    d = x - m
    return float(np.dot(d, d)) / (len(x) - 1)


class RTestError(Exception):
    """t.test() would have stopped with an error (R printed nothing)."""


def welch(x: Sequence[float], y: Sequence[float]) -> Tuple[float, float]:
    """R ``t.test(x, y)`` (Welch): returns (t, df), raising RTestError where R stops."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    nx, ny = len(x), len(y)
    if nx < 2:
        raise RTestError("not enough 'x' observations")
    if ny < 2:
        raise RTestError("not enough 'y' observations")
    mx, my = _r_mean(x), _r_mean(y)
    vx, vy = _r_var(x, mx), _r_var(y, my)
    sx = math.sqrt(vx / nx)
    sy = math.sqrt(vy / ny)
    stderr = math.sqrt(sx ** 2 + sy ** 2)
    with_nan = False
    try:
        df = stderr ** 4 / (sx ** 4 / (nx - 1) + sy ** 4 / (ny - 1))
    except ZeroDivisionError:
        df = float('nan')
        with_nan = True
    if stderr < 10 * 2.220446049250313e-16 * max(abs(mx), abs(my)):
        raise RTestError("data are essentially constant")
    try:
        t = (mx - my) / stderr
    except ZeroDivisionError:
        t = float('nan') if mx == my else math.copysign(float('inf'), mx - my)
    return t, df


def _pt_upper(t: float, df: float) -> float:
    if math.isnan(t) or math.isnan(df):
        return float('nan')
    return float(stats.t.sf(t, df))


def r_print7(v: float) -> str:
    """The number as R's ``print`` shows it with the default 7 significant digits."""
    if math.isnan(v):
        return 'NaN'
    if math.isinf(v):
        return 'Inf' if v > 0 else '-Inf'
    return '%.7g' % v


def _finish(p: float, t: float) -> Tuple[str, str]:
    """Original post-processing: NaN -> (1000, 0), then '%.2f' t-score and '%.2e' p-value."""
    ps, ts = r_print7(p), r_print7(t)
    pv = 1000.0 if ps == 'NaN' else float(ps)
    tv = 0.0 if ts == 'NaN' else float(ts)
    return "%.2f" % tv, "%.2e" % pv


ERROR_RESULT = ("%.2f" % 0, "%.2e" % 1000)


def middle_vs_flanks(left: Sequence[float], middle: Sequence[float], right: Sequence[float]) -> Tuple[str, str]:
    """``t.test(middle, left, "greater")`` and ``t.test(middle, right, "greater")``;
    p = max of the two, t = min of the two. Returns formatted (tscore, pvalue)."""
    try:
        tl, dfl = welch(middle, left)
        tr, dfr = welch(middle, right)
    except RTestError:
        return ERROR_RESULT
    pl, pr = _pt_upper(tl, dfl), _pt_upper(tr, dfr)
    # R's max()/min() propagate NaN
    p = float('nan') if (math.isnan(pl) or math.isnan(pr)) else max(pl, pr)
    t = float('nan') if (math.isnan(tl) or math.isnan(tr)) else min(tl, tr)
    return _finish(p, t)


def two_sided(x: Sequence[float], y: Sequence[float]) -> Tuple[str, str]:
    """``t.test(middle1, middle2)`` (two-sided Welch). Returns formatted (tscore, pvalue)."""
    try:
        t, df = welch(x, y)
    except RTestError:
        return ERROR_RESULT
    if math.isnan(t) or math.isnan(df):
        p = float('nan')
    else:
        p = float(2 * stats.t.cdf(-abs(t), df))
    return _finish(p, t)


def parse_misp_all(path: str) -> Dict[str, List[str]]:
    """Read a ``misp ... all`` output: motif ID -> list of per-sequence max scores (strings).

    Insertion order follows the file (the motif database order)."""
    with open(path) as fh:
        lines = fh.readlines()
    out: Dict[str, List[str]] = {}
    for i, line in enumerate(lines):
        if line.startswith('@'):
            key = line.strip().split('\t')[0].split(':')[1]
            scoreline = lines[i + 2].strip().split(',')[:-1]
            out.setdefault(key, []).append([s.split('(')[0] for s in scoreline])
    return out
