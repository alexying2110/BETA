"""KS and t-test re-implementations (reference values printed by R 4.0.3)."""
import math

import pytest

from beta.function_test import ks_greater_pvalue
from beta.motif_stats import middle_vs_flanks, two_sided


def test_ks_greater_matches_r_formula():
    x = [1, 2, 2, 3, 5, 8]
    y = [2, 4, 4, 6, 7, 9, 10, 11]
    # R 4.0.3: ks.test(x, y, alternative="greater")$p.value (ties -> asymptotic)
    m, n = len(x), len(y)
    d = 4 / 6 - 1 / 8  # D+ at value 3: F_x = 4/6, F_y = 1/8
    assert ks_greater_pvalue(x, y) == pytest.approx(math.exp(-2 * m * n / (m + n) * d ** 2), rel=1e-14)
    assert ks_greater_pvalue(x, y) == pytest.approx(0.13373370105472929, rel=1e-12)  # printed by R 4.0.3


def test_t_errors_map_to_1000():
    assert middle_vs_flanks([1.0], [1.0, 2.0], [1.0, 3.0]) == ('0.00', '1.00e+03')
    assert two_sided([0.0, 0.0, 0.0], [0.0, 0.0]) == ('0.00', '1.00e+03')  # NaN result


def test_welch_two_sided_known():
    # R 4.0.3: t.test(c(1,2,3,4), c(2,4,6,8,10)) -> t = -2.251436, p = 0.06913359 (Welch)
    t, p = two_sided([1, 2, 3, 4], [2, 4, 6, 8, 10])
    assert t == '-2.25'
    assert p == '6.91e-02'
