#!/usr/bin/env python3
import exact_tests
from fractions import Fraction
import math
import numpy as np
import pytest
import sys

DBL_MIN = sys.float_info.min


def assert_within_ulps(got, want_str, max_ulps):
    # want_str is the exact value to >= 25 significant digits, not just the
    # correctly rounded double: a tolerance below 1 ULP is only meaningful
    # relative to the exact value.
    want = Fraction(want_str)
    ulp = Fraction(math.ulp(float(want)))
    assert abs(Fraction(got) - want) <= Fraction(max_ulps) * ulp, (got, want_str)

# These test cases were scraped from
#   scipy/stats/tests/test_distributions.py
# Entries are of the form (k, M, n, N, p_want, rtol)
# rtol=1e-15 iff p_want from MPFR.
scipy_hypergeom_pmf_cases = [
    (2, 2500, 50, 500, 0.0010114963068932233, 1e-15),
    (0, 2, 1, 0, 1.0, 1e-15),
    # This corresponds to negative m21, which we don't support.
    # (1, 2, 1, 0, 0.0, 1e-11),
    (0, 2, 0, 2, 1.0, 1e-15),
    ]

# These test cases were scraped from
#   scipy/stats/tests/test_{discrete_distns,distributions}.py
# Entries are of the form (k, M, n, N, p_want, rtol)
scipy_hypergeom_cdf_cases = [
    (3, 10, 4, 5, 0.9761904761904762, 1e-15),
    (107, 10000, 3000, 215, 0.9999999997226765, 1e-15),
    (10, 10000, 3000, 215, 2.681682217692179e-21, 1e-15),
    ]
scipy_hypergeom_logcdf_cases = [
    # cdf value from R; scipy test only confirms this is in [0, 1]
    (30, 13397950, 4363, 12390, -1.3299429823231065e-17, 1e-15),
    (1, 1e7, 1e6, 5e4, -5273.335151655274, 1e-15),
    (40, 1600, 50, 300, -7.565148879228446e-23, 1e-15),
    (125, 1600, 250, 500, -4.242688459474099e-12, 1e-15),
    ]
scipy_hypergeom_sf_cases = [
    (25, 10000, 3000, 215, 0.9999999999052958, 1e-15),
    (125, 10000, 3000, 215, 1.4416781705752128e-18, 1e-15),
    (2e4, 9.9e4+1.1e5, 9.9e4, 3e4, 0, 1e-15),
    (2e4, 9.9e4+1.1e5, 9.9e4, 3.8e4, 1.9041533799868723e-114, 1e-15),
    (2e4, 9.9e4+1.1e5, 9.9e4, 3.9e4, 2.7526929495552316e-66, 1e-15),
    (2e4, 9.9e4+1.1e5, 9.9e4, 4e4, 4.931216734847038e-32, 1e-15),
    (2e4, 9.9e4+1.1e5, 9.9e4, 4.1e4, 8.265600830279146e-11, 1e-15),
    (2e4, 9.9e4+1.1e5, 9.9e4, 4.2e4, 0.12379043343026488, 1e-15),
    (2e4, 9.9e4+1.1e5, 9.9e4, 5e4, 1, 1e-15),
    # This corrresponds to negative m22.
    # (9, 1e5, 1e5, 10, 1, 1e-11),
    (9, 1e6, 1e5, 10, 9.995950678989679e-11, 1e-15),
    (9, 1e7, 1e5, 10, 9.99554584977487e-21, 1e-15),
    (9, 1e8, 1e5, 10, 9.995505367882052e-31, 1e-15),
    (9, 1e9, 1e5, 10, 9.995501319703058e-41, 1e-15),
    (9, 1e10, 1e5, 10, 9.99550091488526e-51, 1e-15),
    (9, 1e11, 1e5, 10, 9.995500874403482e-61, 1e-15),
    (9, 1e12, 1e5, 10, 9.995500870355304e-71, 1e-15),
    (9, 1e13, 1e5, 10, 9.995500869950486e-81, 1e-15),
    (9, 1e14, 1e5, 10, 9.995500869910004e-91, 1e-15),
    (9, 1e15, 1e5, 10, 9.995500869905956e-101, 1e-15),
    ]
scipy_hypergeom_logsf_cases = [
    (1e4, 1e7, 1e6, 5e4, -2239.771249920399, 1e-15),
    (1, 1600, 600, 300, -2.5665672697340586e-68, 1e-15),
    ]


def test_dhyper():
    for test_case in scipy_hypergeom_pmf_cases:
        p_got = exact_tests.hypergeom.pmf(test_case[0], test_case[1], test_case[2], test_case[3])
        lnp_got = exact_tests.hypergeom.logpmf(test_case[0], test_case[1], test_case[2], test_case[3])
        assert p_got == pytest.approx(test_case[4], rel=test_case[5], abs=DBL_MIN)
        assert math.exp(lnp_got) == pytest.approx(test_case[4], rel=test_case[5], abs=DBL_MIN)
    # Nov 2026 bugfix (post-0.10.0): hypergeom_ln_prob_loader()'s near-zero-log-probability
    # series (one cell 0, m12*m21/(m11+1) < 2^{-13}) used wrong terms after the
    # first.  (Pre-fix log-pmf relative errors were 4.8e-7, 1.9e-6, and
    # 5.6e-9.)  Expected values from 512-bit MPFR; the first also equals
    # log1p(-1/(2^20+2)).
    for (x, m, n, k, lnp_want, p_want) in [
            (0, 1, 2**20 + 1, 1, -9.536729521662212e-07, 0.9999990463275026),
            (0, 3, 2**20 + 2, 2, -5.72202952758491e-06, 0.9999942779868431),
            (0, 5, 10**9 + 7, 7, -3.49999997725e-08, 0.9999999650000009)]:
        assert exact_tests.dhyper(x, m, n, k, logp=True) == pytest.approx(lnp_want, rel=1e-15, abs=0)
        assert exact_tests.dhyper(x, m, n, k) == pytest.approx(p_want, rel=1e-15, abs=0)
    assert exact_tests.dhyper(1e9, 4e9, 7.999e9, 3e9) == pytest.approx(1.7179298149436094e-08, rel=1e-15, abs=0)
    assert exact_tests.dhyper(0, 0, 0, 0) == 1.0
    assert exact_tests.dhyper(2, 2, 2, 4) == 1.0
    # broadcast tests
    assert exact_tests.dhyper([[[0, 1, 2], [3, 4, 5]]], 11, 12, 10) == pytest.approx(np.array([[[5.7688979481952964e-05, 0.002115262581004942, 0.0237967040363056], [0.11422417937426686, 0.2665230852066227, 0.3198277022479472]]]), rel=1e-15, abs=0)
    assert exact_tests.hypergeom.pmf([0, 1, 2], [[4], [5]], 2, 2) == pytest.approx(np.array([[0.16666666666666666, 0.6666666666666666, 0.16666666666666666], [0.3, 0.6, 0.1]]), rel=1e-15, abs=0)
    assert exact_tests.hypergeom.pmf([0, 1, 2], [4, 5, 6], 2, 2) == pytest.approx(np.array([0.16666666666666666, 0.6, 0.06666666666666667]), rel=1e-15, abs=0)
    # todo: test exception-throwing cases


def test_phyper():
    for test_case in scipy_hypergeom_cdf_cases:
        p_got = exact_tests.hypergeom.cdf(test_case[0], test_case[1], test_case[2], test_case[3])
        assert p_got == pytest.approx(test_case[4], rel=test_case[5], abs=DBL_MIN)
    for test_case in scipy_hypergeom_logcdf_cases:
        lnp_got = exact_tests.hypergeom.logcdf(test_case[0], test_case[1], test_case[2], test_case[3])
        assert lnp_got == pytest.approx(test_case[4], rel=test_case[5], abs=DBL_MIN)
    for test_case in scipy_hypergeom_sf_cases:
        p_got = exact_tests.hypergeom.sf(test_case[0], test_case[1], test_case[2], test_case[3])
        assert p_got == pytest.approx(test_case[4], rel=test_case[5], abs=DBL_MIN)
    for test_case in scipy_hypergeom_logsf_cases:
        lnp_got = exact_tests.hypergeom.logsf(test_case[0], test_case[1], test_case[2], test_case[3])
        assert lnp_got == pytest.approx(test_case[4], rel=test_case[5], abs=DBL_MIN)
    for approx in [False, True]:
        tol = 1e-15
        if approx:
            # this can scale with sqrt(M).
            tol = 1e-10
        assert exact_tests.phyper(1e9, 4e9, 7.999e9, 3e9, approx=approx) == pytest.approx(9.686381892010733e-05, rel=tol, abs=0)
        assert exact_tests.phyper(0, 0, 0, 0, approx=approx) == 1.0
        assert exact_tests.phyper(2, 2, 2, 4, approx=approx) == 1.0
        # 0.9.2 bugfix
        assert exact_tests.phyper(1e3, 1e3+167, 1e8+1e3, 1e8+1e3, approx=approx, logp=True) == pytest.approx(-1433.6513816770455, rel=tol, abs=0)
        # broadcast tests
        assert exact_tests.phyper([[[0, 1, 2], [3, 4, 5]]], 11, 12, 10) == pytest.approx(np.array([[[5.7688979481952964e-05, 0.002172951560486895, 0.02596965559679249], [0.14019383497105936, 0.4067169201776821, 0.7265446224256293]]]), rel=tol, abs=0)
        assert exact_tests.hypergeom.cdf([0, 1, 2], [[4], [5]], 2, 2) == pytest.approx(np.array([[0.16666666666666666, 0.8333333333333334, 1], [0.3, 0.9, 1]]), rel=tol, abs=0)
        assert exact_tests.hypergeom.cdf([0, 1, 2], [4, 5, 6], 2, 2) == pytest.approx(np.array([0.16666666666666666, 0.9, 1]), rel=tol, abs=0)
        # todo: test exception-throwing cases
    # Results ~2^{-1021}, where dd_real low words are subnormal.  Before a Nov
    # 2026 fix (post-0.10.0), these cases had 0.72-0.75 ULP error; they are
    # now correctly rounded.  We only check the 1 ULP guarantee here.  Exact
    # values from 512-bit MPFR.  The first two cases exercise the
    # right-tail-only code path, the last two the left/right-sum ratio path.
    for (x, m, n, k, lnp_exact) in [
            (11683, 20132, 18274, 18800, "-4.723676168759400169061696e-308"),
            (11781, 34140, 11329, 13662, "-5.253471652039194065566436e-308"),
            (1839, 4324, 2959, 2003, "-8.735114072024056183728513e-308"),
            (924, 6187, 10551, 1013, "-8.258777581729273585388531e-308")]:
        assert_within_ulps(exact_tests.phyper(x, m, n, k, logp=True), lnp_exact, 1)


def test_qhyper():
    for test_case in scipy_hypergeom_cdf_cases:
        # Precise inversion of hypergeom.cdf().
        # Ok for a future scipy_hypergeom_cdf_cases entry to fail this test and
        # be exempted (e.g. we could define
        # scipy_hypergeom_invertible_cdf_cases to be subslice of
        # scipy_hypergeom_cdf_cases in the future), as long as there is a good
        # reason for precise inversion to fail and that reason is documented
        # (e.g. there are multiple values of x for which cdf(x, ...) yields the
        # same float64 pval, and the test case doesn't cover the smallest such
        # x).
        pval = exact_tests.hypergeom.cdf(test_case[0], test_case[1], test_case[2], test_case[3])
        assert test_case[0] == exact_tests.hypergeom.ppf(pval, test_case[1], test_case[2], test_case[3])
        if pval < 1.0:
            assert test_case[0] + 1 == exact_tests.hypergeom.ppf(pval * (1 + 0.5 ** 52), test_case[1], test_case[2], test_case[3])
    for test_case in scipy_hypergeom_logcdf_cases:
        ln_pval = exact_tests.hypergeom.logcdf(test_case[0], test_case[1], test_case[2], test_case[3])
        # scipy interface doesn't include inverse-logcdf, so we explicitly
        # convert to R-style parameters here.
        r_m = test_case[3]
        r_n = test_case[1] - test_case[3]
        r_k = test_case[2]
        assert test_case[0] == exact_tests.qhyper(ln_pval, r_m, r_n, r_k, logp=True)
        if ln_pval < 0.0:
            assert test_case[0] + 1 == exact_tests.qhyper(ln_pval * (1 - 0.5 ** 52), r_m, r_n, r_k, logp=True)
    assert exact_tests.qhyper(0, 0, 0, 0) == 0
    assert exact_tests.qhyper(1, 0, 0, 0) == 0
    assert exact_tests.qhyper(0, 2, 2, 4) == 2
    assert exact_tests.qhyper(1, 2, 2, 4) == 2
    assert exact_tests.qhyper(0, 1, 1, 1, logp=True) == 1
    assert exact_tests.qhyper(-0.1, 1, 1, 1, logp=True) == 1
    # Upper tail with tiny q (isf used to compute 1 - q).  scipy-style
    # parameters: M = total, n = white, N = draws.
    assert exact_tests.hypergeom.isf(1e-17, 1000, 500, 300) == 211
    assert exact_tests.hypergeom.isf(1e-20, 1000, 500, 300) == 216
    for k in [200, 220, 240]:
        sf = exact_tests.hypergeom.sf(k, 1000, 500, 300)
        assert exact_tests.hypergeom.isf(sf, 1000, 500, 300) == k
    # Boundary targets (ppf(1.0) used to return 209, and isf(1.0) hung).
    assert exact_tests.hypergeom.ppf(1.0, 1000, 500, 300) == 300
    assert exact_tests.hypergeom.isf(1.0, 1000, 500, 300) == 0
    assert exact_tests.hypergeom.isf(0.0, 1000, 500, 300) == 300
    assert exact_tests.qhyper(1.0, 7000, 30, 7010) == 7000
    # broadcast tests
    np.testing.assert_array_equal(exact_tests.qhyper([[[0, 0.2, 0.4], [0.6, 0.8, 1]]], 13, 13, 13), np.array([[[0, 5, 6], [7, 8, 13]]]))
    np.testing.assert_array_equal(exact_tests.hypergeom.ppf([0, 0.5, 1], 27, 13, [[12], [13]]), np.array([[0, 6, 12], [0, 6, 13]]))
    np.testing.assert_array_equal(exact_tests.hypergeom.ppf([0.1, 0.5, 0.9], [25, 27, 29], 13, [[12], [13]]), np.array([[5, 6, 7], [5, 6, 8]]))
