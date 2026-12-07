#!/usr/bin/env python3
"""
Reference two-sided Fisher 2x2 p-values for large tables.

Reads "tag m11 m12 m21 m22" lines and writes
  tag m11 m12 m21 m22 L R ties methods p lnp pmid lnpmid
where the p-value is the total probability of the tables (with the observed
margins) no more probable than the observed one, and the mid-p value counts
tables exactly as probable as the observed one with weight 1/2.  Values are
40-digit decimals.

With X = m11, the tables counted are X <= L and X >= R.  The observed table
is L or R; the other boundary is found by bisection on the far side of the
mode, comparing log-probabilities in arb at ~2 bitlen(N) + 200 bits (and
600 more bits to confirm an exact tie).  The tails P(X <= L) and P(X >= R)
come from ../phyper_huge_n/phyper_huge_n_ref.py (arb summation, or the
independent mpmath implementation of the uniform expansion at J = 6,
flagged "exp?" if its cross-checks fail).  L/R are "-" when that tail is
empty; "methods" gives the method used for each tail.
"""
import argparse
import os
import sys
from multiprocessing import Pool

import flint
from flint import arb
from mpmath import mp, mpf

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.normpath(os.path.join(HERE, '..', 'phyper_huge_n')))
import phyper_huge_n_ref as phr  # noqa: E402


def ln_pmf(x, m, n, k):
    return phr.ln_pmf(x, m, n, k)


def cmp_pmf(x, lp_obs, m, n, k, x_obs, prec):
    """Sign of pmf(x) - pmf(x_obs): 1, 0 (exact tie), or -1."""
    flint.ctx.prec = prec
    d = ln_pmf(x, m, n, k) - lp_obs
    if d > 0:
        return 1
    if d < 0:
        return -1
    flint.ctx.prec = prec + 600
    d = ln_pmf(x, m, n, k) - ln_pmf(x_obs, m, n, k)
    flint.ctx.prec = prec
    if d > 0:
        return 1
    if d < 0:
        return -1
    return 0


def tails(q, m, n, k):
    """(P_lower, P_upper, lnP_lower, lnP_upper, method) at q, as mpf."""
    f = phr.compute(f"t {q} {m} {n} {k}").split()
    method = f[5]
    vals = [mpf(x) if x not in ("-inf",) else mpf('-inf') for x in f[6:10]]
    return vals + [method]


def compute(line):
    f = line.split()
    tag = f[0]
    m11, m12, m21, m22 = (int(float(x)) for x in f[1:5])
    m = m11 + m21
    n = m12 + m22
    k = m11 + m12
    N = m + n
    lo = max(0, k - n)
    hi = min(k, m)
    prec = 2 * N.bit_length() + 200
    flint.ctx.prec = prec
    mp.prec = 300
    lp_obs = ln_pmf(m11, m, n, k)
    # pmf(x+1)/pmf(x) = (m - x)(k - x) / ((x + 1)(n - k + x + 1)).
    up = (m12 * m21) > ((m11 + 1) * (m22 + 1))
    down = (m11 * m22) > ((m12 + 1) * (m21 + 1))
    ties = 1
    methods = []
    if not up and not down:
        # Observed table is a mode.  Neighbor ties are exact rational ties.
        if (m12 * m21) == ((m11 + 1) * (m22 + 1)):
            ties += 1
        if (m11 * m22) == ((m12 + 1) * (m21 + 1)):
            ties += 1
        L = R = None
        p = mpf(1)
        methods = ["mode"]
    else:
        if up:
            # Near tail X <= m11; far boundary R = min x > m11 with
            # pmf(x) <= pmf(obs).
            L = m11
            if cmp_pmf(hi, lp_obs, m, n, k, m11, prec) > 0:
                R = None
            else:
                a, b = m11, hi  # pmf(a) >= ... ; invariant: cmp(b) <= 0
                # Move a to the far side: anything in (m11, mode] is more
                # probable than obs.
                while b - a > 1:
                    mid = (a + b) // 2
                    if mid > m11 and cmp_pmf(mid, lp_obs, m, n, k, m11, prec) <= 0 and not _before_mode(mid, m, n, k):
                        b = mid
                    else:
                        a = mid
                R = b
        else:
            R = m11
            if cmp_pmf(lo, lp_obs, m, n, k, m11, prec) > 0:
                L = None
            else:
                a, b = lo, m11  # invariant: cmp(a) <= 0
                while b - a > 1:
                    mid = (a + b) // 2
                    if mid < m11 and cmp_pmf(mid, lp_obs, m, n, k, m11, prec) <= 0 and _before_mode(mid, m, n, k):
                        a = mid
                    else:
                        b = mid
                L = a
        far = R if up else L
        if far is not None and cmp_pmf(far, lp_obs, m, n, k, m11, prec) == 0:
            ties += 1
        p = mpf(0)
        if L is not None:
            pl, _, _, _, meth = tails(L, m, n, k)
            p += pl
            methods.append(meth)
        else:
            methods.append("-")
        if R is not None:
            _, pu, _, _, meth = tails(R - 1, m, n, k)
            p += pu
            methods.append(meth)
        else:
            methods.append("-")
    flint.ctx.prec = prec
    pmf_obs = mpf(phr.fmt((lp_obs).exp()))
    pmid = p - (ties * pmf_obs) / 2
    if p > 1:
        p = mpf(1)
    out = [tag] + f[1:5] + ["-" if L is None else str(L), "-" if R is None else str(R),
                            str(ties), ",".join(methods)]
    vals = []
    for v in (p, pmid):
        vals.append(mp.nstr(v, 40, min_fixed=1, max_fixed=0))
        vals.append("0" if v == 1 else mp.nstr(mp.log(v), 40, min_fixed=1, max_fixed=0))
    return " ".join(out + vals)


def _before_mode(x, m, n, k):
    """True iff pmf(x + 1) > pmf(x), i.e. x is left of the mode."""
    return (m - x) * (k - x) > (x + 1) * (n - k + x + 1)


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('-j', '--jobs', type=int, default=os.cpu_count())
    args = parser.parse_args()
    lines = [x for x in sys.stdin.read().splitlines() if x.strip()]
    with Pool(args.jobs) as pool:
        for res in pool.imap(compute, lines, chunksize=2):
            print(res, flush=True)


if __name__ == '__main__':
    main()
