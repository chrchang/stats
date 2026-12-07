#!/usr/bin/env python3
"""
Reference two-sided Fisher 2x3 p-values, for checking Fisher23P() /
Fisher2xkP() on large tables.

Reads "tag m11 m12 m13 m21 m22 m23" lines and writes
  tag m11 m12 m13 m21 m22 m23 ranks lnp lnpmid
with 40-digit log-p-values.

Decomposition: for each rank (fixed m13 = t), the 2x3 probability factors as
P(m13 = t) * h_t(m11), where h_t is the rank's 2x2 hypergeometric pmf.  The
tables no more probable than the observed one are those with
log h_t(m11) <= log P(observed) - log P(m13 = t); since h_t is unimodal, they
form a lower tail m11 <= L_t and an upper tail m11 >= R_t, found by bisection
on arb log-probabilities (~2 bitlen(N) + 200 bits; ties confirmed with 600
more bits).  The tails come from ../phyper_huge_n/phyper_huge_n_ref.py
(arb summation for these sizes).  Starting from the modal rank, once a rank
is entirely no more probable than the observed table, so are all further
ranks in that direction (the per-rank maximum is log-concave in t), and
their total is a tail of the hypergeometric distribution of m13.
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

PREC = 300


def lbinom(a, b):
    return phr.lbinom(a, b)


def tails(q, m, n, k):
    f = phr.compute(f"t {q} {m} {n} {k}").split()
    return mpf(f[6]), mpf(f[7])  # P(X <= q), P(X > q)


class Table:
    def __init__(self, cells):
        self.m11, self.m12, self.m13, self.m21, self.m22, self.m23 = cells
        self.r1 = self.m11 + self.m12 + self.m13
        self.c1 = self.m11 + self.m21
        self.c2 = self.m12 + self.m22
        self.c3 = self.m13 + self.m23
        self.N = self.r1 + self.m21 + self.m22 + self.m23
        self.prec = max(PREC, 2 * self.N.bit_length() + 200)

    def ln_rank(self, t):
        # log P(m13 = t)
        return lbinom(self.c3, t) + lbinom(self.c1 + self.c2, self.r1 - t) - lbinom(self.N, self.r1)

    def ln_h(self, t, x):
        k = self.r1 - t
        return lbinom(self.c1, x) + lbinom(self.c2, k - x) - lbinom(self.c1 + self.c2, k)

    def ln_full(self, t, x):
        return self.ln_rank(t) + self.ln_h(t, x)

    def cmp(self, t, x, lp_obs):
        """Sign of P(table) - P(observed)."""
        flint.ctx.prec = self.prec
        d = self.ln_full(t, x) - lp_obs
        if d > 0:
            return 1
        if d < 0:
            return -1
        flint.ctx.prec = self.prec + 600
        d = self.ln_full(t, x) - self.ln_full(self.m13, self.m11)
        flint.ctx.prec = self.prec
        return 1 if d > 0 else (-1 if d < 0 else 0)


def rank_contrib(tb, t, lp_obs):
    """Returns (sum of probabilities of the rank's tables no more probable
    than the observed one, tie count, rank_is_full)."""
    k = tb.r1 - t
    m, n = tb.c1, tb.c2
    lo = max(0, k - n)
    hi = min(k, m)
    mode = ((k + 1) * (m + 1)) // (m + n + 2)
    mode = min(max(mode, lo), hi)
    c_mode = tb.cmp(t, mode, lp_obs)
    flint.ctx.prec = tb.prec
    p_rank = mpf(phr.fmt(tb.ln_rank(t).exp()))
    if c_mode <= 0:
        # Every table in the rank qualifies.  Ties: the mode, and possibly
        # an adjacent table with the same probability.
        ties = 0
        if c_mode == 0:
            ties = 1
            for x in (mode - 1, mode + 1):
                if lo <= x <= hi and tb.cmp(t, x, lp_obs) == 0:
                    ties += 1
        return p_rank, ties, True
    total = mpf(0)
    ties = 0
    # Lower tail: largest x < mode with cmp <= 0.
    if tb.cmp(t, lo, lp_obs) <= 0:
        a, b = lo, mode  # cmp(a) <= 0 < cmp(b)
        while b - a > 1:
            mid = (a + b) // 2
            if tb.cmp(t, mid, lp_obs) <= 0:
                a = mid
            else:
                b = mid
        ties += (tb.cmp(t, a, lp_obs) == 0)
        pl, _ = tails(a, m, n, k)
        total += pl
    if tb.cmp(t, hi, lp_obs) <= 0:
        a, b = mode, hi  # cmp(a) > 0 >= cmp(b)
        while b - a > 1:
            mid = (a + b) // 2
            if tb.cmp(t, mid, lp_obs) <= 0:
                b = mid
            else:
                a = mid
        ties += (tb.cmp(t, b, lp_obs) == 0)
        _, pu = tails(b - 1, m, n, k)
        total += pu
    return p_rank * total, ties, False


def compute(line):
    f = line.split()
    tag = f[0]
    tb = Table([int(x) for x in f[1:7]])
    mp.prec = 300
    flint.ctx.prec = tb.prec
    lp_obs = tb.ln_full(tb.m13, tb.m11)
    t_lo = max(0, tb.r1 - (tb.c1 + tb.c2))
    t_hi = min(tb.c3, tb.r1)
    t_mode = min(max(((tb.r1 + 1) * (tb.c3 + 1)) // (tb.N + 2), t_lo), t_hi)
    p = mpf(0)
    ties = 0
    ranks = 0
    # Downward from the mode (inclusive), then upward.
    for direction in (-1, 1):
        t = t_mode if direction == -1 else t_mode + 1
        while t_lo <= t <= t_hi:
            contrib, tie, full = rank_contrib(tb, t, lp_obs)
            ranks += 1
            p += contrib
            ties += tie
            if full:
                # All further ranks in this direction: marginal tail of m13
                # ~ hypergeometric(q, m=c3, n=c1+c2, k=r1).
                if direction == -1 and t > t_lo:
                    pl, _ = tails(t - 1, tb.c3, tb.c1 + tb.c2, tb.r1)
                    p += pl
                elif direction == 1 and t < t_hi:
                    _, pu = tails(t, tb.c3, tb.c1 + tb.c2, tb.r1)
                    p += pu
                break
            t += direction
    mp.prec = 300
    flint.ctx.prec = tb.prec
    pmf_obs = mpf(phr.fmt(lp_obs.exp()))
    pmid = p - ties * pmf_obs / 2
    out = [tag] + f[1:7] + [str(ranks), str(ties)]
    for v in (p, pmid):
        out.append("0" if v >= 1 else mp.nstr(mp.log(v), 40, min_fixed=1, max_fixed=0))
    return " ".join(out)


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('-j', '--jobs', type=int, default=os.cpu_count())
    args = parser.parse_args()
    lines = [x for x in sys.stdin.read().splitlines() if x.strip()]
    with Pool(args.jobs) as pool:
        for res in pool.imap(compute, lines, chunksize=1):
            print(res, flush=True)


if __name__ == '__main__':
    main()
