#!/usr/bin/env python3
"""
Reference values for phyper() with huge populations (m + n up to 2^901).

Reads "tag q m n k" lines (R phyper() parameterization: X = white balls
among k drawn from m white and n black; floats in any Python-parsable
form, all integer-valued), and writes
  tag q m n k method P_lower P_upper lnP_lower lnP_upper
                     Pmid_lower Pmid_upper lnPmid_lower lnPmid_upper
where P_lower = P(X <= q), P_upper = P(X > q), and the midp versions move
half of P(X = q) to the other side.  Values are 40-digit decimals (or
"0"/"-inf"/"1").

Methods:
  sum    arb ball arithmetic: lgamma-based log-likelihood at the start
         point (precision ~bitlen(m+n) + 160 bits), then summation of the
         smaller tail with exact term ratios and a geometric remainder
         bound.  Used whenever the predicted number of terms is < 2e5.
  exp    the uniform asymptotic expansion as implemented independently, in
         mpmath, in hypergeom_paper/dev/derive/stable.py, at J = 6 (saddle at
         q + 1/2; truncation error ~V^-7, with V >= 1e8 here).  The working
         precision is 300 + 16 log2(1/|t|) bits, since the pole terms cancel
         to ~|t|^(p+1); the result is cross-checked against J = 6 at 256
         more bits (2^-110) and J = 5 (2^-90), and flagged "exp?" if either
         check fails.
P(X = q) always comes from arb.
"""
import argparse
import math
import os
import sys
from multiprocessing import Pool

import flint
from flint import arb
from mpmath import mp, mpf

HERE = os.path.dirname(os.path.abspath(__file__))
STABLE_DIR = os.path.normpath(os.path.join(HERE, '..', '..', '..', 'hypergeom_paper', 'dev', 'derive'))

SUM_MAX_TERMS = 200000


def lbinom(a, b):
    a = arb(a)
    b = arb(b)
    return (a + 1).lgamma() - (b + 1).lgamma() - (a - b + 1).lgamma()


def ln_pmf(q, m, n, k):
    return lbinom(m, q) + lbinom(n, k - q) - lbinom(m + n, k)


def fmt(x):
    """arb or mpf -> 40-digit string."""
    if isinstance(x, arb):
        if x == 0:
            return "0"
        return x.mid().str(40, radius=False)
    if x == 0:
        return "0"
    if x == mpf('-inf'):
        return "-inf"
    return mp.nstr(x, 40, min_fixed=1, max_fixed=0)


def tail_sum(q, m, n, k, upper, eps_bits):
    """Sum of pmf(j)/pmf(start), start = q (lower) or q + 1 (upper), over
    the tail; returns (start, sum) or (None, 0) for an empty tail."""
    lo = max(0, k - n)
    hi = min(k, m)
    if upper:
        start = q + 1
        if start > hi:
            return None, arb(0)
    else:
        start = q
        if start < lo:
            return None, arb(0)
    s = arb(1)
    term = arb(1)
    j = start
    eps = arb(2) ** (-eps_bits)
    nterms = 0
    while True:
        a, b, c, d = j, m - j, k - j, n - k + j
        if upper:
            if b == 0 or c == 0:
                break
            r = arb(b * c) / arb((a + 1) * (d + 1))
            j += 1
        else:
            if a == 0 or d == 0:
                break
            r = arb(a * d) / arb((b + 1) * (c + 1))
            j -= 1
        term = term * r
        s = s + term
        nterms += 1
        if r < 1 and term * r < (1 - r) * s * eps:
            rem = term * r / (1 - r)
            s = s + arb(0, rem.upper())
            break
        if nterms > 4 * SUM_MAX_TERMS:
            raise RuntimeError("tail sum too long")
    return start, s


def predicted_terms(q, m, n, k):
    # Doubled shifted cells (exact ints).
    a2, b2, c2, d2 = 2 * q + 1, 2 * (m - q) - 1, 2 * (k - q) - 1, 2 * (n - k + q) + 1
    if min(b2, c2) <= 0:
        return 1, 0.0, 0.0
    with mp.workprec(600):
        V = float(2 / (mpf(4) / a2 + mpf(4) / b2 + mpf(4) / c2 + mpf(4) / d2))
        t = float(mp.log(mpf(a2) * d2 / (mpf(b2) * c2)))
    return 300.0 / (math.sqrt(t * t + 300.0 / V) + abs(t)) + 10, V, t


def compute(line):
    f = line.split()
    tag = f[0]
    q, m, n, k = (int(float(x)) for x in f[1:5])
    N = m + n
    prec_hi = max(256, N.bit_length() + 160)
    flint.ctx.prec = prec_hi
    mp.prec = 600
    lo = max(0, k - n)
    hi = min(k, m)
    out = [tag] + f[1:5]
    if q < lo or q >= hi:
        # P_lower is 0 or 1 (midp: still needs pmf at q == hi).
        if q < lo:
            vals = ["0", "1", "-inf", "0", "0", "1", "-inf", "0"]
        else:
            vals = ["1", "0", "0", "-inf"]
            if q == hi:
                lp = ln_pmf(q, m, n, k)
                flint.ctx.prec = 200
                hp = (lp.exp()) / 2
                vals += [fmt(1 - hp), fmt(hp), fmt((-hp).log1p()), fmt(lp - arb(2).log())]
            else:
                vals += ["1", "0", "0", "-inf"]
        return " ".join(out + ["edge"] + vals)
    lp = ln_pmf(q, m, n, k)
    est, V, t_shifted = predicted_terms(q, m, n, k)
    # Side of the (shifted) mean: same choice as the expansion.
    dev2 = 2 * (q * N - m * k) + N
    upper = dev2 > 0
    if V < 1e8 or est < SUM_MAX_TERMS:
        method = "sum"
        start, s = tail_sum(q, m, n, k, upper, 140)
        flint.ctx.prec = prec_hi
        if start is None:
            ln_t = None
        else:
            ln_t = (ln_pmf(start, m, n, k) if start != q else lp) + s.log()
    else:
        sys.path.insert(0, STABLE_DIR)
        from stable import tail as stable_tail
        # The pole terms of R_p cancel to ~|t|^(p+1) relative, so the working
        # precision must grow with log2(1/|t|).
        lt = -math.log2(abs(t_shifted)) if t_shifted != 0 else 60.0
        prec = int(300 + 16 * max(lt, 0.0))
        side6, v6 = stable_tail(N, m, k, q, 6, prec=prec, mid=True)
        _, v6b = stable_tail(N, m, k, q, 6, prec=prec + 256, mid=True)
        side5, v5 = stable_tail(N, m, k, q, 5, prec=prec, mid=True)
        assert side6 == side5 == ("upper" if upper else "lower")
        method = "exp"
        mp.prec = prec + 256
        if not (v6 > 0 and v6b > 0 and v5 > 0) or abs(v6 / v6b - 1) > mpf(2) ** -110 or abs(v6 / v5 - 1) > mpf(2) ** -90:
            method = "exp?"
        ln_t = arb(mp.nstr(mp.log(v6b), 200, min_fixed=1, max_fixed=0))
        mp.prec = 600
    flint.ctx.prec = prec_hi
    # Everything below in arb at prec_hi; tails as logs.
    half_ln2 = arb(2).log()
    ln_half_p = lp - half_ln2
    if ln_t is None:
        t = arb(0)
    else:
        t = ln_t.exp()
    hp = ln_half_p.exp()
    if upper:
        t_mid = t + hp
        ln_t_mid = (t_mid).log() if ln_t is None else ln_t + (1 + (ln_half_p - ln_t).exp()).log()
    else:
        t_mid = t - hp
        ln_t_mid = ln_t + (1 - (ln_half_p - ln_t).exp()).log()
    flint.ctx.prec = 200
    other = 1 - t
    other_mid = 1 - t_mid
    ln_other = (-t).log1p()
    ln_other_mid = (-t_mid).log1p()
    if upper:
        vals = [fmt(other), fmt(t), fmt(ln_other), "-inf" if ln_t is None else fmt(ln_t),
                fmt(other_mid), fmt(t_mid), fmt(ln_other_mid), fmt(ln_t_mid)]
    else:
        vals = [fmt(t), fmt(other), fmt(ln_t), fmt(ln_other),
                fmt(t_mid), fmt(other_mid), fmt(ln_t_mid), fmt(ln_other_mid)]
    return " ".join(out + [method] + vals)


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('-j', '--jobs', type=int, default=os.cpu_count())
    args = parser.parse_args()
    lines = [x for x in sys.stdin.read().splitlines() if x.strip()]
    with Pool(args.jobs) as pool:
        for res in pool.imap(compute, lines, chunksize=4):
            print(res, flush=True)


if __name__ == '__main__':
    main()
