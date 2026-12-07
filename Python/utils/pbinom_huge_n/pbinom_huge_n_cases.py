#!/usr/bin/env python3
"""
Writes "tag k n p" test cases for pbinom_huge_n_ref to stdout.

Sets (tags start with the set's letter, then log2(n)):
  e: n in [2^52, 2^900], p from 2^-920 to 1-1e-12 (including p = c/n), k at
     z-scores in [-200, 200] and near the support edges and the 2048 threshold
     used by PbinomHugeTail.
  s: n in [2^10, 2^52), to check that nothing regressed for ordinary n.
  d: subnormal and near-2^-924 p with n >= 2^52 and small k.

Note that once n*p exceeds ~2^106, sigma is smaller than the spacing of
doubles near n*p, so the nominal z-scores collapse onto k = n*p +- a few
ULPs; those cases are deep tails with |ln P| up to ~n*p*2^-106.
"""
import argparse
import math
import random


def k_set(n, p, zs, edges):
    mu = n * p
    sd = math.sqrt(n * p * (1 - p))
    ks = set()
    for z in zs:
        k = math.floor(mu + z * sd)
        if 0 <= k < n:
            ks.add(float(k))
    for kk in edges:
        for k in (kk, n - 1 - kk):
            if 0 <= k < n:
                ks.add(float(k))
    return sorted(ks)


def huge_set(out):
    exps = [52, 53, 56, 60, 64, 70, 80, 100, 128, 160, 200, 256, 300, 400, 500,
            600, 700, 800, 850, 899]
    zs = [-200, -37, -10, -3, -1, -0.3, 0, 0.3, 1, 3, 10, 37, 200]
    edges = [0, 1, 7, 100, 2047, 2048, 2049, 5000]
    for e in exps:
        for rep in range(2):
            n = math.ldexp(random.uniform(1, 2), e) if rep else math.ldexp(1.0, e)
            n = float(math.floor(n))
            ps = [0.5, 0.3, 0.1, 1e-3, 1e-10, random.uniform(0.01, 0.99),
                  1 - 1e-12, 1e-30]
            for npv in [3.0, 50.0, 2500.0, 1e6]:
                ps.append(npv / n)
            ps += [1e-200, math.ldexp(1.0, -920)]
            for p in ps:
                if 0 < p < 1:
                    for k in k_set(n, p, zs, edges):
                        out.append(f"e{e} {k!r} {n!r} {p!r}")
    n = math.ldexp(1.0, 900)
    for p in [0.5, 0.25, 1e-100, 1e-250, math.ldexp(1.0, -890),
              math.ldexp(1.0, -923), 1 - 2**-40]:
        for k in k_set(n, p, [-37, -3, -1, 0, 1, 3, 37], []):
            out.append(f"e900 {k!r} {n!r} {p!r}")
        for k in [0.0, 5.0, 2047.0, 3000.0, n - 1, n - 3000]:
            out.append(f"e900 {k!r} {n!r} {p!r}")


def small_set(out):
    zs = [-37, -10, -3, -1, 0, 1, 3, 10, 37]
    edges = [0, 5, 39, 40, 2048, 3000]
    for e in [10, 14, 17, 20, 25, 30, 36, 40, 45, 50, 51]:
        for _ in range(2):
            n = float(math.floor(math.ldexp(random.uniform(1, 2), e)))
            for p in [0.5, 0.3, 0.01, 1e-6, 1e-40, 1 - 1e-9,
                      random.uniform(0.01, 0.99), 30 / n]:
                if 0 < p < 1:
                    for k in k_set(n, p, zs, edges):
                        out.append(f"s{e} {k!r} {n!r} {p!r}")


def denormal_set(out):
    for e in [52, 60, 100, 600, 900]:
        n = math.ldexp(1.0, e)
        for p in [5e-324, 1e-320, 2.2e-310, 1e-300, 2.0**-950, 2.0**-925]:
            for k in [1.0, 2.0, 7.0, 100.0, 2047.0]:
                out.append(f"d{e} {k!r} {n!r} {p!r}")


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('-s', '--sets', type=str, default="esd",
                        help="Which case sets to emit (subset of 'esd').")
    parser.add_argument('--seed', type=int, default=11, help="RNG seed.")
    args = parser.parse_args()
    random.seed(args.seed)
    out = []
    if 'e' in args.sets:
        huge_set(out)
    if 's' in args.sets:
        small_set(out)
    if 'd' in args.sets:
        denormal_set(out)
    print("\n".join(out))


if __name__ == '__main__':
    main()
