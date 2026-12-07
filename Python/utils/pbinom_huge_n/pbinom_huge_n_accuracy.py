#!/usr/bin/env python3
"""
Summarizes pbinom_huge_n_ref check-mode output: ULP error of Pbinom() and
PbinomApprox(), per code path and output kind (P = lower tail, Q = upper
tail, lnP, lnQ).

ULP errors are against the unrounded reference.  Since the library flushes
subnormal results to zero (including log-values), a subnormal reference
counts as correct iff the result is also smaller than DBL_MIN.
"""
import argparse
import collections
import math

DBL_MIN = 2.2250738585072014e-308
NAMES = ['P', 'Q', 'lnP', 'lnQ']


def load(fname):
    rows = []
    for line in open(fname):
        f = line.split()
        if len(f) < 24:
            continue
        k, n, p = map(float, f[1:4])
        cols = []
        for j in range(4):
            g = f[4 + 5 * j:9 + 5 * j]
            cols.append((float.fromhex(g[0]), float.fromhex(g[1]),
                         float.fromhex(g[2]), float(g[3]), float(g[4])))
        rows.append((f[0], k, n, p, cols))
    return rows


def path(k, n, p, approx):
    # Mirrors the dispatch in Pbinom() / PbinomApprox().
    edge = min(k + 1, n - k) < 40 if approx else min(k, n - k) < 2048
    if n >= 2**52 and edge:
        return 'hugetail'
    if p < 2**-924 or p == 1:
        return 'extreme'
    return 'largeab' if n > (512 if approx else 131072) else 'sum'


def err(got, ref, ulp_err):
    if math.isnan(got):
        return math.inf
    if abs(ref) < DBL_MIN:
        return 0.0 if abs(got) < DBL_MIN else math.inf
    return ulp_err


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('files', nargs='+', help="pbinom_huge_n_ref output file(s).")
    parser.add_argument('-w', '--worst', type=int, default=0,
                        help="Also list this many worst exact-mode outputs.")
    args = parser.parse_args()
    rows = []
    for fname in args.files:
        rows += load(fname)
    print(f"{len(rows)} cases")
    for which, off in (('exact', 0), ('approx', 1)):
        print(f"== {which} ==")
        by = collections.defaultdict(list)
        for r in rows:
            pth = path(r[1], r[2], r[3], off == 1)
            for j in range(4):
                c = r[4][j]
                by[(pth, NAMES[j])].append((err(c[off], c[2], c[3 + off]), r, j))
        for key in sorted(by):
            v = by[key]
            errs = [x for x, _, _ in v]
            w = max(v, key=lambda t: t[0])[1]
            print(f"  {key[0]:9s} {key[1]:4s} n={len(v):5d} max={max(errs):.3g} "
                  f">=0.6:{sum(x >= 0.6 for x in errs)} >=1:{sum(x >= 1 for x in errs)} "
                  f">=8:{sum(x >= 8 for x in errs)} inf/nan:{sum(math.isinf(x) for x in errs)}"
                  f"  worst: {w[0]} k={w[1]!r} n={w[2]!r} p={w[3]!r}")
    if args.worst:
        allv = []
        for r in rows:
            for j in range(4):
                c = r[4][j]
                allv.append((err(c[0], c[2], c[3]), NAMES[j], r[0], r[1], r[2], r[3], c[0], c[2]))
        allv.sort(key=lambda t: -t[0])
        print("== worst exact ==")
        for t in allv[:args.worst]:
            print("  %.3g ULP %-3s %s k=%r n=%r p=%r got=%r ref=%r" % t)


if __name__ == '__main__':
    main()
