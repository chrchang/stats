#!/usr/bin/env python3
"""
Compares phyper_huge_n_check output against phyper_huge_n_ref.py output
(matched by line content "tag q m n k"), reporting ULP errors per case set,
reference method, and output kind (P = P(X <= q), Q = P(X > q), lnP, lnQ,
and their midp versions).

ULP errors are against the unrounded reference.  Since the library's
Python/R wrappers flush subnormal results to zero (including log-values), a
reference below DBL_MIN in magnitude counts as correct iff the result is
also below DBL_MIN.
"""
import argparse
import collections
import math

from mpmath import mp, mpf

mp.prec = 200
DBL_MIN = 2.2250738585072014e-308
NAMES = ['P', 'Q', 'lnP', 'lnQ', 'Pmid', 'Qmid', 'lnPmid', 'lnQmid']


def ulp_err(got, ref_str):
    if math.isnan(got):
        return math.inf
    if ref_str in ("0", "-0"):
        return 0.0 if abs(got) < DBL_MIN else math.inf
    if ref_str == "-inf":
        return 0.0 if got == -math.inf else math.inf
    ref = mpf(ref_str)
    if abs(ref) < DBL_MIN:
        return 0.0 if abs(got) < DBL_MIN else math.inf
    if math.isinf(got):
        return math.inf
    e = mp.floor(mp.log(abs(ref), 2))
    # Guard against log rounding at exact powers of two.
    if abs(ref) < mpf(2) ** e:
        e -= 1
    elif abs(ref) >= mpf(2) ** (e + 1):
        e += 1
    ulp = mpf(2) ** (max(e, -1022) - 52)
    return float(abs(mpf(got) - ref) / ulp)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('check', help="phyper_huge_n_check output.")
    parser.add_argument('ref', help="phyper_huge_n_ref.py output.")
    parser.add_argument('-w', '--worst', type=int, default=0,
                        help="Also list this many worst outputs.")
    args = parser.parse_args()
    got = {}
    for line in open(args.check):
        f = line.split()
        got[" ".join(f[:5])] = [float.fromhex(x) for x in f[5:13]]
    by = collections.defaultdict(list)
    allv = []
    nrows = 0
    for line in open(args.ref):
        f = line.split()
        key = " ".join(f[:5])
        if key not in got:
            continue
        nrows += 1
        method = f[5]
        g = got[key]
        for j in range(8):
            e = ulp_err(g[j], f[6 + j])
            by[(f[0][0], method, NAMES[j])].append((e, key))
            allv.append((e, NAMES[j], method, key, g[j], f[6 + j]))
    print(f"{nrows} cases")
    for k in sorted(by):
        v = by[k]
        errs = [x for x, _ in v]
        w = max(v, key=lambda t: t[0])[1]
        print(f"  {k[0]} {k[1]:5s} {k[2]:6s} n={len(v):5d} max={max(errs):.3g} >=0.6:{sum(x >= 0.6 for x in errs)} "
              f">=1:{sum(x >= 1 for x in errs)} inf/nan:{sum(math.isinf(x) for x in errs)}  worst: {w}")
    if args.worst:
        allv.sort(key=lambda t: -t[0])
        print("== worst ==")
        for t in allv[:args.worst]:
            print("  %.3g ULP %-6s %-5s %s got=%r ref=%s" % t)


if __name__ == '__main__':
    main()
