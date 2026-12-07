#!/usr/bin/env python3
"""
Compares fisher22_uniform_check output (one or more builds) against
fisher22_uniform_ref.py output: ULP error of p, log p, mid-p, and log mid-p,
grouped by whether the expansion is eligible for the case ("exp": the
check program's order column is nonzero, so the _exp build uses it;
"sum": Fisher22TwoSidedP() always sums).

Since the wrappers flush subnormal results to zero, a subnormal reference
counts as correct iff the result is also smaller than DBL_MIN.
"""
import argparse
import collections
import math

from mpmath import mp, mpf

mp.prec = 200

DBL_MIN = 2.2250738585072014e-308
NAMES = ['p', 'lnp', 'pmid', 'lnpmid']


def ulp_err(got, ref_str):
    if math.isnan(got):
        return math.inf
    if ref_str == "-inf":
        return 0.0 if got == -math.inf else math.inf
    ref = mpf(ref_str)
    if abs(ref) < DBL_MIN:
        return 0.0 if abs(got) < DBL_MIN else math.inf
    if math.isinf(got):
        return math.inf
    # ULP of the reference's binade (the result's own binade can differ when
    # the reference is just below a power of 2).
    u = math.ulp(float(ref))
    return float(abs(mpf(got) - ref) / u)


def load_ref(fname):
    ref = {}
    for line in open(fname):
        f = line.split()
        if len(f) < 13:
            continue
        ref[tuple(f[1:5])] = (f[0], f[5:9], f[9:13])
    return ref


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('ref', help="fisher22_uniform_ref.py output.")
    parser.add_argument('checks', nargs='+', help="fisher22_uniform_check output file(s).")
    parser.add_argument('-w', '--worst', type=int, default=0,
                        help="Also list this many worst expansion-eligible outputs per check file.")
    args = parser.parse_args()
    ref = load_ref(args.ref)
    for fname in args.checks:
        by = collections.defaultdict(list)
        allv = []
        flags = collections.Counter()
        missing = 0
        for line in open(fname):
            f = line.split()
            key = tuple(str(int(float(x))) for x in f[1:5])
            if key not in ref:
                missing += 1
                continue
            tag, info, vals = ref[key]
            if '?' in info[3]:
                flags[info[3]] += 1
            path = ("exp" + ("c" if f[10] == "1" else "")) if f[9] != "0" else "sum"
            for j in range(4):
                got = float.fromhex(f[5 + j])
                e = ulp_err(got, vals[j])
                by[(path, NAMES[j])].append(e)
                allv.append((e, NAMES[j], tag, key, got, vals[j], info + [path]))
        print(f"== {fname}: {len(allv) // 4} cases (missing ref: {missing}; flagged ref: {dict(flags)}) ==")
        for key in sorted(by):
            v = by[key]
            print(f"  {key[0]:4s} {key[1]:6s} n={len(v):5d} max={max(v):.3g} >=0.6:{sum(x >= 0.6 for x in v)} "
                  f">=1:{sum(x >= 1 for x in v)} >=4:{sum(x >= 4 for x in v)} inf:{sum(math.isinf(x) for x in v)}")
        if args.worst:
            allv = [t for t in allv if t[6][-1] != "sum"]
            allv.sort(key=lambda t: -t[0])
            for t in allv[:args.worst]:
                print("    %.3g ULP %-6s %s %s got=%r ref=%s info=%s" % (t[0], t[1], t[2], " ".join(t[3]), t[4], t[5], t[6]))


if __name__ == '__main__':
    main()
