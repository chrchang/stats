#!/usr/bin/env python3
"""
Writes "tag q m n k" test cases (R phyper() parameterization) for
phyper_huge_n_ref.py and phyper_huge_n_check to stdout.  Every value is a
float64 (written with repr()), as Python and R callers would pass it.

Sets (tags start with the set's letter, then log2(m + n)):
  b: balanced and moderately lopsided margins, m + n in [2^52, 2^900], with
     q at z-scores from -1e12 to 1e12 (after rounding to float64, which
     collapses nearby z-scores once sigma is below the float64 spacing at the
     mean) plus the support edges.
  l: lopsided margins: a tiny row or column (m, n, or k in [1, 2^30]) against
     huge totals, so V is small while N is huge.
  c: means that are exactly representable (m = n, or N a power of 2 with
     power-of-2 m and k), with q at the mean and adjacent floats: the
     |w| -> 0 centre of the expansion with V up to 2^897.
  s: m + n in [2^10, 2^52), to check the huge-table code path against the
     reference at ordinary sizes.
"""
import argparse
import math
import random

ZS = [-1e12, -1e6, -3e3, -200, -37, -10, -3, -1, -0.3, -0.01, 0, 0.01, 0.3,
      1, 3, 10, 37, 200, 3e3, 1e6, 1e12]


def fl(x):
    """Nearest float64 to the (possibly huge) integer or float x, as an int."""
    return int(float(x))


def q_set(m, n, k, zs, edges=True):
    N = m + n
    lo = max(0, k - n)
    hi = min(k, m)
    mean = m * k / N
    var = (m * k / N) * (n / N) * ((N - k) / max(N - 1, 1))
    sd = math.sqrt(var)
    qs = set()
    for z in zs:
        q = fl(math.floor(mean + z * sd))
        if lo <= q <= hi:
            qs.add(q)
    if edges:
        for q in (lo, lo + 1, lo + 3, hi - 3, hi - 1, hi):
            q = fl(q)
            if lo <= q <= hi:
                qs.add(q)
    return sorted(qs)


def emit(out, tag, m, n, k, qs):
    m, n, k = fl(m), fl(n), fl(k)
    if not (0 <= k <= m + n):
        return
    for q in qs:
        out.append(f"{tag} {float(q)!r} {float(m)!r} {float(n)!r} {float(k)!r}")


def balanced_set(out):
    exps = [52, 53, 60, 64, 80, 100, 128, 140, 141, 160, 200, 256, 300, 400,
            450, 451, 452, 500, 600, 700, 800, 850, 899, 900]
    for e in exps:
        N = 2.0 ** e * random.uniform(1, 2) if e < 900 else 2.0 ** e
        for f in [0.5, 0.3, 0.01, random.uniform(0.05, 0.95), 1e-6]:
            m = fl(N * f)
            n = fl(N - m)
            if m <= 0 or n <= 0:
                continue
            for g in [0.5, 0.1, random.uniform(0.05, 0.95), 1e-9]:
                k = fl((m + n) * g)
                emit(out, f"b{e}", m, n, k, q_set(m, n, fl(k), ZS))
            # Small-ish draws against huge urns: V ~ k.
            for ke in [40, 70, 120, 200]:
                if ke < e - 1:
                    k = fl(2.0 ** ke * random.uniform(1, 2))
                    emit(out, f"b{e}", m, n, k, q_set(m, n, k, ZS))


def lopsided_set(out):
    exps = [60, 100, 200, 400, 600, 800, 900]
    for e in exps:
        N = 2.0 ** e
        for small in [1, 7, 100, 3000, 1e5, 2.0 ** 30]:
            small = fl(small)
            big = fl(N - small)
            k_choices = [fl(N * 0.5), fl(N * 1e-3), fl(N * (1 - 1e-12)), 5, 2000, fl(2.0 ** 25)]
            for k in k_choices:
                if k > small + big:
                    continue
                # tiny white row
                emit(out, f"l{e}", small, big, k, q_set(small, big, k, ZS))
                # tiny black row
                emit(out, f"l{e}", big, small, k, q_set(big, small, k, ZS))
        # tiny draws from a lopsided urn
        for m in [fl(N * 1e-200), fl(N * 2.0 ** -500), fl(N * 0.25)]:
            n = fl(N - m)
            for k in [1, 10, 1000, fl(2.0 ** 40)]:
                emit(out, f"l{e}", m, n, k, q_set(m, n, k, ZS))


def centre_set(out):
    for e in [60, 100, 141, 200, 300, 451, 600, 800, 900]:
        N = 2 ** e
        for (m, k) in [(N // 2, N // 2), (N // 2, N // 8), (N // 4, N // 2), (N // 2, 2 ** (e // 2)),
                       (N // 4, 2 ** 70)]:
            n = N - m
            mean = m * k // N
            qs = [mean]
            for _ in range(3):
                qs.append(fl(math.nextafter(float(qs[-1]), math.inf)))
            qq = [mean]
            for _ in range(3):
                qq.append(fl(math.nextafter(float(qq[-1]), -math.inf)))
            emit(out, f"c{e}", m, n, k, sorted(set(qs + qq)))


def small_set(out):
    for e in [10, 16, 20, 26, 30, 36, 40, 46, 51]:
        N = fl(2.0 ** e * random.uniform(1, 2))
        for f in [0.5, 0.2, 1e-3]:
            m = fl(N * f)
            n = N - m
            for g in [0.5, 0.03]:
                k = fl(N * g)
                emit(out, f"s{e}", m, n, k, q_set(m, n, k, [-37, -10, -3, -1, -0.3, 0, 0.3, 1, 3, 10, 37]))


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('-s', '--sets', type=str, default="blcs",
                        help="Which case sets to emit (subset of 'blcs').")
    parser.add_argument('--seed', type=int, default=5, help="RNG seed.")
    args = parser.parse_args()
    random.seed(args.seed)
    out = []
    if 'b' in args.sets:
        balanced_set(out)
    if 'l' in args.sets:
        lopsided_set(out)
    if 'c' in args.sets:
        centre_set(out)
    if 's' in args.sets:
        small_set(out)
    seen = set()
    for line in out:
        key = line.split(None, 1)[1]
        if key not in seen:
            seen.add(key)
            print(line)


if __name__ == '__main__':
    main()
