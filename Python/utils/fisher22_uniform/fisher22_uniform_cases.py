#!/usr/bin/env python3
"""
Writes "tag m11 m12 m21 m22" 2x2 tables for fisher22_uniform_ref.py and
fisher22_uniform_check to stdout.  Tags start with the set's letter, then
round(log2(N)).

Sets:
  r: random margins (balanced through lopsided, down to a row or column
     total of ~100), N log-uniform in [2^12, 2^51], m11 at z-scores from
     -1e4 to 1e4 around the mean.
  t: margins with an exactly symmetric distribution (a row total of N/2, or
     a column total of N/2), so that the far-side boundary is an exact tie.
  c: tables near the expansion's dispatch thresholds: V near the J = 2, 3,
     4 minimums, and |w| near the centre-scheme thresholds (z ~ +-0.02 to
     +-0.5).
"""
import argparse
import math
import random

ZS = [-1e4, -1e3, -200, -37, -10, -5, -3, -2, -1, -0.5, -0.3, -0.1, -0.03,
      -0.01, 0, 0.01, 0.03, 0.1, 0.3, 0.5, 1, 2, 3, 5, 10, 37, 200, 1e3, 1e4]


def tables(N, r1, c1, zs):
    """Tables with row-1 total r1 and column-1 total c1, m11 at the given
    z-scores (deduplicated, within the support)."""
    lo = max(0, r1 + c1 - N)
    hi = min(r1, c1)
    mean = r1 * c1 / N
    var = mean * ((N - r1) / N) * ((N - c1) / max(N - 1, 1))
    sd = math.sqrt(var)
    out = set()
    for z in zs:
        x = int(math.floor(mean + z * sd))
        if lo <= x <= hi:
            out.add(x)
    return [(x, r1 - x, c1 - x, N - r1 - c1 + x) for x in sorted(out)]


def emit(out, tag, tabs):
    for t in tabs:
        out.append(f"{tag} {t[0]} {t[1]} {t[2]} {t[3]}")


def frac(rng):
    u = rng.random()
    if u < 0.5:
        return rng.uniform(0.02, 0.98)
    return math.exp(rng.uniform(math.log(1e-6), math.log(0.02)))


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--seed', type=int, default=7)
    parser.add_argument('--r', type=int, default=120, help="Number of random margin sets.")
    args = parser.parse_args()
    rng = random.Random(args.seed)
    out = []
    for _ in range(args.r):
        lg = rng.uniform(12, 51)
        N = int(2 ** lg)
        r1 = max(100, int(N * frac(rng)))
        c1 = max(100, int(N * frac(rng)))
        if rng.random() < 0.5:
            r1 = N - r1
        if r1 >= N or c1 >= N:
            continue
        emit(out, f"r{round(lg)}", tables(N, r1, c1, ZS))
    for lg in (14, 20, 26, 32, 38, 44, 50):
        N = 2 * (int(2 ** lg) // 2)
        c1 = max(100, int(N * rng.uniform(0.05, 0.95)))
        emit(out, f"t{lg}", tables(N, N // 2, c1, ZS))
        r1 = max(100, int(N * rng.uniform(0.05, 0.95)))
        emit(out, f"t{lg}", tables(N, r1, N // 2, ZS))
        emit(out, f"t{lg}", tables(N, N // 2, N // 2, ZS))
    czs = [-0.5, -0.3, -0.2, -0.1, -0.06, -0.04, -0.02, 0.02, 0.04, 0.06, 0.1, 0.2, 0.3, 0.5,
           -3, 3, -10, 10]
    for v_target in (2.5e3, 3.1e3, 1e4, 2.3e4, 2.5e4, 1e5, 8e5, 9e5, 1e7, 1e9):
        for shape in range(3):
            # V ~ N * p(1-p) q(1-q) for row/column fractions p, q.
            p = (0.5, 0.2, 0.03)[shape]
            q = (0.5, 0.4, 0.1)[shape]
            N = int(v_target / (p * (1 - p) * q * (1 - q)))
            emit(out, f"c{round(math.log2(N))}", tables(N, int(N * p), int(N * q), czs))
    print("\n".join(out))


if __name__ == '__main__':
    main()
