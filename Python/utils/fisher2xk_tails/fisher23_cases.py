#!/usr/bin/env python3
"""
Writes "tag m11 m12 m13 m21 m22 m23" 2x3 tables for fisher23_ref.py and
fisher23_check: random margins, N log-uniform in [lo, hi], cells perturbed
from their expectations by random z-scores (some near 0, some up to ~5;
--near: all near 0).
"""
import argparse
import math
import random


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--seed', type=int, default=3)
    parser.add_argument('--n', type=int, default=40)
    parser.add_argument('--lo', type=float, default=1.5e6)
    parser.add_argument('--hi', type=float, default=5e6)
    parser.add_argument('--near', action='store_true',
                        help="Only small z-scores (|z| <= 0.4), so that most p-values exceed 0.875.")
    parser.add_argument('--mid', action='store_true',
                        help="z-scores with 0.6 <= |z| <= 2, for p-values mostly in ~0.05-0.6.")
    args = parser.parse_args()
    rng = random.Random(args.seed)
    out = []
    while len(out) < args.n:
        N = int(math.exp(rng.uniform(math.log(args.lo), math.log(args.hi))))
        r = rng.uniform(0.1, 0.9)
        w = [rng.uniform(0.15, 1.0) for _ in range(3)]
        c = [int(N * x / sum(w)) for x in w[:2]]
        c.append(N - sum(c))
        r1 = int(N * r)
        if args.mid:
            zs = [rng.choice([-1, 1]) * rng.uniform(0.6, 2.0) for _ in range(2)]
        elif args.near:
            zs = [rng.uniform(-0.4, 0.4) for _ in range(2)]
        else:
            zs = [rng.choice([rng.uniform(-0.3, 0.3), rng.uniform(-5, 5)]) for _ in range(2)]
        m1 = []
        for j in range(2):
            e = r1 * c[j] / N
            sd = math.sqrt(e * (1 - r) * (1 - c[j] / N))
            m1.append(int(e + zs[j] * sd))
        m1.append(r1 - m1[0] - m1[1])
        if min(m1) < 0 or any(m1[j] > c[j] for j in range(3)):
            continue
        cells = m1 + [c[j] - m1[j] for j in range(3)]
        out.append(f"t{len(out)} " + " ".join(map(str, cells)))
    print("\n".join(out))


if __name__ == '__main__':
    main()
