#!/usr/bin/env python3
import argparse
import exact_tests
import math
import scipy
from bench_util import sec_per_call
"""
This collects benchmark results for exact_tests.pbinom().
"""

def parse_range_string(input_str: str):
    result = []
    for part in input_str.split(','):
        if '-' in part:
            start, end = map(int, part.split('-'))
            result.extend(range(start, end + 1))
        else:
            result.append(int(part))
    return result


def pbinom_benchmark(p: float, z: float, pow2s: list[int], num_trials_per_pow2: int, logp=False):
    pq = p * (1.0 - p)
    warmup = exact_tests.pbinom(1, 2, 0.5)
    warmup = scipy.stats.binom.cdf(1, 2, 0.5)
    secs_scipy = 0.0
    for pow2 in pow2s:
        n = 2**pow2 - 1
        stdev = math.sqrt(n * pq)
        k = round(n * p + z * stdev)
        if k < 0:
            k = 0
        elif k > n:
            k = n
        secs_noapprox = sec_per_call(lambda: exact_tests.pbinom(k, n, p, logp=logp), num_trials_per_pow2)
        secs_approx = sec_per_call(lambda: exact_tests.pbinom(k, n, p, approx=True, logp=logp), num_trials_per_pow2)
        if not logp:
            secs_scipy = sec_per_call(lambda: scipy.stats.binom.cdf(k, n, p), num_trials_per_pow2)
        else:
            secs_scipy = sec_per_call(lambda: scipy.stats.binom.logcdf(k, n, p), num_trials_per_pow2)
        print(f"n=(2^{pow2})-1: base={secs_noapprox:.3g}  approx={secs_approx:.3g}  scipy={secs_scipy:.3g} sec/iter")



def parse_commandline_args():
    parser = argparse.ArgumentParser(description=__doc__)
    optionalarg = parser.add_argument_group('Optional Arguments')
    optionalarg.add_argument('-p', '--succ-prob', type=float, default=0.5,
                             help="Binomial distribution success-probability to test.")
    optionalarg.add_argument('-z', '--z-score', type=float, default=0.0,
                             help="Success-count z-score to test.")
    optionalarg.add_argument('-e', '--exps', type=str, default="5,20,35",
                             help="Test n=2**<these values> - 1.")
    optionalarg.add_argument('-n', '--number', type=int, default=10,
                             help="Minimum number of timed calls per power-of-2 tier (fast calls are repeated more).")
    optionalarg.add_argument('-l', '--logp', action="store_true",
                             help="Test logp=True.")
    cmd_args = parser.parse_args()
    return cmd_args


def main():
    cmd_args = parse_commandline_args()
    pbinom_benchmark(cmd_args.succ_prob,
                     cmd_args.z_score,
                     parse_range_string(cmd_args.exps),
                     cmd_args.number,
                     cmd_args.logp)


if __name__ == '__main__':
    main()
