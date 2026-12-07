exact-tests accuracy and benchmark results
==========================================

The scripts under utils/ compare exact-tests against scipy (and, for the
Hardy-Weinberg test, the snphwe package).  The \*\_accuracy.py scripts measure
RMS relative error against MPFR-based reference implementations (in
utils/mpfr_impls.py; requires gmpy2), and the \*\_benchmark.py scripts measure
running time per call: each timed call is first made once as a warmup, then
fast calls are repeated for at least 0.2 s (best of 3 measurements), while slow
ones (>= 0.1 s) are run 10 times.  So one-time startup costs (on the order of
a microsecond) are excluded.  Run any script with `--help` for its options.

"base" and "approx" refer to the cdf-like functions' default mode and fast
approx=True mode, respectively.

As of this writing, these functions (even in approx mode) are more accurate,
and often simultaneously more efficient, than their scipy counterparts:

    $ utils/pbinom_accuracy.py
    n in [2^5, 2^6): errRMS=0  approxErrRMS=7.31e-17  scipyErrRMS=0
    n in [2^20, 2^21): errRMS=0  approxErrRMS=0  scipyErrRMS=2.18e-15
    n in [2^35, 2^36): errRMS=0  approxErrRMS=0  scipyErrRMS=1.15e-14
    $ utils/pbinom_accuracy.py -p 0.1  # scipy accuracy degrades more quickly with most values of p != 0.5, or k further from np
    n in [2^5, 2^6): errRMS=0  approxErrRMS=1.06e-16  scipyErrRMS=4.22e-16
    n in [2^20, 2^21): errRMS=0  approxErrRMS=0  scipyErrRMS=1.23e-11
    n in [2^35, 2^36): errRMS=0  approxErrRMS=0  scipyErrRMS=3.47e-07
    $ utils/pbinom_accuracy.py --z-score -2
    n in [2^5, 2^6): errRMS=6.51e-17  approxErrRMS=2.48e-16  scipyErrRMS=1.96e-16
    n in [2^20, 2^21): errRMS=0  approxErrRMS=0  scipyErrRMS=1.01e-13
    n in [2^35, 2^36): errRMS=0  approxErrRMS=4.82e-17  scipyErrRMS=1.66e-11
    $ utils/pbinom_benchmark.py
    n=(2^5)-1: base=4.04e-07  approx=1.73e-07  scipy=2.61e-05 sec/iter
    n=(2^20)-1: base=2.86e-06  approx=1.1e-06  scipy=2.85e-05 sec/iter
    n=(2^35)-1: base=1.48e-06  approx=1.05e-06  scipy=9.84e-05 sec/iter

    $ utils/binomtest_accuracy.py --z-score 1
    n in [2^5, 2^6): errRMS=1.44e-16  scipyErrRMS=1.96e-16
    n in [2^20, 2^21): errRMS=3.03e-16  scipyErrRMS=6e-14
    n in [2^35, 2^36): errRMS=7.32e-16  scipyErrRMS=7.53e-12
    $ utils/binomtest_benchmark.py --z-score 1  # ~150-1300x speedup, better accuracy
    n=(2^5)-1: base=1.73e-07  scipy=0.000229 sec/iter
    n=(2^20)-1: base=3.62e-06  scipy=0.000538 sec/iter
    n=(2^35)-1: base=5.63e-06  scipy=0.000867 sec/iter

    $ utils/phyper_accuracy.py --z-score -0.5  # scipy accuracy degrades quickly
    n in [2^5, 2^6): errRMS=0  approxErrRMS=1.72e-16  scipyErrRMS=2.01e-16
    n in [2^20, 2^21): errRMS=0  approxErrRMS=1.39e-16  scipyErrRMS=1.22e-10
    n in [2^35, 2^36): errRMS=0  approxErrRMS=8.05e-17  scipyErrRMS=7.4e-06
    $ utils/phyper_benchmark.py --z-score -0.5  # scipy speed is ok, except...
    n=(2^5)-1: base=4e-07  approx=1.14e-07  scipy=3.05e-05 sec/iter
    n=(2^20)-1: base=4.38e-06  approx=1.26e-06  scipy=4.28e-05 sec/iter
    n=(2^35)-1: base=2.93e-06  approx=7.22e-07  scipy=0.00202 sec/iter
    $ utils/phyper_benchmark.py --z-score 0.0001  # ...it blows up for large n when z approaches 0.
    n=(2^5)-1: base=4e-07  approx=1.14e-07  scipy=3.05e-05 sec/iter
    n=(2^20)-1: base=2.25e-05  approx=1.2e-06  scipy=0.000508 sec/iter
    n=(2^35)-1: base=1.54e-05  approx=6.91e-07  scipy=2.8 sec/iter
    $ utils/phyper_benchmark.py
    n=(2^5)-1: base=4e-07  approx=1.14e-07  scipy=3.08e-05 sec/iter
    n=(2^20)-1: base=2.25e-05  approx=1.2e-06  scipy=0.000508 sec/iter
    n=(2^35)-1: base=1.38e-05  approx=6.9e-07  scipy=15.4 sec/iter

    $ utils/fisher_exact_22_accuracy.py --z-score -1
    n in [2^5, 2^6): errRMS=9.71e-17  scipyErrRMS=2.39e-16
    n in [2^20, 2^21): errRMS=9.56e-17  scipyErrRMS=1.85e-10
    n in [2^35, 2^36): errRMS=1.24e-16
    $ utils/fisher_exact_22_benchmark.py --z-score -1  # ~400-3000x speedup, better accuracy
    n=(2^5)-1: base=1e-07  scipy=0.00031 sec/iter
    n=(2^20)-1: base=2.39e-06  scipy=0.000955 sec/iter
    n=(2^35)-1: base=1.28e-06 sec/iter

    $ utils/odds_ratio_accuracy.py --z-score 1
    n in [2^5, 2^6): estErrRMS=5.25e-16  ciLowErrRMS=7.12e-16  ciHighErrRMS=7.23e-16  scipyEstErrRMS=1.3e-15  scipyCiLowErrRMS=1.25e-14  scipyCiHighErrRMS=1.42e-15
    n in [2^10, 2^11): estErrRMS=1.43e-16  ciLowErrRMS=2e-15  ciHighErrRMS=1.88e-15  scipyEstErrRMS=1.2e-14  scipyCiLowErrRMS=2.33e-14  scipyCiHighErrRMS=3.13e-14
    n in [2^15, 2^16): estErrRMS=8.46e-17  ciLowErrRMS=7.79e-15  ciHighErrRMS=7.73e-15  scipyEstErrRMS=1.52e-12  scipyCiLowErrRMS=1.2e-11  scipyCiHighErrRMS=6.64e-13
    n in [2^35, 2^36): estErrRMS=7.56e-17  ciLowErrRMS=8.35e-12  ciHighErrRMS=8.35e-12
    $ utils/odds_ratio_benchmark.py --z-score 1  # 200x and larger speedups, better accuracy
    n=(2^5)-1: est=4.3e-07  ci=5.88e-07  scipy_est=0.000434  scipy_ci=0.00257 sec/iter
    n=(2^10)-1: est=5.89e-07  ci=1.48e-06  scipy_est=0.000508  scipy_ci=0.0282 sec/iter
    n=(2^15)-1: est=2.42e-06  ci=6.42e-06  scipy_est=0.000714  scipy_ci=2.33 sec/iter
    n=(2^35)-1: est=0.000982  ci=0.0018 sec/iter

    $ utils/HWE_accuracy.py --maf 0.05 --z-score 1
    n in [2^10, 2^11): errRMS=1.95e-16  snphweErrRMS=2.04e-16
    n in [2^15, 2^16): errRMS=2.9e-16  snphweErrRMS=6.48e-16
    n in [2^20, 2^21): errRMS=6.25e-16  snphweErrRMS=1.6e-15
    $ utils/HWE_benchmark.py --maf 0.05 --z-score 1  # snphwe.snphwe() is accurate, but slow for biobank-scale cases (we're >300x as fast for n~=1m)
    n=(2^10)-1: base=1.05e-07  snphwe=5.37e-07 sec/iter
    n=(2^15)-1: base=2.48e-07  snphwe=1.22e-05 sec/iter
    n=(2^20)-1: base=1.12e-06  snphwe=0.000387 sec/iter
