exactr
======

This package contains accurate and efficient implementations of the binomial,
Poisson, and Fisher's exact tests, and of the hypergeometric quantile function
qhyper().

It also has unexported implementations of the related discrete distribution
functions (dbinom, dhyper, pbinom, ppois, qbinom, phyper), which are usually
slower than, and at least as accurate as, their R standard library
counterparts.

### Comparison with R 4.7.0-devel stats

The MPFR-comparison (requires the Rmpfr package) and benchmark scripts under
utils/ in the GitHub repository (https://github.com/chrchang/stats ) compare
these functions against their R 4.7.0-devel (r90935) stats counterparts.
Errors are RMS relative errors vs. a 256-bit MPFR implementation; n in
[2^35, 2^36) MPFR tiers are omitted since Rmpfr is too slow there.

As of R 4.7, stats::binom.test()'s two-sided p-value takes constant time
(before R 4.7 it took O(n) time and memory), and it is accurate:

    $ utils/binomtest_accuracy.R --z-score 1 -e 5,20,25,30
    n in [2^5, 2^6): errRMS=1.15e-16  statsErrRMS=1.79e-15
    n in [2^20, 2^21): errRMS=7.36e-16  statsErrRMS=6.62e-16
    n in [2^25, 2^26): errRMS=4.85e-16  statsErrRMS=8e-16
    n in [2^30, 2^31): errRMS=7.28e-16  statsErrRMS=7.15e-16
    $ utils/binomtest_benchmark.R --z-score 1
    n=(2^5)-1: base=2.84e-05  stats=3.24e-05 sec/iter
    n=(2^20)-1: base=3.03e-05  stats=4.11e-05 sec/iter
    n=(2^35)-1: base=2.96e-05  stats=4.87e-05 sec/iter

stats::poisson.test()'s one-sample two-sided p-value is accurate, but it takes
O(r*T) time and memory; it is skipped for r*T >= 2^25.  (The two-sample test
reduces to binom.test().)

    $ utils/poissontest_accuracy.R --z-score 1 -e 5,20,25,30
    r*T in [2^5, 2^6): errRMS=2.88e-16  statsErrRMS=2.54e-16
    r*T in [2^20, 2^21): errRMS=5.54e-17  statsErrRMS=1.75e-16
    r*T in [2^25, 2^26): errRMS=0
    r*T in [2^30, 2^31): errRMS=9.58e-17
    $ utils/poissontest_benchmark.R --z-score 1  # ~2500x speedup at r*T~=1m
    r*T=(2^5)-0.5: base=3.14e-05  stats=3.2e-05 sec/iter
    r*T=(2^20)-0.5: base=2.95e-05  stats=0.0751 sec/iter
    r*T=(2^35)-0.5: base=3.74e-05 sec/iter

For 2x2 tables, stats::fisher.test()'s p-value is accurate, but it takes O(n)
time and memory (and requires entries < 2^31); it is skipped for n >= 2^27.
R 4.7's new pval.only=TRUE option, which skips the odds-ratio computation, is
~1.75x faster at large n but still O(n).  exactr::fisher.test() accepts the
same option; it saves the most at huge n, where the conditional MLE is the
expensive part.
stats' odds-ratio estimate and confidence interval are only accurate to ~5-7
significant digits, since they come from uniroot() with default tolerance:

    $ utils/fisher_exact_22_accuracy.R --z-score -1 -e 5,20,25,30
    n in [2^5, 2^6): errRMS=7.56e-17  statsErrRMS=3.15e-16
    n in [2^20, 2^21): errRMS=1.66e-16  statsErrRMS=3.28e-15
    n in [2^25, 2^26): errRMS=1.75e-16  statsErrRMS=5.33e-15
    n in [2^30, 2^31): errRMS=1.36e-16
    $ utils/fisher_exact_22_benchmark.R --z-score -1  # ~680x pval.only speedup at n~=1m
    n=(2^5)-1: base=7.06e-05  basePvalOnly=5.88e-05  stats=0.000108  statsPvalOnly=6.94e-05 sec/iter
    n=(2^20)-1: base=7.3e-05  basePvalOnly=7.09e-05  stats=0.0853  statsPvalOnly=0.0479 sec/iter
    n=(2^35)-1: base=0.00102  basePvalOnly=6.2e-05 sec/iter

    $ utils/odds_ratio_accuracy.R --z-score 1 -e 5,10,15,20
    n in [2^5, 2^6): estErrRMS=4.58e-16  ciLowErrRMS=8.87e-16  ciHighErrRMS=6.81e-16  statsEstErrRMS=1.82e-05  statsCiLowErrRMS=2.06e-05  statsCiHighErrRMS=8.15e-05
    n in [2^10, 2^11): estErrRMS=1.43e-16  ciLowErrRMS=2.01e-15  ciHighErrRMS=1.94e-15  statsEstErrRMS=1.21e-06  statsCiLowErrRMS=1.21e-05  statsCiHighErrRMS=9.96e-06
    n in [2^15, 2^16): estErrRMS=1.2e-16  ciLowErrRMS=8.32e-15  ciHighErrRMS=8.37e-15  statsEstErrRMS=5.28e-06  statsCiLowErrRMS=1.16e-05  statsCiHighErrRMS=9.57e-06
    n in [2^20, 2^21): estErrRMS=7e-17  ciLowErrRMS=4.57e-14  ciHighErrRMS=4.57e-14  statsEstErrRMS=1.59e-07  statsCiLowErrRMS=2.41e-05  statsCiHighErrRMS=1.72e-05
    $ utils/odds_ratio_benchmark.R --z-score 1  # conf.int=TRUE
    n=(2^5)-1: base=7.22e-05  stats=0.000184 sec/iter
    n=(2^10)-1: base=7.15e-05  stats=0.000427 sec/iter
    n=(2^15)-1: base=7.34e-05  stats=0.00685 sec/iter
    n=(2^35)-1: base=0.00277 sec/iter

stats::qhyper() takes O(k) time, and it can return wrong quantiles: with
m = n ~= N/2 and k ~= 0.3N, it is off by 1 at N ~= 2^30 and by 24 at N ~= 2^35
(p = 0.5), and with lower.tail=FALSE it returns the same value for every
p < 2^-53 (e.g. 202 for qhyper(p, 500, 500, 300, lower.tail=FALSE) at
p = 1e-17, 1e-20, and 1e-40, vs. correct values of 211, 216, and 244).
exactr::qhyper() is exact up to a half-ulp adjustment of p (it agrees with
rigorous references on 6474 test points), and takes constant time in N:

    $ utils/qhyper_benchmark.R
    N=(2^5)-1: base=3.42e-06  stats=1.19e-06 sec/iter
    N=(2^15)-1: base=1.07e-05  stats=2.99e-05 sec/iter
    N=(2^25)-1: base=1.85e-05  stats=0.0252 sec/iter
    N=(2^35)-1: base=1.84e-05 sec/iter
    N=(2^50)-1: base=1.82e-05 sec/iter
    $ utils/qhyper_benchmark.R -q 1e-10 -u
    N=(2^5)-1: base=3.39e-06  stats=1.25e-06 sec/iter
    N=(2^15)-1: base=8.12e-06  stats=3.19e-05 sec/iter
    N=(2^25)-1: base=7.93e-06  stats=0.0253 sec/iter
    N=(2^35)-1: base=9.37e-06 sec/iter
    N=(2^50)-1: base=8.77e-06 sec/iter

stats::qbinom() and exactr:::qbinom() (unexported) return the same quantiles
in random testing (20000 cases covering both tails, log.p, extreme succ-prob,
and n up to ~2^44), except when p is within ~1e-12 of 1.  There, stats fuzzes p
by more than exactr's half-ulp, and exactr's answer is the exact quantile of
the half-ulp-adjusted target.  Both now take constant time in n;
stats::qbinom() is ~2.5x as fast for scalar calls from R, almost entirely due
to exactr's fixed per-call overhead.

    $ utils/qbinom_benchmark.R
    n=(2^5)-1: base=3.24e-06  stats=1.2e-06 sec/iter
    n=(2^20)-1: base=6.82e-06  stats=1.83e-06 sec/iter
    n=(2^35)-1: base=4.85e-06  stats=2e-06 sec/iter
    n=(2^50)-1: base=4.84e-06  stats=2.01e-06 sec/iter
    $ utils/qbinom_benchmark.R -q 1e-10 -u
    n=(2^5)-1: base=3.15e-06  stats=9.29e-07 sec/iter
    n=(2^20)-1: base=6.87e-06  stats=2.22e-06 sec/iter
    n=(2^35)-1: base=5.58e-06  stats=1.91e-06 sec/iter
    n=(2^50)-1: base=4.99e-06  stats=1.92e-06 sec/iter
