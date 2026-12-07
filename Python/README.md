exact-tests
===========

This package implements the binomial, Poisson, Hardy-Weinberg equilibrium, and
Fisher's exact tests (the latter on tables with at most 8 nonempty rows or at
most 8 nonempty columns), along with corresponding discrete distributions
(binomial, hypergeometric, Poisson).  scipy- and R-style interfaces are
provided.  cdf-like functions offer a fast 'approx' mode.

As of this writing, these functions (even in 'approx' mode) are more accurate,
and often simultaneously more efficient, than their scipy counterparts.  E.g.
for the binomial cdf with p=0.1 and n around 2^35, scipy's relative error is
~3e-7 while ours is unmeasurably small; binomtest() and 2x2 fisher_exact() are
~150-3000x as fast as scipy; and near the median, the hypergeometric cdf takes
~15 us (<1 us in 'approx' mode) for n around 2^35, vs. ~15 s for scipy.  See
[benchmark.md](https://github.com/chrchang/stats/blob/master/Python/benchmark.md)
for full results, and utils/ for the MPFR-comparison and benchmark scripts.

The central building block is a high-precision log-factorial function utilizing
the QD library (https://github.com/BL-highprecision/QD ).

### Build instructions
PyPI:
```
python -m pip install 'pip>=20.3'
python -m pip install exact_tests
```

GitHub:
```
python -m pip install 'pip>=20.3'
python -m pip install -e 'git+https://github.com/chrchang/stats.git#egg=exact_tests&subdirectory=Python'
```

Or install from a cloned copy:
```
# clone repo
git clone https://github.com/chrchang/stats
# go to python folder
cd stats/Python
# install the package
python -m pip install -e .
```

You can test the package with `pytest`.

##### Example usage:
```
import exact_tests
from fractions import Fraction

exact_tests.binomtest(3, n=15, p=0.1, alternative="greater")
exact_tests.binomtest(2, 29, 0.1)
exact_tests.binomtest(2, 29, "0.1")
exact_tests.binomtest(2, 29, "0.1", midp=True)
exact_tests.binomtest(100, 10000, "0.000001", logp=True)
exact_tests.poissontest(137, t=24.19893)  # R poisson.test(137, 24.19893)
exact_tests.poissontest(1000123456, r=1e9, alternative="greater")
exact_tests.poissontest(0, t=3, r=Fraction(1, 3), midp=True)  # t*r exactly 1
exact_tests.poissontest2(11, 21, t1=800, t2=3011)  # R poisson.test(c(11, 21), c(800, 3011))
exact_tests.ppois(950, 1000.5, logp=True)
exact_tests.poisson.sf([1003000, 1004000], 1e6)
exact_tests.fisher_exact([[4, 0], [0, 4]], alternative="greater", midp=True)
exact_tests.fisher_exact([[10000, 20000], [30000, 40000], [50000, 60000]], logp=True)
exact_tests.fisher_exact([[3, 10, 4, 7], [9, 2, 4, 1]], midp=True)
exact_tests.fisher_exact([[400, 520, 580], [510, 470, 520], [600, 480, 420]], logp=True)
exact_tests.fisher_exact([[25, 15, 18, 12, 15], [20, 22, 12, 18, 10], [15, 20, 10, 8, 5]])
exact_tests.fisher_exact([[25, 15, 18, 12, 15], [20, 22, 12, 18, 10], [15, 20, 10, 8, 5]], time_limit=60)
exact_tests.fisher_exact([[18, 19, 12, 9, 13, 6], [19, 24, 19, 17, 33, 22], [5, 10, 11, 13, 29, 22]], mem_limit=512)
```

fisher_exact() running time on larger tables is hard to predict in advance (it
can vary by orders of magnitude between tables of similar shape and total), so
it raises TimeoutError once the exact computation has run for time_limit
seconds (default 3600; pass None for no limit).  These computations can also be
interrupted with Ctrl-C.

2xk tables with many columns and small counts, most 3xk tables, and all larger
tables are handled by a network algorithm, whose main workspace is limited by
mem_limit (in MiB; default 256; 'None' is allowed but strongly discouraged
since your system may run out of memory).  If the limit would be exceeded,
fisher_exact() falls back to a different memory-limited search for 2xk and 3xk
tables (which may be much slower), and raises MemoryError for larger tables.
