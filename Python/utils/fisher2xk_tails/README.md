Accuracy check for the 2x3 Fisher test (`Fisher23P()`, which
`Fisher2xkP()` also uses for 3 columns), in particular its use of the
double-precision uniform expansion for per-rank 2x2 tails.

For each rank (fixed m13), `Fisher23P()` tracks the boundaries of the
tables no more probable than the observed one. The tail beyond each
boundary is a hypergeometric tail of the rank's 2x2 distribution.
`Fisher2xTailBeyond()` evaluates it with `HypergeomUniformApproxTail()`
when that is cheaper than summing, and otherwise sums. Above a threshold,
log p is computed as log1p(-(1 - p)). The main sum's p has relative error
of up to ~100 ULPs at these sizes (from plain-double likelihood-ratio
chains and sums), which log p amplifies by ~1/|log p|. The threshold is:

- 0.25 when the observed rank's 2x2 standard deviation is at least 250.
  There most tails come from the expansion, so accumulating 1 - p is nearly
  free. 0.25 is about where the two methods' log-p errors cross over.
- 0.875 otherwise. Summing ranks' centers table by table would cost up to
  ~4x the main pass at p ~= 0.3, so it is only done near p = 1, where log
  p's relative accuracy would otherwise collapse.

1 - p is the total probability of the tables more probable than the
observed one:

- If the chi-square approximation of p exceeds the gate (0.15 for large
  ranks, 0.75 otherwise), it is accumulated
  during the main pass. Each visited rank contributes P(rank) * (1 - T_lo -
  T_hi), using the absolute tail probabilities that the expansion returns.
  Tails computed relative to the boundary likelihoods carried across ranks
  are not accurate enough here.
- Ranks where a tail was summed, or where the center holds less than 1/8 of
  the rank, are summed table by table from the rank's mode.
- `Fisher23CenterSum()` does the whole computation table by table, as a
  fallback when the approximation misses.

`fisher23_ref.py` computes reference log-p-values with arb. For each rank it
finds the boundaries by bisection on log-probabilities (~2 bitlen(N) + 200
bits, 600 more to confirm a tie), and it gets the tails from
`../phyper_huge_n/phyper_huge_n_ref.py`. Ranks that are entirely in the
p-value are summed as a hypergeometric tail of m13. `make` builds
`fisher23_check` (library defaults) and `fisher23_check_sum` (summation
only). Each prints `Fisher23P()` lnp/lnpmid, then `Fisher2xkP()`
lnp/lnpmid, as hex floats.

Requires `pip install python-flint mpmath`.

    make
    ./fisher23_cases.py > cases.txt                  # 40 tables, N = 1.5e6-5e6
    ./fisher23_ref.py < cases.txt > ref.txt          # ~2.5 min on 8 cores
    ./fisher23_check < cases.txt > check.txt
    ./fisher23_check_sum < cases.txt > check_sum.txt
    ./fisher23_cases.py --near --seed 4 > near.txt   # mostly p > 0.875
    ./fisher23_cases.py --mid --seed 6 --n 60 > mid.txt  # p ~ 0.05-0.6

Results (December 2026, 40 tables; the expansion changes 21 of them). Max
error in ULPs:

| build           | p (via exp of log p) | log p, p < 0.5 | log p, all |
|-----------------|---------------------:|---------------:|-----------:|
| default         |                 89.3 |           16.0 |       89.1 |
| `_sum`          |                  102 |           16.5 |      3,330 |

Without the p > 0.875 path, log p was off by up to 3.3e3 ULPs (log p ~=
-0.0084). The remaining ~89-ULP errors are in p itself, from accumulating
`outer_sum` in plain double precision; both builds have them.

On the `--near` set (40 tables, 124 of 160 outputs with p > 0.875), log p
with p > 0.875 is within 7.5 ULPs. With a threshold of 0.875 alone, log p
for p in (0.5, 0.875) was off by up to 482 ULPs: ~100 ULPs in p itself,
amplified because |log p| is small, and the same in both builds. For N from
1e7 to 2e9, the main-pass accumulation agrees with `Fisher23CenterSum()`
within 33 ULPs on near-mode tables.

Over the default, `--near` and `--mid` sets (140 tables), max log-p error
in ULPs, before and after the size-dependent threshold:

| ranks (sd >= 250?) | p band       | outputs | 0.875 only | current |
|--------------------|--------------|--------:|-----------:|--------:|
| large              | < 0.25       |      84 |       22.7 |    22.7 |
| large              | 0.25 - 0.875 |      44 |        482 |    23.0 |
| large              | > 0.875      |      54 |        7.4 |     7.4 |
| small              | < 0.25       |      42 |       26.9 |    26.9 |
| small              | 0.25 - 0.875 |      22 |        101 |     101 |
| small              | > 0.875      |      34 |        6.9 |     6.9 |

Compensated summation of the per-rank additions only reduced the worst
main-pass error in p from 99 to 60 ULPs; recomputing the boundary
likelihoods exactly at every rank didn't help at all.

Exhaustive enumeration with exact rationals on
3,000 small tables (N <= 90, 1,093 with p > 0.875, many with ties) gave a
max error of 23.6 ULPs.

Speed (Apple M-series, row fraction 0.4, columns 0.3/0.3/0.4):

| N   | z = 3: before -> after | p ~= 0.94: before -> after |
|-----|-----------------------:|---------------------------:|
| 1e6 |       4.9 ms -> 4.7 ms |          657 us -> 0.93 ms |
| 1e8 |        459 ms -> 57 ms |              61 ms -> 7 ms |
| 2e9 |       8.9 s -> 188 ms  |          1.19 s -> 18.6 ms |

At p ~= 0.94, the 1 - p computation adds ~20% to the main pass at N = 2e9.
Below N ~ 1e6, ranks' tails are summed, so their centers are summed too.
If the approximation passes the gate but p is just below 0.875, the wasted
work adds 3-10%.
