Accuracy check for the two-sided 2x2 Fisher test (`Fisher22TwoSidedP()`),
in particular its uniform asymptotic expansion path for large tables.

For large tables, `Fisher22TwoSidedP()` evaluates both tails with the
double-precision expansion `HypergeomUniformApproxTail()` (~2^-51 relative
error, as used by `PhyperApprox()`). It finds the far-side boundary with
`hypergeom_ln_prob_dbl()` plus exact near-tie resolution. When log p is
requested and p > 0.875, it recomputes 1 - p directly, either by summing
the tables more probable than the observed one or with the dd_real
expansion.

`fisher22_uniform_ref.py` computes reference p-values, log-p-values, and
their mid-p versions.  First it finds the far-side boundary table: bisection
on log-probabilities in arb at ~2 bitlen(N) + 200 bits, plus 600 more bits
to confirm an exact tie.  Then it evaluates both tails with
`../phyper_huge_n/phyper_huge_n_ref.py`, which uses arb summation, or the
independent mpmath implementation of the expansion at J = 6 for V >= 1e8.
`make` builds the check program three ways:

- `fisher22_uniform_check`: library defaults (cost-based dispatch);
- `fisher22_uniform_check_sum`: summation only;
- `fisher22_uniform_check_exp`: the expansion whenever it is accurate.

The check program also prints the expansion order for the observed tail
(0 if the expansion is never used). `fisher22_uniform_accuracy.py` groups
results by that column: `exp` or `sum`.

Requires `pip install python-flint mpmath`.

    make
    ./fisher22_uniform_cases.py > cases.txt                 # ~3.9k tables
    ./fisher22_uniform_ref.py < cases.txt > ref.txt         # ~8 min on 10 cores
    for v in "" _sum _exp; do ./fisher22_uniform_check$v < cases.txt > check$v.txt; done
    ./fisher22_uniform_accuracy.py ref.txt check.txt check_sum.txt check_exp.txt -w 20

Results (December 2026, 3,859 tables with N from 2^12 to 2^51), max error in
ULPs:

| build / group                   | tables | p    | log p | mid-p | log mid-p |
|---------------------------------|-------:|-----:|------:|------:|----------:|
| `_exp`, expansion-eligible      |  2,423 |  2.7 |   8.8 |   3.1 |       8.6 |
| default, expansion-eligible     |  2,423 |  2.7 |   8.8 |   3.1 |       8.6 |
| default, summation only         |  1,436 | 29.5 |  20.7 |  31.4 |      20.9 |

Before the dispatch costs were recalibrated for the faster expansion, the
default build summed some expansion-eligible tables (V ~ 5e4-3e5), with
errors of up to 41.5 ULPs. Summation accumulates likelihood ratios in plain
double precision.

Two log-p problems were fixed along the way:

- With p close to 1, log p was computed as log(tail / (tail + centre)).
  For a table at the mode with N ~ 2^50, log mid-p was off by up to 8.5e6
  ULPs. Summation now uses log1p(-centre * P(observed)).
- `hypergeom_ln_prob_dbl()` had errors of up to ~6e4 * 2^-53 on tables with
  an empty cell and a nearly-1 margin ratio: log(q) didn't use the same p as
  the other terms.  It is now within ~8 * 2^-53 * (4 + |log-probability|)
  on 2 million random tables.

Without the p > 0.875 recomputation, log p from the expansion would be off
by up to 6.4e6 ULPs, because T_near + T_far has only ~2^-51 absolute
accuracy.

Speed (Apple M2 Pro): ~1.3-3 us within a few standard deviations of the
mode for N >= ~1e9. Log-p-values above 0.875 take ~4-30 us. Before this
change, summation took ~0.6 ms at N = 1e9 and ~40 ms at N = 1e14. On the
benchmark tables (V = 1e4..6e8, |z| <= 40), the dispatch is within 1.15x
of the faster path on all but one.
