Accuracy check for phyper over the full m + n <= 2^900 domain.

`../phyper_accuracy.py` sums pmf terms with MPFR, which stops being practical
once the standard deviation is much past ~1e6.  This directory instead checks
the library's `PhyperHuge()` (used by the R and Python wrappers when
m + n >= 2^52) against references that work at any size:

- `sum`: arb ball arithmetic (python-flint).  The log-likelihood at the start
  point comes from lgamma at ~bitlen(m+n) + 160 bits, and the smaller tail is
  summed with exact term ratios plus a geometric remainder bound.  Used
  whenever the tail needs fewer than 2e5 terms, which includes every table
  with V < 1e8 (V = 1/(1/a + 1/b + 1/c + 1/d) for the four shifted cells).
- `exp`: the uniform asymptotic expansion as implemented independently, in
  mpmath, in `hypergeom_paper/dev/derive/stable.py`, at J = 6 and 600 bits.
  It is only used for V >= 1e8, where its truncation error is ~V^-7.  It's
  cross-checked against J = 5, and tagged `exp?` if the two differ by more
  than 2^-90 relative.

P(X = q), needed for the midp outputs, always comes from arb.

Requires `pip install python-flint mpmath`.

    make
    ./phyper_huge_n_cases.py > cases.txt                       # ~17k cases
    ./phyper_huge_n_ref.py < cases.txt > ref.txt               # ~1 h on 8 cores
    ./phyper_huge_n_check < cases.txt > check.txt
    ./phyper_huge_n_accuracy.py check.txt ref.txt -w 20

All values are float64 (parameters are generated as Python floats and
written with `repr()`), so the cases are reachable from R and Python.
Note that once sigma is below the float64 spacing at the mean (roughly
m + n > 2^106), nearby z-scores round to the same q.  The reachable tables
are then either deep tails (log-output only) or, when the mean happens to be
representable, the |w| ~ 0 centre; the `c` case set covers the latter.

In December 2026, `PhyperHuge()` had max error 0.5 ULP over all eight outputs
(P, Q, log P, log Q, and their midp versions) for all 16,683 cases (7,447
`sum`, 7,755 `exp`, 1,481 support-edge; no `exp?` flags).  (An earlier
fixed-600-bit version of the `exp` reference went negative on one deep-tail
case, which prompted the adaptive precision above.)
