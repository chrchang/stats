Accuracy check for pbinom over the full n <= 2^900 domain.

`../pbinom_accuracy.py` uses an MPFR implementation that sums pmf terms
directly, which stops being practical once n is much past 2^40 near the mean.
This directory provides an independent reference that works for any n:
1400-bit Gauss-Legendre quadrature of the incomplete-beta integral, run as a
C++ driver that calls the library's `Pbinom()` and `PbinomApprox()` directly.

Requires MPFR and GMP (e.g. `brew install mpfr`).

    make
    ./pbinom_huge_n_cases.py > cases.txt                  # ~12k cases
    split -n l/8 cases.txt part_                          # optional: parallelize
    for f in part_*; do ./pbinom_huge_n_ref < $f > out_$f.txt & done; wait
    ./pbinom_huge_n_accuracy.py out_part_*.txt

(macOS `split` lacks `-n l/8`; use e.g.
`awk '{print > sprintf("part_%d", NR%8)}' cases.txt` instead.)  Each case takes
~0.2 s.

Checking the reference itself:

    ./pbinom_huge_n_cases.py -s s > small.txt
    ./pbinom_huge_n_ref sum < small.txt   # vs. direct MPFR summation
    ./pbinom_huge_n_ref gl < cases.txt    # 64- vs. 48-point Gauss-Legendre

(`sum` skips cases needing more than 2e7 terms per side, but only after trying,
so keep it to the small-n set.)

In December 2026 these agreed with the quadrature to ~1e-92 and ~3e-76 in
ln P (absolute) respectively, and `Pbinom()` had max error 0.72 ULP over all three case
sets.
