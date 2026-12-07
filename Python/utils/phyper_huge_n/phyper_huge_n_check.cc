// Reads "tag q m n k" lines (R phyper() parameterization) on stdin, and for
// each writes the line followed by PhyperHuge() values in hex:
//   P(X <= q), P(X > q), log P(X <= q), log P(X > q),
// then the same four with midp.
#include <stdio.h>
#include <stdlib.h>

#include "include/hypergeom.h"

int main() {
  char tag[256];
  char qs[64];
  char ms[64];
  char ns[64];
  char ks[64];
  while (scanf("%255s %63s %63s %63s %63s", tag, qs, ms, ns, ks) == 5) {
    const double q = strtod(qs, nullptr);
    const double m = strtod(ms, nullptr);
    const double n = strtod(ns, nullptr);
    const double k = strtod(ks, nullptr);
    printf("%s %s %s %s %s", tag, qs, ms, ns, ks);
    for (unsigned midp = 0; midp != 2; ++midp) {
      for (unsigned logp = 0; logp != 2; ++logp) {
        for (unsigned upper = 0; upper != 2; ++upper) {
          printf(" %a", plink2::PhyperHuge(q, m, plink2::ddr_maked(n), k, !upper, midp, logp));
        }
      }
    }
    printf("\n");
  }
  return 0;
}
