// Reads "tag m11 m12 m21 m22" lines and prints, for each,
//   tag m11 m12 m21 m22 p lnp pmid lnpmid order center
// where p..lnpmid are Fisher22TwoSidedP() results as %a hex floats, and
// order/center describe the observed tail's expansion (order 0 if
// Fisher22TwoSidedP() can't use the expansion at all; otherwise the build
// variant decides).
#include <cstdio>
#include <cstdlib>
#include <cstring>

#include "fisher.h"
#include "hypergeom_uniform.h"

int main() {
  char tag[256];
  double v[4];
  while (scanf("%255s %lf %lf %lf %lf", tag, &v[0], &v[1], &v[2], &v[3]) == 5) {
    const int64_t m11 = static_cast<int64_t>(v[0]);
    const int64_t m12 = static_cast<int64_t>(v[1]);
    const int64_t m21 = static_cast<int64_t>(v[2]);
    const int64_t m22 = static_cast<int64_t>(v[3]);
    printf("%s %.17g %.17g %.17g %.17g", tag, v[0], v[1], v[2], v[3]);
    for (int midp = 0; midp != 2; ++midp) {
      for (int logp = 0; logp != 2; ++logp) {
        printf(" %a", plink2::Fisher22TwoSidedP(m11, m12, m21, m22, midp, logp));
      }
    }
    // Normalize as in Fisher22TwoSidedP().
    double a = v[0], b = v[1], c = v[2], d = v[3];
    double tmp;
    if (a < d) { tmp = a; a = d; d = tmp; }
    if (b < c) { tmp = b; b = c; c = tmp; }
    if (a * d > b * c) { tmp = a; a = b; b = tmp; tmp = c; c = d; d = tmp; }
    uint32_t order = 0;
    uint32_t center = 0;
    if ((c >= 1) && ((a + 1) * (d + 1) < b * c)) {
      double tail_terms, vv;
      order = plink2::HypergeomUniformApproxOrder(a, b, c, d, &tail_terms, &vv, &center);
    }
    printf(" %u %u\n", order, center);
    fflush(stdout);
  }
  return 0;
}
