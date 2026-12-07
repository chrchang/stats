#ifndef __HYPERGEOM_DETAIL_H__
#define __HYPERGEOM_DETAIL_H__

// Fisher's Exact Test library, copyright (C) 2013-2026 Christopher Chang.
//
// This program is free software: you can redistribute it and/or modify it
// under the terms of the GNU General Public License as published by the Free
// Software Foundation, either version 3 of the License, or (at your option)
// any later version.
//
// This program is distributed in the hope that it will be useful, but WITHOUT
// ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
// FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for
// more details.
//
// You should have received a copy of the GNU General Public License
// along with this program.  If not, see <http://www.gnu.org/licenses/>.

#include "plink2_base.h"
#include "plink2_highprec.h"

#ifdef __cplusplus
namespace plink2 {
#endif

// Support routines specific to the hypergeometric distribution.
//
// m11/m12/m21/m22 refer to cells in a 2x2 contingency table.

// Slightly smaller than use_tdr_for_binom_lnprob() threshold since the sum has
// more terms.  (But this may become obsolete?)
HEADER_INLINE uint32_t use_tdr_for_hypergeom_lnprob(double obs_tot) {
  return (obs_tot >= (1LL << 35));
}

// Returns accurate log of
//
//   (m11+m12)! (m21+m22)! (m11+m21)! (m12+m22)!
//   -------------------------------------------
//     m11! m12! m21! m22! (m11+m12+m21+m22)!
//
// Accuracy: the result is exactly 0 when the probability is 1 (a zero margin).
// Otherwise absolute error is ~2^{-90} or better: for totals < 256 (summed
// log-factorials), the worst case found in testing was 2^{-92.9}; for larger
// totals (Loader's algorithm), the bound is ~2^{-80} and the worst case
// measured on small tables was 2^{-96.0}.  When the log-probability is close
// to 0, relative error is controlled separately (see the implementation).
//
// What callers need (checked Dec 2026):
// - HypergeomMassDdr(), behind Python/R dhyper(): returns exp(result) or the
//   result itself with <1 ULP error.  exp() needs absolute error well below
//   2^{-53}; logp needs relative error well below 2^{-53}, which is why
//   log-probabilities near 0 get special handling.
// - Phyper(), PhyperApprox(), QhyperUniform(), and the Fisher 2x2/2xk tail code
//   (Fisher22FarTailSum(), Fisher22RefineLnP(), Fisher22TwoSidedPUniform(),
//   Fisher2xTailBeyond()) only use the result as a scale factor, exp(result)
//   times a sum of relative likelihoods, or subtract it from another log.  So
//   absolute error d becomes relative error ~d in their results, against a
//   budget of ~2^{-67} for the non-approximate functions; ~2^{-80} or better
//   leaves a wide margin.
// - No caller uses it to decide ties between tables (HypergeomCompare() and
//   Fisher2xkCompare() do that exactly), so it doesn't need to be correctly
//   rounded or to return identical values for equal-probability tables.
// - Of these, only HypergeomMassDdr(), Phyper() (left of the mode),
//   PhyperApprox() (left of the mode, logp=false), and Fisher2xTailBeyond()'s
//   summation path can see totals < 256; the others are gated on variances far
//   above the <= ~16 possible there.  So the dispatch cost estimates elsewhere
//   that assume ~1.6 us per call are still right where they apply.
dd_real hypergeom_ln_prob_loader(dd_real m11_ddr, dd_real m12_ddr, dd_real m21_ddr, dd_real m22_ddr);

// Double-precision variant of hypergeom_ln_prob_loader().  Absolute error is
// a small multiple of 2^{-53} * (1 + z^2/2), where z is the table's distance
// from the mean in standard deviations.
double hypergeom_ln_prob_dbl(double m11, double m12, double m21, double m22);

HEADER_INLINE dd_real hypergeom_ln_prob_d(double m11, double m12, double m21, double m22) {
  return hypergeom_ln_prob_loader(ddr_maked(m11), ddr_maked(m12), ddr_maked(m21), ddr_maked(m22));
}

// Returns positive value if m22 = obs_m22 + m22_incr has higher probability
// than m22 = obs_m22, 0 if identical probability, and negative value if lower
// probability.
// If neg_numer_tdr has not been computed yet, set its x[0] to DBL_MAX; it will
// be filled in if necessary.
intptr_t HypergeomCompare(uint64_t obs_m11, uint64_t obs_m12, uint64_t obs_m21, uint64_t obs_m22, int64_t m22_incr, td_real* neg_numer_tdr_ptr, double* dbl_ptr);

HEADER_INLINE intptr_t HypergeomCompareDdr(uint64_t obs_m11, uint64_t obs_m12, uint64_t obs_m21, uint64_t obs_m22, int64_t m22_incr, dd_real neg_numer_ddr, double* dbl_ptr) {
  td_real neg_numer_tdr = {{neg_numer_ddr.x[0], neg_numer_ddr.x[1], DBL_MAX}};
  return HypergeomCompare(obs_m11, obs_m12, obs_m21, obs_m22, m22_incr, &neg_numer_tdr, dbl_ptr);
}

#ifdef __cplusplus
}
#endif

#endif  // __HYPERGEOM_DETAIL_H__
