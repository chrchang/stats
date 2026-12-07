#ifndef __HYPERGEOM_H__
#define __HYPERGEOM_H__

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

#include "hypergeom_detail.h"
#include "plink2_base.h"
#include "plink2_highprec.h"

// The main ideas behind these hypergeometric-distribution functions (which
// are shared by the Fisher's Exact Test implementations in fisher.h) are:
// 1. It is expensive to evaluate the (log-)probability of a contingency table
//    from scratch, but cheap to compute the likelihood-ratio between a pair of
//    adjacent contingency tables.  Both Fisher's exact test and the
//    {p,q}hyper() functions involve summing probabilities of many adjacent
//    contingency tables; we express these sums as
//      <probability of starting table> * <multiplier>
//    and calculate the multiplier by repeatedly applying the likelihood-ratio
//    formula.
// 2. Log-probabilities drop off at a faster-than-quadratic rate as one moves
//    away from the mode.  When relative errors around 2^{-53} (float64) or
//    even 2^{-24} (float32) are acceptable, it's ok to ignore contingency
//    tables with probabilities less than roughly that multiple of the starting
//    contingency table's probability; for common large cases, we can ignore
//    most tables.
// 3. With the help of the QD high-precision library, we can evaluate the
//    log-probability of a single contingency table to better-than-float64
//    precision, and accumulate partial sums with better-than-float64 precision
//    when worthwhile.  This lets us achieve much higher accuracy *and* much
//    higher speed than widely-used implementations at the same time!
// 4. Even with idea #2, summing a tail costs O(sigma) table evaluations when
//    the tail boundary is within a few standard deviations of the mode, which
//    adds up for huge tables.  For those, the uniform (double-saddlepoint /
//    Temme erfc) asymptotic expansion in hypergeom_uniform.h evaluates the
//    tail in O(1) time instead, as
//      Phi(w) + phi(w) * <correction>,
//    where w is a signed square root of the (midpoint-shifted) table's
//    deviance from its expected cell counts, and the correction is a finite
//    series in inverse powers of the local variance V; for large enough V,
//    the truncation error falls below the target precision.  It comes in
//    three variants: double precision (PhyperApprox()), double-double
//    (Phyper(), and Qhyper()'s cdf evaluations), and double-double with
//    scaled inputs for tables too large to represent exactly (PhyperHuge(),
//    up to N ~ 2^900).  Each caller only uses it where it is accurate and
//    predicted to be faster than direct summation.

#ifdef __cplusplus
namespace plink2 {
#endif

HEADER_INLINE double HypergeomMassDdr(dd_real m11_ddr, dd_real m12_ddr, dd_real m21_ddr, dd_real m22_ddr, uint32_t logp) {
  const dd_real ln_prob_ddr = hypergeom_ln_prob_loader(m11_ddr, m12_ddr, m21_ddr, m22_ddr);
  if (logp) {
    return ln_prob_ddr.x[0];
  }
  return ddr_exp(ln_prob_ddr).x[0];
}

HEADER_INLINE double HypergeomMass(double m11, double m12, double m21, double m22, uint32_t logp) {
  return HypergeomMassDdr(ddr_maked(m11), ddr_maked(m12), ddr_maked(m21), ddr_maked(m22), logp);
}

double PhyperApprox(int64_t obs_m11, int64_t obs_m12, int64_t obs_m21, int64_t obs_m22, uint32_t m11_is_greater_alt, int32_t midp, uint32_t logp);

double Phyper(int64_t obs_m11, int64_t obs_m12, int64_t obs_m21, int64_t obs_m22, uint32_t logp);

// Hypergeometric cdf for tables too large for Phyper(), with the R phyper()
// parameterization: P(X <= q) (or P(X > q) if !lower_tail), where X is the
// number of white balls drawn when drawing k balls without replacement from
// an urn with m white and n black balls.  If midp is set, half of P(X = q)
// is moved to the other side.
// q, m, n, and k must be nonnegative integers, with k <= m + n and
// m + n <= 2^901.  n is a dd_real so that scipy-style callers, which specify
// the population size M instead, can pass M - n exactly; the others are
// float64.  q may lie outside the support (and can be negative).
// Aims for <1 ULP relative error, like Phyper().  Cost is O(1) when the
// uniform expansion applies, and otherwise at most a few thousand dd_real
// summation steps.  Subnormal results are rounded correctly; callers may
// flush them.
double PhyperHuge(double q, double m, dd_real n_ddr, double k, uint32_t lower_tail, uint32_t midp, uint32_t logp);

// If upper_tail is false, returns the smallest k for which cdf(k) >= p (or
// exp(lnp)).  If upper_tail is true, returns the smallest k for which
// P(X > k) <= p; this is accurate even when p is tiny.
int64_t Qhyper(dd_real p_or_lnp_ddr, int64_t ac, int64_t bd, int64_t ab, uint32_t logp, uint32_t upper_tail);

// Nudges the target by half an ulp in the direction that makes an exact tie
// resolve as in R (down for the lower tail, up for the upper tail) before
// calling Qhyper().
HEADER_INLINE int64_t QhyperHalfUlp(dd_real p_or_lnp_ddr, int64_t ac, int64_t bd, int64_t ab, uint32_t logp, uint32_t upper_tail) {
  // Exact boundary values (p = 0 or 1, ln p = 0 or -inf) are not nudged; the
  // callee maps them to the ends of the support.
  const double dxx = fabs(p_or_lnp_ddr.x[0]);
  const uint32_t is_boundary = logp? (dxx == INFINITY_D) : (p_or_lnp_ddr.x[0] == 1.0);
  if ((dxx > DBL_MIN) && (!is_boundary)) {
    const double half_ulp = 0.5 * (dxx - prev_float64(dxx));
    p_or_lnp_ddr = ddr_addd(p_or_lnp_ddr, upper_tail? half_ulp : -half_ulp);
  }
  return Qhyper(p_or_lnp_ddr, ac, bd, ab, logp, upper_tail);
}

// Probable todos:
// - Function implementing 2xk for k>2, recursion can just follow how
//   Fisher23P builds on 2x2
// - Function implementing jxk for 3<=j<=k; recursive function can take a
//   parameter specifying the column number in the bottom row to iterate over
//   (bottom-row values further to the right are locked during the function
//   call).  I expect the function would rarely be worth using over simulation
//   when j>3 (complexity is roughly O(n^{(j-1)(k-1)/2})), but O(n^2) for j=k=3
//   seems likely to be a good deal.

#ifdef __cplusplus
}
#endif

#endif  // __HYPERGEOM_H__
