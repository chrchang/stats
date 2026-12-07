#ifndef __BINOM_H__
#define __BINOM_H__

// Binomial Exact Test library, copyright (C) 2013-2026 Christopher Chang.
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

// The main ideas behind the binomial test implementation are:
// 1. It is expensive to evaluate the (log-)probability of an outcome from
//    scratch, but cheap to compute the likelihood-ratio between a pair of
//    adjacent outcomes.  Both the binomial test and the {p,q}binom() functions
//    involve summing probabilities of many adjacent contingency tables; we can
//    express these sums as
//      <probability of starting table> * <multiplier>
//    and calculate the multiplier by repeatedly applying the likelihood-ratio
//    formula.
// 2. Log-probabilities drop off at a faster-than-quadratic rate as one moves
//    away from the mode.  When relative errors around 2^{-53} (float64) or
//    even 2^{-24} (float32) are acceptable, it's ok to ignore outcomes with
//    probabilities less than ~that multiple of the starting outcome's
//    probability; for common large cases, we can ignore most outcomes.
// 3. With the help of the QD high-precision library, we can evaluate the
//    log-probability of a single outcome to better-than-float64 precision, and
//    accumulate partial sums with better-than-float64 precision when
//    worthwhile.
//
// For large cases, we also utilize Catherine Loader's dbinom() algorithm and
// the BFRAC+BASYM components of DiDonato and Morris's pbinom() algorithm.

// Assumes 0 <= k <= n, k log n < DBL_MAX/2.
double LnBinomCoeff(double n, double k);

// Assumes 0 <= k <= n <= DBL_MAX, 0 < p < 1.  Denormal p ok.
double BinomMass(double k, double n, double p, uint32_t logp);

// Pbinom() and PbinomApprox() return nan when obs_k is nan.
double PbinomApprox(double obs_k, double n, td_real p_tdr, int32_t complement, int32_t midp, uint32_t logp);

HEADER_INLINE double BinomOneSidedP(double obs_k, double n, td_real p_tdr, uint32_t succ_is_greater_alt, int32_t midp, uint32_t logp) {
  const int32_t k_decr = succ_is_greater_alt && (!midp);
  if (k_decr && (obs_k == 0)) {
    return logp? 0.0 : 1.0;
  }
  return PbinomApprox(obs_k - k_decr, n, p_tdr, succ_is_greater_alt, midp, logp);
}

double Pbinom(double obs_k, double n, td_real p_tdr, int32_t complement, uint32_t logp);

// If upper_tail is false, returns the smallest k for which cdf(k) >= targetp
// (or exp(target_lnp)).  If upper_tail is true, returns the smallest k for
// which P(X > k) <= targetp; this is accurate even when targetp is tiny.
int64_t Qbinom(dd_real targetp_or_lnp_ddr, int64_t n, td_real succp_tdr, uint32_t log_target, uint32_t upper_tail);

// Nudges the target by half an ulp in the direction that makes an exact tie
// resolve as in R (down for the lower tail, up for the upper tail) before
// calling Qbinom().
HEADER_INLINE int64_t QbinomHalfUlp(dd_real targetp_or_lnp_ddr, int64_t n, td_real succp_tdr, uint32_t log_target, uint32_t upper_tail) {
  // Exact boundary values (p = 0 or 1, ln p = 0 or -inf) are not nudged; the
  // callee maps them to the ends of the support.
  const double dxx = fabs(targetp_or_lnp_ddr.x[0]);
  const uint32_t is_boundary = log_target? (dxx == INFINITY_D) : (targetp_or_lnp_ddr.x[0] == 1.0);
  if ((dxx > DBL_MIN) && (!is_boundary)) {
    const double half_ulp = 0.5 * (dxx - prev_float64(dxx));
    targetp_or_lnp_ddr = ddr_addd(targetp_or_lnp_ddr, upper_tail? half_ulp : -half_ulp);
  }
  return Qbinom(targetp_or_lnp_ddr, n, succp_tdr, log_target, upper_tail);
}

double BinomTwoSidedP(int64_t obs_succ, int64_t obs_tot, td_real p_tdr, int32_t midp, uint32_t logp);

#ifdef __cplusplus
}
#endif

#endif  // __BINOM_H__
