#ifndef __SPECIAL_FUNC_H__
#define __SPECIAL_FUNC_H__

// Copyright (C) 2013-2026 Christopher Chang.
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

#include "plink2_highprec.h"

#ifdef __cplusplus
namespace plink2 {
#endif

// Assumes k <= n are nonnegative integers where ddr_sub(n_ddr, k_ddr) does not
// incur any error in representing n-k.
// Assumes 0 < p,q < 1, p+q=1; one of them may be denormal.
//
// Note that ibeta_power_terms_d_ln() trades off a tiny bit of accuracy for a
// significant speed improvement.
void binom_ln_prob_loader_part1(dd_real k_ddr, dd_real nmk_ddr, dd_real n_ddr, dd_real* stirlerr_ddr_ptr, dd_real* half_lf_ddr_ptr);

dd_real binom_ln_prob_loader_part2(dd_real k_ddr, dd_real nmk_ddr, dd_real n_ddr, dd_real p_ddr, dd_real q_ddr, dd_real stirlerr_ddr, dd_real half_lf_ddr);

dd_real binom_ln_prob_loader(dd_real k_ddr, dd_real n_ddr, dd_real p_ddr, dd_real q_ddr);

// Returns x log(x/np) + np - x, evaluated without cancellation.
dd_real loader_bd0(dd_real x_ddr, dd_real np_ddr);

// k - n*p without the cancellation error of a plain dd product.
dd_real ddr_k_minus_np(dd_real k_ddr, dd_real n_ddr, dd_real p_ddr);

dd_real loader_bd0_d(dd_real x_ddr, dd_real np_ddr, dd_real x_minus_np_ddr);

// Poisson log-pmf via Loader's algorithm.  Assumes k is a nonnegative integer
// < 2^53, and 0 < lambda < 2^960.
dd_real pois_ln_prob_loader(double k, dd_real lambda_ddr);

// log(1+x) - x.
dd_real ddr_log1pmx(dd_real x_ddr);

// Slower, more accurate log(1+x) - x: ~2^{-104} relative error for
// |x| <= 1/2.  (ddr_log1pmx()'s error is ~2^{-70} |x|, which can exceed the
// 2^{-67} budget once multiplied by a large sample size.)  Falls back to
// log1p(x) - x for |x| > 1/2.
dd_real ddr_log1pmx_hp(dd_real x_ddr);

// The following functions are specialized to the range min(a,b)>=40,
// min(p,q)>2^{-960}.  (The Boost source code is a good starting point for
// handling other ranges; R is also good when GPL-2 is not a problem.)

// Returns log((p^a)(q^b) / Beta(a,b))
//       = log((p^a)(q^b)(a+b-1)! / ((a-1)!(b-1)!)).
dd_real ibeta_power_terms_d_ln(double aa, double bb, dd_real p_ddr, dd_real q_ddr, dd_real aq_minus_bp_ddr);

// Returns the reciprocal of the Aroian/DiDonato/Morris continued fraction
// (corresponding to a binomial tail-sum relative-likelihood) if
// midp_complement=0.  If midp_complement is nonzero, a midp-adjustment is
// performed (1 = no complement, 2 = complement).
double ibeta_continued_fraction_recip_d(double aa, double bb, double xx, double yy, dd_real ay_minus_bx_ddr, uint32_t inv, uint32_t midp_complement);

// e^(x^2) * erfc(x) in double precision (Juffa's Chebyshev approximation,
// ~3 ULP maximum error; uses fma()).
double erfcx(double x);

// erfcx(x) for x >= 0 as an unrounded double plus residual correction:
// ~1 ULP max error relative to the exact value (vs. ~1.5 after rounding).
dd_real erfcx_approx_ddr(double x);

// e^(x^2) * erfc(x), ~2^{-60} relative error.
dd_real erfcx_ddr(dd_real x_ddr);

// More accurate e^(x^2) * erfc(x) for x >= 0: ~2^{-80} relative error
// (worst observed ~2^{-84}), enough for the 2^{-67} targets of basym(),
// gasym() and the hypergeometric uniform expansion.  x2_ddr must be x^2,
// computed by the caller (it is often known exactly or more accurately than
// ddr_sqr(x) would give).  ~1-6x slower than erfcx_ddr() (worst near
// x = 2.2), with comparable speed for x < 0.5 and x > 4.
dd_real erfcx_hp_ddr(dd_real x_ddr, dd_real x2_ddr);

double log1pmx(double x);

dd_real basym(dd_real a_ddr, dd_real b_ddr, dd_real lambda_ddr);

// Poisson (b -> infinity) limit of basym_approx(), i.e. Temme's uniform
// asymptotic expansion of the incomplete gamma function ratio, evaluated to
// ordinary (a few ULPs) accuracy.  Assumes aa >= 100 is an integer and
// |aa - lambda| is not much larger than ~0.03 * aa.
// Returns log(P[X >= aa]) if aa >= lambda, and log(P[X <= aa - 1]) otherwise,
// where X ~ Poisson(lambda).
dd_real gasym_approx(double aa, dd_real lambda_ddr);

// High-accuracy (~2^{-83} relative error) variant of gasym_approx(), the
// Poisson limit of basym().  Assumes a >= 2048 and |a - lambda| <= ~0.03 * a.
dd_real gasym(dd_real a_ddr, dd_real lambda_ddr);

// Evaluates regularized incomplete beta function with ordinary (usually off by
// several ULPs) accuracy.
double ibeta_largeab_approx(double aa, double bb, dd_real p_ddr, dd_real q_ddr, dd_real aq_minus_bp_ddr, uint32_t inv, uint32_t midp_complement, uint32_t return_log);

// High-accuracy variant of ibeta_continued_fraction_recip_d().
dd_real ibeta_continued_fraction_ddr(dd_real a_ddr, dd_real b_ddr, double n, dd_real p_ddr, dd_real q_ddr, dd_real aq_minus_bp_ddr);

// Evaluates regularized incomplete beta function with high (<1 ULP error)
// accuracy.
double ibeta_largeab(dd_real a_ddr, dd_real b_ddr, double n, dd_real p_ddr, dd_real q_ddr, dd_real aq_minus_bp_ddr, uint32_t inv, uint32_t return_log);


double QuantileToZscoreD(double p_or_lnp, uint32_t p_is_log);

#ifdef __cplusplus
}
#endif

#endif  // __SPECIAL_FUNC_H__
