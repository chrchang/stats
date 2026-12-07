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

#include <math.h>

#include "hypergeom_detail.h"
#include "hypergeom_uniform.h"
#include "plink2_float.h"
#include "plink2_highprec.h"
#include "special_func.h"

#ifdef __cplusplus
namespace plink2 {
#endif

// Cheap approximation of the hypergeometric distribution's variance.  (Uses
// mxx instead of mxx - 1 in the denominator since we don't need precision
// here, and this avoids a division by zero.)
static inline double hypergeom_variance_approx(double m11, double m12, double m21, double m22) {
  const double mxx = m11 + m12 + m21 + m22;
  return ((m11 + m12) * (m21 + m22) / mxx) * ((m11 + m21) * (m12 + m22) / mxx) / mxx;
}

// When the observed table is >= kPhyperApproxRtailOnlyMinZ standard
// deviations to the right of the mean, PhyperApprox() may sum only the right
// tail (after an lfact-based starting log-likelihood evaluation), instead of
// also summing the entire left side for normalization.
//
// Near the mode, the right-tail-only computation is less accurate than the
// original left_sum / (left_sum + right_sum) computation (2-6x higher RMS
// relative error for n ~2^20..2^32), presumably because the latter cancels out
// most of the error shared by the two likelihood chains, while the speed
// benefit is only ~2x.  Hence the z threshold.
#ifndef PHYPER_APPROX_RTAIL_ONLY_MIN_Z
#  define PHYPER_APPROX_RTAIL_ONLY_MIN_Z 2.0
#endif
static const double kPhyperApproxRtailOnlyMinZ = PHYPER_APPROX_RTAIL_ONLY_MIN_Z;

// The starting log-likelihood is evaluated with the ~40x faster
// hypergeom_ln_prob_dbl() instead of hypergeom_ln_prob_d() when the former's
// absolute error, ~2^{-53} * z^2, doesn't significantly increase the return
// value's relative error.  That's the case when:
// - We're returning 1 - q (logp=false): q's relative error is irrelevant.
// - We're returning log(1 - q) (logp=true), and z^2 is less than this value.
//   (With z ~8-12, hypergeom_ln_prob_dbl() increases RMS relative error by up
//   to 2-5x for n ~2^20; with z ~20-37, 10-100x.)
#ifndef PHYPER_APPROX_DBL_LNPROB_MAX_Z2
#  define PHYPER_APPROX_DBL_LNPROB_MAX_Z2 50.0
#endif
static const double kPhyperApproxDblLnprobMaxZ2 = PHYPER_APPROX_DBL_LNPROB_MAX_Z2;

// Minimum variances for the right-tail-only path to be faster, when using
// hypergeom_ln_prob_dbl() (~0.04us) and hypergeom_ln_prob_d() (~1.6us),
// respectively.  (Measured on Apple M-series.)
#ifndef PHYPER_APPROX_RTAIL_ONLY_MIN_VARIANCE_DBL
#  define PHYPER_APPROX_RTAIL_ONLY_MIN_VARIANCE_DBL 48.0
#endif
static const double kPhyperApproxRtailOnlyMinVarianceDbl = PHYPER_APPROX_RTAIL_ONLY_MIN_VARIANCE_DBL;
#ifndef PHYPER_APPROX_RTAIL_ONLY_MIN_VARIANCE_DDR
#  define PHYPER_APPROX_RTAIL_ONLY_MIN_VARIANCE_DDR 8192.0
#endif
static const double kPhyperApproxRtailOnlyMinVarianceDdr = PHYPER_APPROX_RTAIL_ONLY_MIN_VARIANCE_DDR;

// When logp is false and the observed table is >~9 standard deviations right
// of the mean, PhyperApprox()'s left-sum overflow-based early exit only needs
// ~sigma/z steps, so we additionally require sigma >= this times z before
// using the right-tail-only path.
#ifndef PHYPER_APPROX_RTAIL_ONLY_MIN_SIGMA_PER_Z
#  define PHYPER_APPROX_RTAIL_ONLY_MIN_SIGMA_PER_Z 3.5
#endif
static const double kPhyperApproxRtailOnlyMinSigmaPerZ = PHYPER_APPROX_RTAIL_ONLY_MIN_SIGMA_PER_Z;

ENUM_U31_DEF_START()
  kPhyperApproxRtailNone,
  kPhyperApproxRtailDbl,
  kPhyperApproxRtailDdr
ENUM_U31_DEF_END(PhyperApproxRtailMode);

// Assumes we're at or to the right of the mode.
static inline PhyperApproxRtailMode PhyperApproxGetRtailMode(double m11, double m12, double m21, double m22, uint32_t logp) {
  const double variance = hypergeom_variance_approx(m11, m12, m21, m22);
  if (variance < kPhyperApproxRtailOnlyMinVarianceDbl) {
    return kPhyperApproxRtailNone;
  }
  const double mxx = m11 + m12 + m21 + m22;
  const double dist_from_mean = m11 - (m11 + m12) * (m11 + m21) / mxx;
  const double dist2 = dist_from_mean * dist_from_mean;
  if ((dist_from_mean < 0) || (dist2 < kPhyperApproxRtailOnlyMinZ * kPhyperApproxRtailOnlyMinZ * variance)) {
    return kPhyperApproxRtailNone;
  }
  if (logp) {
    if (dist2 < kPhyperApproxDblLnprobMaxZ2 * variance) {
      return kPhyperApproxRtailDbl;
    }
    return (variance >= kPhyperApproxRtailOnlyMinVarianceDdr)? kPhyperApproxRtailDdr : kPhyperApproxRtailNone;
  }
  // z^2 > 2 * 54 * ln(2) roughly corresponds to p-value rounding to 1.
  // In that case, require sigma >= k*z  <=>  sigma^2 >= k * dist_from_mean.
  if ((dist2 > 75.0 * variance) && (variance < kPhyperApproxRtailOnlyMinSigmaPerZ * dist_from_mean)) {
    return kPhyperApproxRtailNone;
  }
  return kPhyperApproxRtailDbl;
}

// Double-precision analogue of join_log_and_nonlog().
static inline double join_log_and_nonlog_dbl(double lnprob, double mult, uint32_t logp) {
  if (logp) {
    return lnprob + log(mult);
  }
  if (lnprob > -704.0) {
    return exp(lnprob) * mult;
  }
  // Avoid a denormal intermediate result.
  return exp(lnprob + 64 * kLn2) * mult * k2m64;
}

// PhyperApprox() uses the double-precision uniform expansion
// (HypergeomUniformApproxTail()) when it is accurate and predicted to be
// faster than summation.  Costs are in ns (Apple M2 Pro, December 2026).
// Summation: ~1.27 ns per step, and the step count predicted below is ~10%
// high, so ~1.15 ns per predicted term; plus a fixed cost that depends on
// the path: ~40 ns when both sides of the mode are summed, ~70 ns when only
// one tail is summed after a hypergeom_ln_prob_dbl() evaluation, and
// ~1.6 us (left tail) or ~2.1 us (right tail) with hypergeom_ln_prob_d().
// The expansion, end to end: ~280 ns (J = 1), ~360 ns (J = 2); with the
// centre scheme ~530 ns (J = 1), ~840 ns (J = 2, 4 nodes) or ~1140 ns
// (J = 2, 6 nodes, V < 1e6).
#ifndef PHYPER_APPROX_SUM_TERM_COST
#  define PHYPER_APPROX_SUM_TERM_COST 1.15
#endif
#ifndef PHYPER_APPROX_SUM_FIXED_COST
#  define PHYPER_APPROX_SUM_FIXED_COST 40.0
#endif
static const double kPhyperApproxSumDblLnprobCost = 70.0;
static const double kPhyperApproxSumLeftDdrLnprobCost = 1600.0;
static const double kPhyperApproxSumRightDdrLnprobCost = 2100.0;
static const double kPhyperApproxUniformCost[3] = {0.0, 280.0, 360.0};
static const double kPhyperApproxUniformCenterCost[3] = {0.0, 530.0, 840.0};
static const double kPhyperApproxUniformCenter6Cost = 1140.0;

// Returns 1 or 2 if PhyperApprox() should use HypergeomUniformApproxTail()
// with that order for P(X <= m11), and 0 otherwise.
static uint32_t PhyperApproxUniformOrder(double m11, double m12, double m21, double m22, uint32_t logp) {
  if ((m12 == 0) || (m21 == 0)) {
    return 0;
  }
  // Cells shifted by the midpoint correction.
  const double aa = m11 + 0.5;
  const double bb = m12 - 0.5;
  const double cc = m21 - 0.5;
  const double dd = m22 + 0.5;
  const double vv = 1.0 / (1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd);
  if (vv < HYPERGEOM_UNIFORM_APPROX_J2_MIN_V) {
    return 0;
  }
  const double mxx = aa + bb + cc + dd;
  const double dev = m11 * m22 - m12 * m21 + 0.5 * mxx;
  // Distance from the mean (of the unshifted table), in units of x.
  const double dist = (dev - 0.5 * mxx) / mxx;
  const double variance = hypergeom_variance_approx(m11, m12, m21, m22);
  if ((!logp) && (dev > 0)) {
    // If the upper tail is far below 2^{-54}, the result rounds to 1, and the
    // summation code's early exit is much cheaper.  Since t increases with
    // x, with dt/dx = 1/V,
    //   w^2/2 = h(delta) >= delta^2 / (2 V_max),  delta = dev/N,
    // where 1/V >= 4/K + 4/(N-K), 4/n + 4/(N-n).  h > 40 implies an upper
    // tail < 2^{-57}.
    const double v_max = 0.25 * MINV((m11 + m12) * ((m21 + m22) / mxx), (m11 + m21) * ((m12 + m22) / mxx));
    const double delta = dev / mxx;
    if (delta * delta > 80.0 * v_max) {
      return 0;
    }
    // Tighter: P(X > m11) <= pmf(m11) r / (1 - r), with r the first
    // rightward likelihood ratio (ratios decrease to the right).
    if (dist * dist > 25.0 * variance) {
      const double rr = m12 * m21 / ((m11 + 1) * (m22 + 1));
      if (hypergeom_ln_prob_dbl(m11, m12, m21, m22) + log(rr / (1 - rr)) < -57 * kLn2) {
        return 0;
      }
    }
  }
  const double tt = log1p(dev / (bb * cc));
  const double abs_t = fabs(tt);
  // Predicted length of a double-precision tail sum.
  const double tail_terms = 76.2 / (sqrt(tt * tt + 76.2 / vv) + abs_t);
  if (tail_terms <= HYPERGEOM_UNIFORM_APPROX_MIN_TAIL_TERMS) {
    return 0;
  }
  const uint32_t order = (vv >= HYPERGEOM_UNIFORM_APPROX_J1_MIN_V)? 1 : 2;
  // Summation cost, mirroring the branches of PhyperApprox(): the observed
  // tail alone when at least 2 sigma right of the mean (right-tail-only
  // mode) or far enough left that the mode-normalized sum would overflow;
  // otherwise also from the observed table across the mode and through
  // the other tail.
  // The one-sided paths start with a log-probability evaluation: double
  // precision for the right tail, except with logp beyond
  // kPhyperApproxDblLnprobMaxZ2; double precision for the left tail iff
  // logp.  (PhyperApproxGetRtailMode()'s other exceptions only apply to
  // smaller variances, or to tables whose p-value rounds to 1, handled
  // above.)
  double sum_terms = tail_terms;
  double sum_fixed_cost = PHYPER_APPROX_SUM_FIXED_COST;
  if (dev > 0) {
    if (dist * dist >= kPhyperApproxRtailOnlyMinZ * kPhyperApproxRtailOnlyMinZ * variance) {
      sum_fixed_cost = (logp && (dist * dist >= kPhyperApproxDblLnprobMaxZ2 * variance))? kPhyperApproxSumRightDdrLnprobCost : kPhyperApproxSumDblLnprobCost;
    } else {
      sum_terms += fabs(dist) + sqrt(76.2 * vv);
    }
  } else {
    if (-dist * abs_t >= 656) {
      sum_fixed_cost = logp? kPhyperApproxSumDblLnprobCost : kPhyperApproxSumLeftDdrLnprobCost;
    } else {
      sum_terms += fabs(dist) + sqrt(76.2 * vv);
    }
  }
  const double sum_cost = sum_fixed_cost + PHYPER_APPROX_SUM_TERM_COST * sum_terms;
  // |w| ~ |t| sqrt(V); the centre scheme is used for |w| < 3.5.
  double uniform_cost;
  if (abs_t * sqrt(vv) >= 3.5) {
    uniform_cost = kPhyperApproxUniformCost[order];
  } else if ((order == 1) || (vv >= 1e6)) {
    uniform_cost = kPhyperApproxUniformCenterCost[order];
  } else {
    uniform_cost = kPhyperApproxUniformCenter6Cost;
  }
  return (sum_cost > uniform_cost)? order : 0;
}

// P(X <= m11) - (midp? pmf(m11)/2 : 0), or its log, via the double-precision
// uniform expansion.
static double PhyperApproxUniform(double m11, double m12, double m21, double m22, uint32_t order, int32_t midp, uint32_t logp) {
  double ln_scale;
  double ln_scale_lo;
  double mant;
  const uint32_t is_upper = HypergeomUniformApproxTail(m11, m12, m21, m22, order, &ln_scale, &ln_scale_lo, &mant);
  // far tail = mant * exp(ln_scale + ln_scale_lo)
  mant += mant * ln_scale_lo;
  // half_pmf_rel = (pmf(m11)/2) / exp(ln_scale).  pmf(m11) <= far tail when
  // is_upper is false, and far tail <~ 1/2 otherwise, so this can't
  // overflow.
  double half_pmf_rel = 0.0;
  if (midp) {
    // (The difference must be formed in dd: both terms can be ~-700.)
    half_pmf_rel = 0.5 * exp(ddr_subd(hypergeom_ln_prob_d(m11, m12, m21, m22), ln_scale).x[0]);
  }
  if (!is_upper) {
    const double scaled = mant - half_pmf_rel;
    if (logp) {
      return ln_scale + log(scaled);
    }
    return join_log_and_nonlog_dbl(ln_scale, scaled, 0);
  }
  // 1 - (upper tail P(X > m11) + pmf(m11)/2)
  const double qq = join_log_and_nonlog_dbl(ln_scale, mant + half_pmf_rel, 0);
  return logp? log1p(-qq) : (1 - qq);
}

// obs_m11 + obs_m12 + obs_m21 + obs_m22 assumed to be <2^52.  (I'll keep the
// old Fisher's 2x2 exact test variable names since they're relatively
// self-explanatory, and scipy and R don't agree on hypergeometric-distribution
// parameterization.)
// See Phyper() below for a higher-accuracy variant of this function; this one
// mostly avoids use of dd_reals.
// TODO: learn more about continued fractions, and investigate whether
// something like the TOMS 708 algorithm can help here.
double PhyperApprox(int64_t obs_m11, int64_t obs_m12, int64_t obs_m21, int64_t obs_m22, uint32_t m11_is_greater_alt, int32_t midp, uint32_t logp) {
  // Normalize.
  if (obs_m11 < obs_m22) {
    swap_i64(&obs_m11, &obs_m22);
  }
  if (obs_m12 < obs_m21) {
    swap_i64(&obs_m12, &obs_m21);
  }
  // Flipping m11<->m12 and m21<->m22 also flips the direction of the
  // alternative hypothesis.  So we flip on m11-is-greater alternative
  // hypothesis here to allow the rest of the code to assume m11-is-less.
  //
  // Note that 'm11_is_greater_alt' isn't equivalent to 'complement': (if midp
  // is false) it includes the starting table while 'complement' excludes it.
  // Might want to change the interface.
  if (m11_is_greater_alt) {
    swap_i64(&obs_m11, &obs_m12);
    swap_i64(&obs_m21, &obs_m22);
  }
  double m11 = obs_m11;
  double m12 = obs_m12;
  double m21 = obs_m21;
  double m22 = obs_m22;
  {
    const uint32_t uniform_order = PhyperApproxUniformOrder(m11, m12, m21, m22, logp);
    if (uniform_order) {
      return PhyperApproxUniform(m11, m12, m21, m22, uniform_order, midp, logp);
    }
  }
  if (m11 * m22 >= m12 * m21) {
    // We're at or to the right of the mode.
    // Start by computing an upper bound on the right-sum, and then iterating
    // leftward until we either know the p-value > 1 - logp? DBL_MIN : 2^{-54}
    // (at which point we just return log(1) or 1; in the logp case, don't want
    // to risk imposing a surprising denormal-handling performance penalty for
    // no good reason), or remaining left likelihoods are smaller than the
    // prevision limit.
    const double first_right_mult = m12 * m21 / ((m11 + 1) * (m22 + 1));
    // r + r^2 + ... = r / (1-r)
    const double right_upper_bound = 0.5 * midp + first_right_mult / (1 - first_right_mult);
    if (right_upper_bound == 0.0) {
      // p-value is exactly 1 when m12*m21==0 and midp is false
      return logp? 0 : 1;
    }
    const PhyperApproxRtailMode rtail_mode = PhyperApproxGetRtailMode(m11, m12, m21, m22, logp);
    if (rtail_mode != kPhyperApproxRtailNone) {
      // Evaluate Q := (right-tail mass) + 0.5 * midp * pmf(obs) directly,
      // starting from an lfact-based log-likelihood for the observed table,
      // and return 1 - Q.  See the analogous Phyper() code path.
      const uint32_t use_dbl_lnprob = (rtail_mode == kPhyperApproxRtailDbl);
      dd_real ln_obs_ddr;
      if (use_dbl_lnprob) {
        ln_obs_ddr = ddr_maked(hypergeom_ln_prob_dbl(m11, m12, m21, m22));
      } else {
        ln_obs_ddr = hypergeom_ln_prob_d(m11, m12, m21, m22);
      }
      const double ln_obs = ln_obs_ddr.x[0];
      // Slack accounts for log() and ln_obs rounding error.
      if (ln_obs + log(right_upper_bound) < (logp? (-1022.0625 * kLn2) : (-54.0625 * kLn2))) {
        return logp? 0 : 1;
      }
      double lik = 1;
      double right_sum = 0;
      while (1) {
        m11 += 1;
        m22 += 1;
        lik *= m12 * m21 / (m11 * m22);
        m12 -= 1;
        m21 -= 1;
        const double preadd = right_sum;
        right_sum += lik;
        if (right_sum == preadd) {
          break;
        }
      }
      const double q = use_dbl_lnprob? join_log_and_nonlog_dbl(ln_obs, right_sum + 0.5 * midp, 0) : join_log_and_nonlog(ln_obs_ddr, right_sum + 0.5 * midp, 0);
      return logp? log1p(-q) : (1 - q);
    }

    // Scale our starting likelihood so that we overflow to INFINITY when we'd
    // want to early-exit and return log(1) or 1; this saves us a comparison in
    // the loop.
    const double start_lik = (DBL_MAX * (logp? DBL_MIN : k2m54)) / right_upper_bound;
    double lik = start_lik;
    double left_sum = start_lik;
    while (1) {
      m12 += 1;
      m21 += 1;
      lik *= m11 * m22 / (m12 * m21);
      m11 -= 1;
      m22 -= 1;
      const double preadd = left_sum;
      left_sum += lik;
      if (!(left_sum > preadd)) {
        break;
      }
    }
    if (!(left_sum < INFINITY_D)) {
      return logp? 0 : 1;
    }

    // Now compute the right-sum to the precision limit.
    double right_sum = first_right_mult * start_lik;
    m11 = obs_m11 + 1.0;
    m12 = obs_m12 - 1;
    m21 = obs_m21 - 1;
    m22 = obs_m22 + 1;
    lik = right_sum;
    while (1) {
      m11 += 1;
      m22 += 1;
      lik *= m12 * m21 / (m11 * m22);
      m12 -= 1;
      m21 -= 1;
      const double preadd = right_sum;
      right_sum += lik;
      if (right_sum == preadd) {
        break;
      }
    }
    // For one-sided test, slightly more convenient to exclude midp term from
    // left_sum and right_sum since it just cancels out in denom
    const double midp_numer = -0.5 * midp * start_lik;
    const double denom = right_sum + left_sum;
    if (!logp) {
      return (left_sum + midp_numer) / denom;
    }
    return log1p((midp_numer - right_sum) / denom);
  }
  // We're to the left of the mode, and are responsible for tiny p-values.
  // If we're close enough to the mode that a simple left_sum / (left_sum +
  // right_sum) calculation doesn't risk overflow with the initial
  // relative-likelihood set to 1, just do that.
  // Otherwise, we evaluate the starting log-likelihood with dd_reals to work
  // around catastrophic cancellation, and then iterate leftward to the
  // precision limit.

  // bugfix (23 Aug 2026): previous 168-steps-from-mode check doesn't prevent
  // overflow for obs_m12 huge, obs_m21 <= 168
  const double first_inward_mult = m12 * m21 / ((m11 + 1) * (m22 + 1));
  const double m1x = obs_m11 + obs_m12;
  const double m2x = obs_m21 + obs_m22;
  const double mx2 = obs_m12 + obs_m22;
  const double mxx = m1x + m2x;
  const double modal_m22 = m2x * mx2 / mxx;
  if ((first_inward_mult <= 1) || ((modal_m22 - m22) * log(first_inward_mult) < 656)) {
    double lik = 1;
    double right_sum = 0;
    while (1) {
      m11 += 1;
      m22 += 1;
      lik *= m12 * m21 / (m11 * m22);
      m12 -= 1;
      m21 -= 1;
      const double preadd = right_sum;
      right_sum += lik;
      if (right_sum == preadd) {
        break;
      }
    }
    m11 = obs_m11;
    m12 = obs_m12;
    m21 = obs_m21;
    m22 = obs_m22;
    lik = 1;
    double left_sum = 1;
    while (1) {
      m12 += 1;
      m21 += 1;
      lik *= m11 * m22 / (m12 * m21);
      m11 -= 1;
      m22 -= 1;
      const double preadd = left_sum;
      left_sum += lik;
      if (left_sum == preadd) {
        break;
      }
    }
    const double pval = (left_sum - 0.5 * midp) / (left_sum + right_sum);
    return logp? log(pval) : pval;
  }
  // hypergeom_ln_prob_dbl()'s ~2^{-53} * z^2 absolute error is fine when
  // we're returning a log-p-value, but not otherwise.
  const dd_real starting_lnprob_ddr = logp? ddr_maked(hypergeom_ln_prob_dbl(m11, m12, m21, m22)) : hypergeom_ln_prob_d(m11, m12, m21, m22);
  const double starting_lnprob = starting_lnprob_ddr.x[0];
  // left_sum is the sum of < 2^52 terms, each of which is <= 1, so if
  // starting_lnprob < DBL_MIN / 2^52, final return value should always be 0
  // when logp=false and we're flushing denormals to zero.  DBL_MIN is
  // 2^{-1022}.
  //
  // 2^{-1074} is the smallest positive denormal, and (1 + epsilon) * 2^{-1075}
  // is the smallest number that should be rounded up to it, so -1074 can be
  // replaced with -1127 if we want this function to return denormals.
  //
  // (Yes, a tighter bound could be established for left_sum if it matters.)
  if ((!logp) && (starting_lnprob < -1074 * kLn2)) {
    return 0;
  }
  double lik = 1;
  double left_sum = 1 - 0.5 * midp;
  while (1) {
    m12 += 1;
    m21 += 1;
    lik *= m11 * m22 / (m12 * m21);
    m11 -= 1;
    m22 -= 1;
    const double preadd = left_sum;
    left_sum += lik;
    if (left_sum == preadd) {
      break;
    }
  }
  return logp? (starting_lnprob + log(left_sum)) : join_log_and_nonlog(starting_lnprob_ddr, left_sum, 0);
}

// When the observed table is at or to the right of the mode, and the
// distribution's variance is at least this large, Phyper() sums only the right
// tail (after an lfact-based starting log-likelihood evaluation), instead of
// also summing the entire left side for normalization.  The left-side sum's
// length scales with the standard deviation, while the lfact-based evaluation
// has a fixed cost of a few microseconds; empirically, the crossover is around
// variance ~2^8 (z-score in [0.5, 10], Apple M-series).
#ifndef PHYPER_RTAIL_ONLY_MIN_VARIANCE
#  define PHYPER_RTAIL_ONLY_MIN_VARIANCE 384.0
#endif
static const double kPhyperRtailOnlyMinVariance = PHYPER_RTAIL_ONLY_MIN_VARIANCE;

// Phyper() uses the uniform asymptotic expansion (hypergeom_uniform.h) instead
// of summation when the expansion is accurate and predicted to be faster.
// Costs are in units of Phyper() dd_real summation steps (~16.5 ns each on
// Apple M-series, plus ~1.5 us of fixed overhead): J = 2 takes ~2.6 us,
// J = 3 ~4.0 us, J = 4 ~6.2 us, and the J = 2 and J = 3 centre schemes
// (|w| < w_crit) ~12.5 and ~20.5 us.
#ifndef PHYPER_UNIFORM_J2_COST
#  define PHYPER_UNIFORM_J2_COST 100.0
#endif
#ifndef PHYPER_UNIFORM_J3_COST
#  define PHYPER_UNIFORM_J3_COST 175.0
#endif
#ifndef PHYPER_UNIFORM_J4_COST
// (Measured end-to-end crossover; summation in the J = 4 band is cheaper per
// step than the average.)
#  define PHYPER_UNIFORM_J4_COST 500.0
#endif
#ifndef PHYPER_UNIFORM_J2_CENTER_COST
#  define PHYPER_UNIFORM_J2_CENTER_COST 700.0
#endif
#ifndef PHYPER_UNIFORM_J3_CENTER_COST
#  define PHYPER_UNIFORM_J3_CENTER_COST 1200.0
#endif
static const double kPhyperUniformCost[5] = {0, 0, PHYPER_UNIFORM_J2_COST, PHYPER_UNIFORM_J3_COST, PHYPER_UNIFORM_J4_COST};
static const double kPhyperUniformCenterCost[4] = {0, 0, PHYPER_UNIFORM_J2_CENTER_COST, PHYPER_UNIFORM_J3_CENTER_COST};

// Returns the expansion order to use for P(X <= m11), or 0 if summation
// should be used instead.  both_sides indicates whether the summation
// alternative sums both sides of the distribution (left_sum / (left_sum +
// right_sum)), or just the tail.  Assumes m12, m21 >= 1.
static uint32_t PhyperUniformOrder(double m11, double m12, double m21, double m22, uint32_t both_sides) {
  double tail_terms;
  double abs_t;
  double vv;
  uint32_t near_center;
  const uint32_t order = HypergeomUniformOrder(m11, m12, m21, m22, &tail_terms, &abs_t, &vv, &near_center);
  if (!order) {
    return 0;
  }
  double sum_cost = tail_terms;
  if (both_sides) {
    // Also sums from the observed table across the mode, and then the other
    // tail.
    const double mxx = m11 + m12 + m21 + m22;
    const double dev = m11 * m22 - m12 * m21 + 0.5 * mxx;
    sum_cost += fabs(dev) / mxx + sqrt(97.0 * vv);
  }
  const double uniform_cost = near_center? kPhyperUniformCenterCost[order] : kPhyperUniformCost[order];
  return (sum_cost > uniform_cost)? order : 0;
}

static double PhyperUniform(double m11, double m12, double m21, double m22, uint32_t order, uint32_t logp) {
  uint32_t is_upper;
  const dd_real ln_tail_ddr = HypergeomUniformLnTail(m11, m12, m21, m22, order, &is_upper, nullptr);
  if (!is_upper) {
    if (logp) {
      return ln_tail_ddr.x[0];
    }
    // Scaled to round correctly when the result is subnormal.
    return ddr_to_double_unscale128(ddr_exp(ddr_add(ln_tail_ddr, _ddr_128log2)));
  }
  // The upper tail is at most ~1/2.
  if (!logp) {
    return -ddr_subd(ddr_exp(ln_tail_ddr), 1.0).x[0];
  }
  return ddr_log1p_negexp(ln_tail_ddr);
}

// Assumes parameters are nonnegative, and add up to less than 2^52.  Aims for
// <1 ULP relative error.
double Phyper(int64_t obs_m11, int64_t obs_m12, int64_t obs_m21, int64_t obs_m22, uint32_t logp) {
  // Normalize.
  if (obs_m11 < obs_m22) {
    swap_i64(&obs_m11, &obs_m22);
  }
  if (obs_m12 < obs_m21) {
    swap_i64(&obs_m12, &obs_m21);
  }
  double m11 = obs_m11;
  double m12 = obs_m12;
  double m21 = obs_m21;
  double m22 = obs_m22;
  if (m11 * m22 >= m12 * m21) {
    // We're at or to the right of the mode.  Don't have to worry about cmf
    // values < DBL_MIN, so even for e.g. sum > 2^51 our relative error is not
    // inflated by a need to work in log-space.  (todo: we should still replace
    // calculation of left_sum with a log-factorial-based likelihood evaluation
    // when that would be faster and not blow our error budget.  But let's get
    // a minimal implementation working first.)
    const dd_real first_right_mult_ddr = ddr_accurate_div(ddr_mul2d(m12, m21), ddr_mul2d(m11 + 1, m22 + 1));
    if (ddr_is_zero(first_right_mult_ddr)) {
      return logp? 0.0 : 1.0;
    }
    const double one_minus_first_right_mult = ddr_negate(ddr_subd(first_right_mult_ddr, 1.0)).x[0];
    if (hypergeom_variance_approx(m11, m12, m21, m22) >= kPhyperRtailOnlyMinVariance) {
      // Evaluate the right-tail mass R directly, starting from an
      // lfact-based log-likelihood for the first right-tail table, and
      // return 1 - R.  This avoids summing over the entire left side (~(z+c)
      // standard deviations of terms) just to normalize; we only sum the
      // right tail, whose length is ~sigma^2/distance-from-mode.
      // Since we're at or to the right of the mode, R can't be much larger
      // than 1/2, so 1 - R doesn't suffer from much cancellation, and dd_real
      // R precision is plenty.
      m11 += 1;
      m12 -= 1;
      m21 -= 1;
      m22 += 1;
      const dd_real ln_first_ddr = hypergeom_ln_prob_d(m11, m12, m21, m22);
      // Adjacent-term ratios decrease as we move rightward, so
      //   R <= pmf(first) / (1 - first_right_mult).
      const double ln_r_upper_bound = ln_first_ddr.x[0] - log(one_minus_first_right_mult);
      // Add a bit of slack to the thresholds, to account for ln_first_ddr
      // error.
      if (ln_r_upper_bound < (logp? (-1022.0625 * kLn2) : (-54.0625 * kLn2))) {
        return logp? 0.0 : 1.0;
      }
      {
        // (Pass the observed table; m11..m22 now hold the first right-tail
        // table.)
        const uint32_t uniform_order = PhyperUniformOrder(obs_m11, obs_m12, obs_m21, obs_m22, 0);
        if (uniform_order) {
          return PhyperUniform(obs_m11, obs_m12, obs_m21, obs_m22, uniform_order, logp);
        }
      }
      dd_real lik_ddr = ddr_maked(1.0);
      dd_real right_sum_ddr = lik_ddr;
      if (m21 > 0) {
        const double min_incr_right = (1.0 / (1 << 15)) / (m21 * m21);
        do {
          m11 += 1;
          m22 += 1;
          lik_ddr = ddr_mul(lik_ddr, ddr_accurate_div(ddr_mul2d(m12, m21), ddr_mul2d(m11, m22)));
          m12 -= 1;
          m21 -= 1;
          right_sum_ddr = ddr_add(right_sum_ddr, lik_ddr);
        } while (lik_ddr.x[0] > right_sum_ddr.x[0] * min_incr_right);
        if (m21 > 0) {
          double lik = lik_ddr.x[0];
          double right_tail_sum = 0.0;
          while (1) {
            m11 += 1;
            m22 += 1;
            lik *= m12 * m21 / (m11 * m22);
            m12 -= 1;
            m21 -= 1;
            const double preadd = right_tail_sum;
            right_tail_sum += lik;
            if (right_tail_sum == preadd) {
              break;
            }
          }
          right_sum_ddr = ddr_addd(right_sum_ddr, right_tail_sum);
        }
      }
      const dd_real ln_r_ddr = ddr_add(ln_first_ddr, ddr_log(right_sum_ddr));
      if (!logp) {
        return -ddr_subd(ddr_exp(ln_r_ddr), 1.0).x[0];
      }
      return ddr_log1p_negexp(ln_r_ddr);
    }
    const double right_upper_bound = first_right_mult_ddr.x[0] / one_minus_first_right_mult;

    const double start_lik = (DBL_MAX * (logp? DBL_MIN : k2m54)) / right_upper_bound;
    // We want to compute left_sum_ddr to at most 2^{-67} relative error.  See
    // related discussion in Pbinom() implementation.
    const double min_incr_left = (1.0 / (1 << 15)) / (m22 * m22);
    dd_real lik_ddr = ddr_maked(start_lik);
    dd_real left_sum_ddr = lik_ddr;
    do {
      m12 += 1;
      m21 += 1;
      lik_ddr = ddr_mul(lik_ddr, ddr_accurate_div(ddr_mul2d(m11, m22), ddr_mul2d(m12, m21)));
      m11 -= 1;
      m22 -= 1;
      left_sum_ddr = ddr_add(left_sum_ddr, lik_ddr);
    } while (lik_ddr.x[0] > left_sum_ddr.x[0] * min_incr_left);
    if (!(left_sum_ddr.x[0] < INFINITY_D)) {
      return logp? 0.0 : 1.0;
    }
    if (m22 > 0) {
      // Continue the calculation with ordinary precision.
      double lik = lik_ddr.x[0];
      double left_tail_sum = 0.0;
      while (1) {
        m12 += 1;
        m21 += 1;
        lik *= m11 * m22 / (m12 * m21);
        m11 -= 1;
        m22 -= 1;
        const double preadd = left_tail_sum;
        left_tail_sum += lik;
        if (!(left_tail_sum > preadd)) {
          break;
        }
      }
      left_sum_ddr = ddr_addd(left_sum_ddr, left_tail_sum);
      if (!(left_sum_ddr.x[0] < INFINITY_D)) {
        return logp? 0.0 : 1.0;
      }
    }

    // Now compute the right-sum to at most 2^{-67} relative error.
    dd_real right_sum_ddr = ddr_muld(first_right_mult_ddr, start_lik);
    m11 = obs_m11 + 1;
    m12 = obs_m12 - 1;
    m21 = obs_m21 - 1;
    m22 = obs_m22 + 1;
    lik_ddr = right_sum_ddr;
    if (m21 > 0) {
      const double min_incr_right = (1.0 / (1 << 15)) / (m21 * m21);
      do {
        m11 += 1;
        m22 += 1;
        lik_ddr = ddr_mul(lik_ddr, ddr_accurate_div(ddr_mul2d(m12, m21), ddr_mul2d(m11, m22)));
        m12 -= 1;
        m21 -= 1;
        right_sum_ddr = ddr_add(right_sum_ddr, lik_ddr);
      } while (lik_ddr.x[0] > right_sum_ddr.x[0] * min_incr_right);
      if (m21 > 0) {
        // Continue the calculation with ordinary precision.
        double lik = lik_ddr.x[0];
        double right_tail_sum = 0.0;
        while (1) {
          m11 += 1;
          m22 += 1;
          lik *= m12 * m21 / (m11 * m22);
          m12 -= 1;
          m21 -= 1;
          const double preadd = right_tail_sum;
          right_tail_sum += lik;
          if (right_tail_sum == preadd) {
            break;
          }
        }
        right_sum_ddr = ddr_addd(right_sum_ddr, right_tail_sum);
      }
    }
    const dd_real denom_ddr = ddr_add(left_sum_ddr, right_sum_ddr);
    if (!(denom_ddr.x[0] < INFINITY_D)) {
      return logp? 0.0 : 1.0;
    }
    const dd_real one_minus_prob_ddr = ddr_accurate_div(right_sum_ddr, denom_ddr);
    if (!logp) {
      return -ddr_subd(one_minus_prob_ddr, 1.0).x[0];
    }
    return ddr_log1p_neg_quotient(one_minus_prob_ddr, right_sum_ddr, denom_ddr);
  }
  // We're at or to the left of the mode, and are responsible for tiny cmf
  // values.
  // If we're close enough to the mode that a simple left_sum / (left_sum +
  // right_sum) calculation doesn't risk overflow with the initial
  // relative-likelihood set to 1, just do that.
  // Otherwise, we use ddr_lfact() and friends to compute the starting
  // log-likelihood, and accumulate the tail-sum from there.
  // (todo: opportunistically use the _lfact() path when that's within the
  // error budget and rates to be faster than the left_sum / (left_sum +
  // right_sum) approach.)
  const double first_inward_mult = m12 * m21 / ((m11 + 1) * (m22 + 1));
  const double m1x = obs_m11 + obs_m12;
  const double m2x = obs_m21 + obs_m22;
  const double mx2 = obs_m12 + obs_m22;
  const double mxx = m1x + m2x;
  const double modal_m22 = m2x * mx2 / mxx;
  const uint32_t sum_both_sides = (first_inward_mult <= 1) || ((modal_m22 - m22) * log(first_inward_mult) < 656);
  {
    const uint32_t uniform_order = PhyperUniformOrder(m11, m12, m21, m22, sum_both_sides);
    if (uniform_order) {
      return PhyperUniform(m11, m12, m21, m22, uniform_order, logp);
    }
  }
  if (sum_both_sides) {
    dd_real lik_ddr = ddr_maked(1.0);
    dd_real right_sum_ddr = ddr_maked(0.0);
    if (m21 > 0) {
      const double min_incr_right = (1.0 / (1 << 15)) / (m21 * m21);
      do {
        m11 += 1;
        m22 += 1;
        lik_ddr = ddr_mul(lik_ddr, ddr_accurate_div(ddr_mul2d(m12, m21), ddr_mul2d(m11, m22)));
        m12 -= 1;
        m21 -= 1;
        right_sum_ddr = ddr_add(right_sum_ddr, lik_ddr);
      } while (lik_ddr.x[0] > right_sum_ddr.x[0] * min_incr_right);
      if (m21 > 0) {
        double lik = lik_ddr.x[0];
        double right_tail_sum = 0.0;
        while (1) {
          m11 += 1;
          m22 += 1;
          lik *= m12 * m21 / (m11 * m22);
          m12 -= 1;
          m21 -= 1;
          const double preadd = right_tail_sum;
          right_tail_sum += lik;
          if (right_tail_sum == preadd) {
            break;
          }
        }
        right_sum_ddr = ddr_addd(right_sum_ddr, right_tail_sum);
      }
    }
    m11 = obs_m11;
    m12 = obs_m12;
    m21 = obs_m21;
    m22 = obs_m22;
    lik_ddr = ddr_maked(1.0);
    dd_real left_sum_ddr = lik_ddr;
    if (m22 > 0) {
      const double min_incr_left = (1.0 / (1 << 15)) / (m22 * m22);
      do {
        m12 += 1;
        m21 += 1;
        lik_ddr = ddr_mul(lik_ddr, ddr_accurate_div(ddr_mul2d(m11, m22), ddr_mul2d(m12, m21)));
        m11 -= 1;
        m22 -= 1;
        left_sum_ddr = ddr_add(left_sum_ddr, lik_ddr);
      } while (lik_ddr.x[0] > left_sum_ddr.x[0] * min_incr_left);
      if (m22 > 0) {
        double lik = lik_ddr.x[0];
        double left_tail_sum = 0.0;
        while (1) {
          m12 += 1;
          m21 += 1;
          lik *= m11 * m22 / (m12 * m21);
          m11 -= 1;
          m22 -= 1;
          const double preadd = left_tail_sum;
          left_tail_sum += lik;
          if (left_tail_sum == preadd) {
            break;
          }
        }
        left_sum_ddr = ddr_addd(left_sum_ddr, left_tail_sum);
      }
    }
    const dd_real prob_ddr = ddr_accurate_div(left_sum_ddr, ddr_add(left_sum_ddr, right_sum_ddr));
    if (!logp) {
      return prob_ddr.x[0];
    }
    return ddr_log(prob_ddr).x[0];
  }
  dd_real ln_prob_ddr = hypergeom_ln_prob_d(m11, m12, m21, m22);
  dd_real lik_ddr = ddr_maked(1.0);
  dd_real left_sum_ddr = lik_ddr;
  if (m22 > 0) {
    const double min_incr_left = (1.0 / (1 << 15)) / (m22 * m22);
    do {
      m12 += 1;
      m21 += 1;
      lik_ddr = ddr_mul(lik_ddr, ddr_accurate_div(ddr_mul2d(m11, m22), ddr_mul2d(m12, m21)));
      m11 -= 1;
      m22 -= 1;
      left_sum_ddr = ddr_add(left_sum_ddr, lik_ddr);
    } while (lik_ddr.x[0] > left_sum_ddr.x[0] * min_incr_left);
    if (m22 > 0) {
      double lik = lik_ddr.x[0];
      double left_tail_sum = 0.0;
      while (1) {
        m12 += 1;
        m21 += 1;
        lik *= m11 * m22 / (m12 * m21);
        m11 -= 1;
        m22 -= 1;
        const double preadd = left_tail_sum;
        left_tail_sum += lik;
        if (left_tail_sum == preadd) {
          break;
        }
      }
      left_sum_ddr = ddr_addd(left_sum_ddr, left_tail_sum);
    }
  }
  ln_prob_ddr = ddr_add(ln_prob_ddr, ddr_log(left_sum_ddr));
  if (logp) {
    return ln_prob_ddr.x[0];
  }
  return ddr_exp(ln_prob_ddr).x[0];
}

// ---- Qhyper fast path (uniform expansion) ----
//
// Derived and validated by a collaborator; see
// hypergeom_paper/dev/notes/qhyper.md.
//
// 1. Guess, in double precision.  Invert the J = 0 term of the uniform
//    expansion (Skovgaard's double-saddlepoint formula) in Barndorff-Nielsen
//    form:
//      r*(x) := w(x) + log(u(x)/w(x))/w(x) = eta,  eta = Phi^{-1}(p),
//    for the continuous x = k + 1/2, where w = sign(delta) sqrt(2h), h is the
//    bd0 sum of the shifted cells, delta = x - Kn/N, and u = delta/sigma (exactly
//    linear in x).  dw/dx = t/w, where t is the shifted table's log odds
//    ratio, gives a safeguarded Newton iteration; the guess is ceil(x* - 1/2).
//    In the expansion regime, the guess was never off by more than 1 in the
//    collaborator's tests, and was exact everywhere except at targets within
//    the J = 0 error of a CDF value.
// 2. Verification with one expansion evaluation plus one pmf.  All values are
//    kept as dd ratios to the target, so log p far below the double range
//    works.  A wrong guess is corrected by +-1 steps using exact pmf ratios.
//
// The fast path declines (returns -1) whenever the expansion would not be
// used for the tail at the guess, or anything unusual happens; Qhyper()'s
// search then runs as before.

static double QhyperPhi1(double v) {
  // (1+v) log1p(v) - v.
  if (v == 0.0) {
    return 0.0;
  }
  if (v <= -1.0) {
    return 1.0;
  }
  if ((v > -0.5) && (v <= 1.0)) {
    // |u| <= 1/3.
    const double u = v / (2.0 + v);
    double sum = 0.0;
    double term = 1.0;
    for (uint32_t j = 0; j != 200; ++j) {
      sum += term / S_CAST(double, 2 * ((j + 1) / 2) + 1);
      if (fabs(term) < 1e-18) {
        break;
      }
      term *= u;
    }
    return (2.0 + v) * u * u * sum;
  }
  return (1.0 + v) * log1p(v) - v;
}

// 2(phi1(v) - v^2/2)/v^3 = sum_{j>=3} 2(-1)^j v^{j-3} / (j(j-1)), |v| < 1/4.
static double QhyperPsi3(double v) {
  double sum = 0.0;
  double pw = 1.0;
  for (uint32_t j = 3; j != 200; ++j) {
    const double term = ((j & 1)? -2.0 : 2.0) * pw / S_CAST(double, j * (j - 1));
    sum += term;
    if (fabs(term) <= 1e-18) {
      break;
    }
    pw *= v;
  }
  return sum;
}

typedef struct QhyperShapeStruct {
  double m[4];  // cell means
  double cw[4];  // s_i sigma^2 / m_i^2
  double mu;
  double sigma;
  double min_m;
  double mxx;
  double delta_lo;
  double delta_hi;
} QhyperShape;

static const double kQhyperSigns[4] = {1.0, -1.0, -1.0, 1.0};

// r*(mu + delta), and dw/dx.
static void QhyperRstar(const QhyperShape* sp, double delta, double* r_ptr, double* dw_ptr) {
  double ww;
  double cc;
  if ((fabs(delta) < 0.25 * sp->min_m) && (fabs(delta) < sp->sigma)) {
    // Cancellation-free form near the mean: 2h sigma^2/delta^2 = 1 + g.
    double gg_coef = 0.0;
    for (uint32_t i = 0; i != 4; ++i) {
      gg_coef += sp->cw[i] * QhyperPsi3(kQhyperSigns[i] * delta / sp->m[i]);
    }
    const double gg = delta * gg_coef;
    const double sq = sqrt(1.0 + gg);
    ww = (delta / sp->sigma) * sq;
    const double log_ratio = (gg != 0.0)? (log1p(gg) / gg) : 1.0;
    cc = -(sp->sigma * 0.5) * gg_coef * log_ratio / sq;
  } else {
    double hh = 0.0;
    for (uint32_t i = 0; i != 4; ++i) {
      hh += sp->m[i] * QhyperPhi1(kQhyperSigns[i] * delta / sp->m[i]);
    }
    ww = sqrt(2.0 * hh);
    if (delta < 0) {
      ww = -ww;
    }
    cc = log((delta / sp->sigma) / ww) / ww;
  }
  // Clamp: with sigma << 1 and the support on one side of the mean, c grows
  // without bound near the edge, and r* stops being monotone.
  if (cc > 1.0) {
    cc = 1.0;
  } else if (cc < -1.0) {
    cc = -1.0;
  }
  *r_ptr = ww + cc;
  const double aa = sp->m[0] + delta;
  const double bb = sp->m[1] - delta;
  const double c2 = sp->m[2] - delta;
  const double dd = sp->m[3] + delta;
  double tt;
  if ((aa <= 0) || (dd <= 0)) {
    tt = -INFINITY_D;
  } else if ((bb <= 0) || (c2 <= 0)) {
    tt = INFINITY_D;
  } else {
    tt = 2.0 * asinh(delta * sp->mxx / (2.0 * sqrt(aa * dd) * sqrt(bb * c2)));
  }
  *dw_ptr = (ww != 0.0)? (tt / ww) : (1.0 / sp->sigma);
}

// Returns the smallest-k guess for lower-tail z-score eta.
static int64_t QhyperGuess(int64_t kk, int64_t nn, int64_t mxx_i, int64_t lo, int64_t hi, double eta) {
  const int64_t mm = mxx_i - kk;
  QhyperShape shape;
  const double mxx = mxx_i;
  shape.mxx = mxx;
  shape.m[0] = (S_CAST(double, kk) * S_CAST(double, nn)) / mxx;
  shape.m[1] = (S_CAST(double, kk) * S_CAST(double, mxx_i - nn)) / mxx;
  shape.m[2] = (S_CAST(double, mm) * S_CAST(double, nn)) / mxx;
  shape.m[3] = (S_CAST(double, mm) * S_CAST(double, mxx_i - nn)) / mxx;
  shape.mu = shape.m[0];
  const double sigma2 = (S_CAST(double, kk) / mxx) * (S_CAST(double, mm) / mxx) * (S_CAST(double, nn) / mxx) * S_CAST(double, mxx_i - nn);
  shape.sigma = sqrt(sigma2);
  shape.min_m = MINV(MINV(shape.m[0], shape.m[1]), MINV(shape.m[2], shape.m[3]));
  for (uint32_t i = 0; i != 4; ++i) {
    shape.cw[i] = kQhyperSigns[i] * sigma2 / (shape.m[i] * shape.m[i]);
  }
  shape.delta_lo = S_CAST(double, lo) - shape.mu;
  shape.delta_hi = S_CAST(double, hi) - shape.mu;

  // Safeguarded Newton on r*(mu + delta) - eta, keeping a bracket.
  const double tol = 1e-9;
  double bracket_lo = shape.delta_lo;
  double bracket_hi = shape.delta_hi;
  uint32_t lo_tested = 0;
  uint32_t hi_tested = 0;
  double delta = eta * shape.sigma;
  if (delta <= shape.delta_lo) {
    delta = 0.5 * shape.delta_lo;
  } else if (delta >= shape.delta_hi) {
    delta = 0.5 * shape.delta_hi;
  }
  for (uint32_t iter = 0; iter != 60; ++iter) {
    double rr;
    double dw;
    QhyperRstar(&shape, delta, &rr, &dw);
    const double ff = rr - eta;
    if (ff > 0) {
      bracket_hi = delta;
    } else {
      bracket_lo = delta;
    }
    if (ff == 0) {
      break;
    }
    const double step = ((dw > 0) && (dw < INFINITY_D))? (ff / dw) : INFINITY_D;
    double new_delta = delta - step;
    if ((!((bracket_lo < new_delta) && (new_delta < bracket_hi))) || (!(fabs(new_delta) < INFINITY_D))) {
      // The step left the bracket.  The first time it leaves the support,
      // test the edge: the root may lie beyond it.
      if ((new_delta <= bracket_lo) && (bracket_lo == shape.delta_lo) && (!lo_tested)) {
        lo_tested = 1;
        double r_edge;
        double dw_edge;
        QhyperRstar(&shape, shape.delta_lo, &r_edge, &dw_edge);
        if (r_edge >= eta) {
          return lo;
        }
        new_delta = 0.5 * (bracket_lo + delta);
      } else if ((new_delta >= bracket_hi) && (bracket_hi == shape.delta_hi) && (!hi_tested)) {
        hi_tested = 1;
        double r_edge;
        double dw_edge;
        QhyperRstar(&shape, shape.delta_hi, &r_edge, &dw_edge);
        if (r_edge <= eta) {
          return hi;
        }
        new_delta = 0.5 * (bracket_hi + delta);
      } else {
        new_delta = 0.5 * (bracket_lo + bracket_hi);
      }
    }
    const double scale = MAXV(1.0, fabs(delta));
    if ((fabs(new_delta - delta) <= tol * scale) || (bracket_hi - bracket_lo <= tol * scale)) {
      delta = new_delta;
      break;
    }
    delta = new_delta;
  }
  const double kguess = ceil(shape.mu + delta - 0.5);
  if (!(kguess >= S_CAST(double, lo))) {
    return lo;
  }
  if (kguess >= S_CAST(double, hi)) {
    return hi;
  }
  return S_CAST(int64_t, kguess);
}

// pmf(j+1)/pmf(j), from exact two_prod numerator and denominator.
static inline dd_real QhyperRatioUp(int64_t kk, int64_t mm, int64_t nn, int64_t jj) {
  return ddr_accurate_div(ddr_mul2d(S_CAST(double, kk - jj), S_CAST(double, nn - jj)), ddr_mul2d(S_CAST(double, jj + 1), S_CAST(double, mm - nn + jj + 1)));
}

static inline uint32_t QhyperLt1(dd_real r_ddr) {
  return (ddr_subd(r_ddr, 1.0).x[0] < 0);
}

// Returns -1 to decline.  Same parameters and semantics as Qhyper().
static int64_t QhyperUniform(dd_real p_or_lnp_ddr, int64_t kk, int64_t mm, int64_t nn, uint32_t logp) {
  const int64_t mxx_i = kk + mm;
  const int64_t lo = MAXV(0, nn - mm);
  const int64_t hi = MINV(nn, kk);
  if ((hi == lo) || ddr_is_zero(p_or_lnp_ddr) || ((!logp) && ddr_is(p_or_lnp_ddr, 1)) || (logp && (p_or_lnp_ddr.x[0] == -INFINITY_D))) {
    return -1;
  }
  // Cheap rejection: the expansion needs V >= HYPERGEOM_UNIFORM_J4_MIN_V,
  // and V <= sigma^2.
  if ((S_CAST(double, kk) / S_CAST(double, mxx_i)) * S_CAST(double, mm) * (S_CAST(double, nn) / S_CAST(double, mxx_i)) * (S_CAST(double, mxx_i - nn) / S_CAST(double, mxx_i)) < HYPERGEOM_UNIFORM_J4_MIN_V) {
    return -1;
  }
  const uint32_t inv = ((!logp) && (p_or_lnp_ddr.x[0] > 0.5)) || (logp && (p_or_lnp_ddr.x[0] > _ddr_log05.x[0]));
  // Lower semantics (!inv): smallest k with P(X <= k) >= p.
  // Upper semantics (inv): smallest k with P(X > k) < q, as in Qhyper().
  // The guess only needs a double-precision log target; the dd one is
  // computed once we know the expansion will be used.
  const double phi = p_or_lnp_ddr.x[0];
  double ln_target_approx;
  if (!inv) {
    ln_target_approx = logp? phi : log(phi);
  } else {
    ln_target_approx = logp? log(-expm1(phi)) : log1p(-phi);
  }
  const double zscore = QuantileToZscoreD(ln_target_approx, 1);
  {
    // Cheap rejection of deep tails, before the Newton iteration.  Since t
    // increases with x, t = 0 at the mean, and dt/dx = 1/V,
    //   h(delta) <= delta * t(delta)  and  t(delta) >= delta / V_max,
    // so |t| >= |w| / sqrt(2 V_max).  |w| >= |eta| - 1 (|c| <= 1), and
    // 1/V >= 4/K + 4/(N-K), 4/n + 4/(N-n) (sum each complementary pair of
    // cells).  PhyperUniformOrder() requires |t| < 97/(2 * 250) = 0.194; the
    // 1.25 factor covers the evaluation point's offset from x*.
    const double mxx = mxx_i;
    const double v_max = 0.25 * MINV(S_CAST(double, kk) * (S_CAST(double, mm) / mxx), S_CAST(double, nn) * (S_CAST(double, mxx_i - nn) / mxx));
    if (fabs(zscore) - 1.0 > 1.25 * (97.0 / (2 * HYPERGEOM_UNIFORM_MIN_TAIL_TERMS)) * sqrt(2.0 * v_max)) {
      return -1;
    }
  }
  int64_t gg = QhyperGuess(kk, nn, mxx_i, lo, hi, inv? -zscore : zscore);
  // Evaluate P(X <= gg-1) (lower) or P(X > gg) (upper).
  const int64_t k_eval = inv? gg : (gg - 1);
  if ((k_eval < lo) || (k_eval >= hi)) {
    return -1;
  }
  const double m11 = k_eval;
  const double m12 = kk - k_eval;
  const double m21 = nn - k_eval;
  const double m22 = mm - nn + k_eval;
  const uint32_t order = PhyperUniformOrder(m11, m12, m21, m22, 0);
  if (!order) {
    return -1;
  }
  dd_real ln_target_ddr;
  if (!inv) {
    ln_target_ddr = logp? p_or_lnp_ddr : ddr_log(p_or_lnp_ddr);
  } else {
    const dd_real q_ddr = logp? ddr_negate(ddr_expm1(p_or_lnp_ddr)) : ddr_negate(ddr_subd(p_or_lnp_ddr, 1.0));
    ln_target_ddr = ddr_log(q_ddr);
  }
  uint32_t is_upper;
  dd_real ln_tail_ddr = HypergeomUniformLnTail(m11, m12, m21, m22, order, &is_upper, nullptr);
  if (is_upper != inv) {
    // The represented tail is at most ~1/2, so its complement is accurate.
    ln_tail_ddr = ddr_log1p(ddr_negate(ddr_exp(ln_tail_ddr)));
  }
  const double gd = gg;
  const dd_real ln_pmf_ddr = hypergeom_ln_prob_d(gd, kk - gd, nn - gd, mm - nn + gd);
  const dd_real tail_diff_ddr = ddr_sub(ln_tail_ddr, ln_target_ddr);
  const dd_real pmf_diff_ddr = ddr_sub(ln_pmf_ddr, ln_target_ddr);
  if ((!(fabs(tail_diff_ddr.x[0]) <= 40.0)) || (!(fabs(pmf_diff_ddr.x[0]) <= 40.0))) {
    // Guess far off.
    return -1;
  }
  dd_real tail_ratio_ddr = ddr_exp(tail_diff_ddr);
  dd_real pmf_ratio_ddr = ddr_exp(pmf_diff_ddr);
  // Bound on +-1 steps before giving up; never approached in testing.
  const uint32_t kMaxSteps = 64;
  if (!inv) {
    // tail_ratio = C(gg-1)/p, pmf_ratio = pmf(gg)/p.
    if (!QhyperLt1(tail_ratio_ddr)) {
      // C(gg-1) >= p: step down with C(gg-2) = C(gg-1) - pmf(gg-1), as long as
      // that loses at most 3 bits.
      for (uint32_t step_idx = 0; step_idx != kMaxSteps; ++step_idx) {
        pmf_ratio_ddr = ddr_accurate_div(pmf_ratio_ddr, QhyperRatioUp(kk, mm, nn, gg - 1));
        --gg;
        // tail_ratio is now C(gg)/p >= 1.
        if (gg == lo) {
          return lo;
        }
        if (pmf_ratio_ddr.x[0] > 0.875 * tail_ratio_ddr.x[0]) {
          return -1;
        }
        tail_ratio_ddr = ddr_sub(tail_ratio_ddr, pmf_ratio_ddr);
        if (QhyperLt1(tail_ratio_ddr)) {
          return gg;
        }
      }
      return -1;
    }
    tail_ratio_ddr = ddr_add(tail_ratio_ddr, pmf_ratio_ddr);
    for (uint32_t step_idx = 0; step_idx != kMaxSteps; ++step_idx) {
      // tail_ratio = C(gg)/p.
      if (!QhyperLt1(tail_ratio_ddr)) {
        return gg;
      }
      if (gg >= hi) {
        return hi;
      }
      pmf_ratio_ddr = ddr_mul(pmf_ratio_ddr, QhyperRatioUp(kk, mm, nn, gg));
      ++gg;
      tail_ratio_ddr = ddr_add(tail_ratio_ddr, pmf_ratio_ddr);
    }
    return -1;
  }
  // tail_ratio = Q(gg)/q, pmf_ratio = pmf(gg)/q.
  if (!QhyperLt1(tail_ratio_ddr)) {
    // Q(gg) >= q: step up with Q(gg+1) = Q(gg) - pmf(gg+1).
    for (uint32_t step_idx = 0; step_idx != kMaxSteps; ++step_idx) {
      pmf_ratio_ddr = ddr_mul(pmf_ratio_ddr, QhyperRatioUp(kk, mm, nn, gg));
      ++gg;
      if (gg >= hi) {
        return hi;
      }
      if (pmf_ratio_ddr.x[0] > 0.875 * tail_ratio_ddr.x[0]) {
        return -1;
      }
      tail_ratio_ddr = ddr_sub(tail_ratio_ddr, pmf_ratio_ddr);
      if (QhyperLt1(tail_ratio_ddr)) {
        return gg;
      }
    }
    return -1;
  }
  // Q(gg) < q: walk down while Q(gg-1) = Q(gg) + pmf(gg) < q.
  for (uint32_t step_idx = 0; step_idx != kMaxSteps; ++step_idx) {
    if (gg == lo) {
      return lo;
    }
    const dd_real prev_ratio_ddr = ddr_add(tail_ratio_ddr, pmf_ratio_ddr);
    if (!QhyperLt1(prev_ratio_ddr)) {
      return gg;
    }
    pmf_ratio_ddr = ddr_accurate_div(pmf_ratio_ddr, QhyperRatioUp(kk, mm, nn, gg - 1));
    --gg;
    tail_ratio_ddr = prev_ratio_ddr;
  }
  return -1;
}

// Returns smallest 'a' in the distribution support for which cdf(a) >= p.
// Assumes 0 <= a+b+c+d < 2^52, and should achieve p relative error < 2^{-54}
// unless a+b+c+d is well over 2^31.  Since fisher22 parameterization doesn't
// work here, we mirror R qhyper()'s parameters.
//
// The QhyperHalfUlp() entry point subtracts the natural epsilon value (0.5
// times the value of the least significant bit in p_ddr.x[0]) off of p_ddr,
// for the goal described above, before calling Qhyper().
//
// When the uniform expansion applies at the answer (large variance, not too
// deep in a tail), QhyperUniform() answers with one expansion evaluation
// (e.g. ~5 us instead of ~1 ms at N = 1e9).  Otherwise the search below runs.
// Exact ties are decided by rounding error, except for the symmetric-median
// case handled below; with QhyperHalfUlp() and a double p, an exact tie
// requires P(X <= k) to be a dyadic rational with a long expansion, which
// is only possible for tiny tables.
static int64_t QhyperLower(dd_real p_or_lnp_ddr, int64_t ac, int64_t bd, int64_t ab, uint32_t logp) {
  if ((!logp) && ddr_is(p_or_lnp_ddr, 0.5)) {
    // Exact tie at the median of a symmetric distribution: if 2ac = ac + bd
    // (X ~ ab - X) or 2ab = ac + bd (X ~ ac - X), with odd reflection
    // constant c, then P(X <= (c-1)/2) = 1/2 exactly, and rounding error
    // must not decide the comparison.
    const int64_t refl = (ac == bd)? ab : ((2 * ab == ac + bd)? ac : -1);
    if ((refl > 0) && (refl & 1)) {
      return (refl - 1) / 2;
    }
  }
  {
    const int64_t fast_result = QhyperUniform(p_or_lnp_ddr, ac, bd, ab, logp);
    if (fast_result >= 0) {
      return fast_result;
    }
  }
  const int64_t abcd = ac + bd;
  // Normalize so that d's support is of the form [0, max_d], to minimize
  // differences from the earlier functions in this file.  We perform most
  // calculations in terms of d, and then add a_minus_d to the return value.
  int64_t a_minus_d = ab - bd;
  int64_t final_return_incr = a_minus_d;
  if (a_minus_d < 0) {
    a_minus_d = -a_minus_d;
    final_return_incr = 0;
    ab = abcd - ab;
    swap_i64(&ac, &bd);
  }
  if (ab < ac) {
    swap_i64(&ab, &ac);
    bd = abcd - ac;
  }
  const int64_t max_d = abcd - ab;
  if ((ddr_is_zero(p_or_lnp_ddr) && (!logp)) || (max_d == 0)) {
    return final_return_incr;
  }
  if ((ddr_is(p_or_lnp_ddr, 1) && (!logp)) || (ddr_is_zero(p_or_lnp_ddr) && logp)) {
    return max_d + final_return_incr;
  }
  // If p > 0.5, work with (1-p) and flipped columns.
  const uint32_t inv = ((!logp) && (p_or_lnp_ddr.x[0] > 0.5)) || (logp && (p_or_lnp_ddr.x[0] > _ddr_log05.x[0]));
  if (inv) {
    swap_i64(&ac, &bd);
    a_minus_d = ab - bd;
    if (!logp) {
      p_or_lnp_ddr = ddr_negate(ddr_subd(p_or_lnp_ddr, 1.0));
    } else {
      p_or_lnp_ddr = ddr_negate(ddr_expm1(p_or_lnp_ddr));
      logp = 0;
    }
  }

  // {a, b, c, d} are int64s, {m11, m12, m21, m22} are float64s.
  const double m1x = ab;
  const double m2x = abcd - ab;  // = max_d
  const double mx1 = ac;
  const double mx2 = bd;
  const double mxx = abcd;
  // ok if this is off by 1, so we don't use dd_reals
  const double modal_dd = ceil((m2x + 1) * (mx2 + 1) / (mxx + 2)) - 1;
  const double m11_minus_m22 = a_minus_d;
  td_real lnprobf_tdr;
  const uint32_t use_tdr = use_tdr_for_hypergeom_lnprob(mxx);
  if (!use_tdr) {
    lnprobf_tdr = tdr_make_dd(ddr_sub(ddr_sort_and_add_4_lfacts(m1x, m2x, mx1, mx2),
                                      ddr_lfact(mxx)));
  } else {
    td_real numer_tdrs[4];
    numer_tdrs[0] = tdr_lfact(m1x);
    numer_tdrs[1] = tdr_lfact(m2x);
    numer_tdrs[2] = tdr_lfact(mx1);
    numer_tdrs[3] = tdr_lfact(mx2);
    lnprobf_tdr = tdr_sub(tdr_sort_and_add(4, numer_tdrs),
                          tdr_lfact(mxx));
  }

  // 1. Identify d<mode such that
  //      pmf(d) * (d+1) < p
  //    If no such d>0 exists, initialize d=0.  Also ok to initialize d=0 if
  //    mode is small.
  // 2. Compute pmf(d) to high accuracy.
  // 3. Sum left-tail (<= d) likelihoods.  (Guaranteed to be < p unless d=0, in
  //    which case we can immediately return 0.)  Use float64 instead of
  //    dd_real precision when we can get away with it.
  // 4. Sum inward until the sum >= p, at which point we return d.
  //    Again, use float64 precision as far as we can.
  const dd_real target_lnprob_ddr = logp? p_or_lnp_ddr : ddr_log(p_or_lnp_ddr);
  // Find the x on the left side where the quadratic crosses
  // y=log(p/mode).  If there's no such point, just start at x=mode-1.
  // (Could recalculate target_lnprob with mode replaced with d when
  // log(pmf(d)) is too high.)
  const double search_lnprob = target_lnprob_ddr.x[0] - log(MAXV(1, modal_dd));
  const double zscore = QuantileToZscoreD(search_lnprob, 1);
  const double variance = (max_d > 1)? ((m1x * m2x * mx1 * mx2) / (mxx * mxx * (mxx - 1))) : 0.0;
  const double stdev = sqrt(variance);
  // We'd much rather undershoot than overshoot, so we throw in an extra
  // -0.25 * (mode)^{1/4}.
  double m22 = zscore * stdev + modal_dd - 0.25 * sqrt(sqrt(modal_dd));
  if (m22 < 0) {
    m22 = 0;
  } else {
    // m22 > max_d should be impossible since zscore should be nonpositive.
    m22 = trunc(m22);
  }
  double m11 = m11_minus_m22 + m22;
  double m12 = mx2 - m22;
  double m21 = m2x - m22;
  // Our relative error budget is usually 2^{-54}.
  // We want to ensure that accumulated error when evaluating the outer part
  // of the tailsum using plain float64 arithmetic < 2^{-55}.  Then the other
  // half of the budget covers dd_real-precision evaluation of log(pmf(d))
  // and the inner part of the tailsum.
  // 2^{-55} corresponds to 0.125 ULPs; Pbinom() comments elaborate on the
  // squared term in the denominator.
  const double tailsum_ddr_end = -log(8 * modal_dd * modal_dd);
  // |log(pmf(0) / pmf(1))| is larger than all the other gaps between
  // adjacent log(pmf()) points to the left of the mode.  So this ensures
  // there's at least one value of d where log(pmf(d)) - target_lnprob is in
  // (lnprob_diff_min, 0], letting us exit the loop; unless log(pmf(0)) >=
  // target_lnprob, in which case we exit the loop at d=0.
  double lnprob_diff_min = log((m11_minus_m22 + 1) / (mx2 * m2x)) * (1 + kSmallEpsilon);
  if (lnprob_diff_min > tailsum_ddr_end) {
    lnprob_diff_min = tailsum_ddr_end;
  }
  dd_real cur_lnprob_ddr;
  while (1) {
    m11 = m11_minus_m22 + m22;
    m12 = mx2 - m22;
    m21 = m2x - m22;
    if (!use_tdr) {
      cur_lnprob_ddr = ddr_sub(ddr_make_td(lnprobf_tdr),
                               ddr_sort_and_add_4_lfacts(m11, m12, m21, m22));
    } else {
      td_real tdrs[4];
      tdrs[0] = tdr_lfact(m11);
      tdrs[1] = tdr_lfact(m12);
      tdrs[2] = tdr_lfact(m21);
      tdrs[3] = tdr_lfact(m22);
      cur_lnprob_ddr = ddr_make_td(tdr_sub(lnprobf_tdr,
                                           tdr_sort_and_add(4, tdrs)));
    }
    const double lnprob_diff = cur_lnprob_ddr.x[0] - search_lnprob;
    if (lnprob_diff > 0) {
      if (m22 == 0) {
        break;
      }
      const double ll_deriv = log((m12 + 1) * (m21 + 1) / (m11 * m22));
      m22 -= ceil(lnprob_diff / ll_deriv);
      if (m22 < 0) {
        m22 = 0;
      }
    } else if (lnprob_diff > lnprob_diff_min) {
      break;
    } else {
      // When the (normalised) mode is 0, pmf is non-increasing on
      // [0, max_d], so m22 == 0 is already the right starting point; the
      // step below would be 0 (infinite loop) or NaN (ll_deriv == 0).
      if (modal_dd == 0) {
        break;
      }
      const double ll_deriv = log(m12 * m21 / ((m11 + 1) * (m22 + 1)));
      m22 += S_CAST(int64_t, -lnprob_diff / ll_deriv);
    }
  }
  // Express current likelihood as a fraction of p.
  const double tailenter_m22 = m22;
  const dd_real tailenter_lik_ddr = ddr_exp(ddr_sub(cur_lnprob_ddr, target_lnprob_ddr));
  dd_real lik_ddr = tailenter_lik_ddr;
  dd_real tailsum_ddr = tailenter_lik_ddr;
  if (m22 > 0) {
    // Could use geometric-series upper bound on tailsum to raise this
    // threshold.
    const double min_incr_left = (1.0 / (1 << 14)) / (m22 * m22);
    do {
      m12 += 1;
      m21 += 1;
      lik_ddr = ddr_mul(lik_ddr, ddr_accurate_div(ddr_mul2d(m11, m22), ddr_mul2d(m12, m21)));
      m11 -= 1;
      m22 -= 1;
      tailsum_ddr = ddr_add(tailsum_ddr, lik_ddr);
    } while (lik_ddr.x[0] > tailsum_ddr.x[0] * min_incr_left);
    if (m22 > 0) {
      double lik = lik_ddr.x[0];
      double tailsum = 0.0;
      while (1) {
        m12 += 1;
        m21 += 1;
        lik *= m11 * m22 / (m12 * m21);
        m11 -= 1;
        m22 -= 1;
        const double preadd = tailsum;
        tailsum += lik;
        if (tailsum == preadd) {
          break;
        }
      }
      tailsum_ddr = ddr_addd(tailsum_ddr, tailsum);
    }
    lik_ddr = tailenter_lik_ddr;
    m22 = tailenter_m22;
    m11 = m11_minus_m22 + m22;
    m12 = mx2 - m22;
    m21 = m2x - m22;
  }
  while (ddr_ltd(tailsum_ddr, 1.0)) {
    m11 += 1;
    m22 += 1;
    lik_ddr = ddr_mul(lik_ddr, ddr_accurate_div(ddr_mul2d(m12, m21), ddr_mul2d(m11, m22)));
    m12 -= 1;
    m21 -= 1;
    tailsum_ddr = ddr_add(tailsum_ddr, lik_ddr);
  }
  return final_return_incr + S_CAST(int64_t, inv? (m2x - m22) : m22);
}

int64_t Qhyper(dd_real p_or_lnp_ddr, int64_t ac, int64_t bd, int64_t ab, uint32_t logp, uint32_t upper_tail) {
  // Boundary targets map to the ends of the support [lo, hi] (lower tail: hi
  // for p >= 1, lo for p <= 0; upper tail: the reverse).  Handled here since
  // e.g. 1 - p would otherwise turn p = 1 into a tiny-tail query.
  const int64_t lo = MAXV(0, ab - bd);
  const int64_t hi = MINV(ab, ac);
  // (Compare the full dd_real: a nudged 1 - 2^{-54} has x[0] == 1.)
  if (logp? (p_or_lnp_ddr.x[0] >= 0.0) : (!ddr_ltd(p_or_lnp_ddr, 1.0))) {
    return upper_tail? lo : hi;
  }
  if (logp? (p_or_lnp_ddr.x[0] == -INFINITY_D) : (p_or_lnp_ddr.x[0] <= 0.0)) {
    return upper_tail? hi : lo;
  }
  if (!upper_tail) {
    return QhyperLower(p_or_lnp_ddr, ac, bd, ab, logp);
  }
  // Smallest k for which P(X > k) <= p.
  const uint32_t big_target = logp? (p_or_lnp_ddr.x[0] >= _ddr_log05.x[0]) : (p_or_lnp_ddr.x[0] >= 0.5);
  if (big_target) {
    // 1 - p < 0.5 is computed accurately here, and P(X > k) <= p <=>
    // cdf(k) >= 1 - p.
    if (logp) {
      p_or_lnp_ddr = ddr_negate(ddr_expm1(p_or_lnp_ddr));
    } else {
      p_or_lnp_ddr = ddr_negate(ddr_subd(p_or_lnp_ddr, 1.0));
    }
    return QhyperLower(p_or_lnp_ddr, ac, bd, ab, 0);
  }
  // Mirror: Y := ab - X is hypergeometric with the column totals swapped, and
  // P(X > k) = cdf_Y(ab - k - 1).  If j is the smallest value with cdf_Y(j) >=
  // p (strictly greater, after the caller's upward half-ulp nudge), the answer
  // is ab - j.  This avoids forming 1 - p, which loses everything when p is
  // tiny.  An exact tie cdf_Y(j) == p is resolved as if p had been nudged up,
  // which is what QhyperHalfUlp() does; p == 0.5 is sent to the branch above
  // so that QhyperLower()'s exact symmetric-median rule stays correct.
  return ab - QhyperLower(p_or_lnp_ddr, bd, ac, ab, logp);
}

// ---- Huge tables (PhyperHuge()) ----
//
// With N up to 2^901, the cells needn't be representable as doubles (or even
// as dd_reals: n - k + q can need three doubles), and m11*m22 - m12*m21
// cancels by up to ~900 bits near the mean.  So:
// - D = m11*m22 - m12*m21 = q*(m + n) - m*k is computed exactly, as a
//   floating-point expansion (Shewchuk) of two-prods of the (exact, scaled)
//   double parameters.  Everything that needs to know where the table is
//   relative to its mean derives from D; the cells themselves are only used
//   rounded to dd_real, which costs ~2^{-106} relative per factor.
// - Products of counts are formed after scaling by 2^{-e}, so they can't
//   overflow.  (Since all parameters are integers, products of scaled
//   values are multiples of 2^{-2e}, and e <= 451 keeps those normal.)
// - The point log-likelihood comes from Loader's saddle-point form, with each
//   cell's deviation from its mean (+/-D/N) passed to loader_bd0_d(), so it
//   has ~2^{-100} relative error no matter how far out in the tail it is.

typedef struct PhyperExpansionStruct {
  double comp[24];  // nonoverlapping, increasing magnitude
  uint32_t len;
} PhyperExpansion;

static void PhyperExpansionGrow(double bb, PhyperExpansion* ep) {
  // Shewchuk's GROW-EXPANSION with zero elimination.
  double qq = bb;
  uint32_t hlen = 0;
  for (uint32_t i = 0; i != ep->len; ++i) {
    double hh;
    qq = qd_two_sum(qq, ep->comp[i], &hh);
    if (hh != 0.0) {
      ep->comp[hlen++] = hh;
    }
  }
  if ((qq != 0.0) || (!hlen)) {
    ep->comp[hlen++] = qq;
  }
  ep->len = hlen;
}

static void PhyperExpansionAddProd(double aa, double bb, PhyperExpansion* ep) {
  double err;
  const double prod = qd_two_prod(aa, bb, &err);
  PhyperExpansionGrow(err, ep);
  PhyperExpansionGrow(prod, ep);
}

static dd_real PhyperExpansionToDdr(const PhyperExpansion* ep) {
  // The components don't overlap, so summing them from the smallest up has
  // no harmful cancellation.
  dd_real result_ddr = ddr_maked(0.0);
  for (uint32_t i = 0; i != ep->len; ++i) {
    result_ddr = ddr_addd(result_ddr, ep->comp[i]);
  }
  return result_ddr;
}

typedef struct PhyperHugeTableStruct {
  // Cells, rounded to dd_real.
  dd_real m11;
  dd_real m12;
  dd_real m21;
  dd_real m22;
  dd_real N;
  dd_real nc;  // N - k
  double m;
  dd_real n;
  double k;
  int32_t e;
  dd_real d_s;  // (m11*m22 - m12*m21) * 2^{-2e}
  dd_real dev_s;  // (m11*m22 - m12*m21 + N/2) * 2^{-2e}
  dd_real nc_minus_n;  // N - 2k
} PhyperHugeTable;

// log P(X = m11), via Loader's saddle-point decomposition:
//   log(K! M! n! nc! / (N! m11! m12! m21! m22!))
//   = -sum_cells bd0(cell, mu_cell)
//     + (stirlerr(K) + stirlerr(M) + stirlerr(n) + stirlerr(nc) - stirlerr(N)
//        - sum_cells stirlerr(cell))
//     + (1/2) log(K M n nc / (N prod_cells cell))
//     + (#margins - 1 - #cells) log(2pi)/2,
// where K, M are the row totals, n, nc the column totals, mu_cell = (row
// total)(column total)/N, and zero cells and margins are left out of the
// last three sums (zero cells contribute bd0(0, mu) = mu to the first).
static dd_real PhyperHugeLnProb(const PhyperHugeTable* tp) {
  const dd_real k_over_N_ddr = ddr_accurate_div(ddr_maked(tp->k), tp->N);
  const dd_real nc_over_N_ddr = ddr_accurate_div(tp->nc, tp->N);
  // mu_cell, and cell - mu_cell = +/-D/N.
  const dd_real mu_ddrs[4] = {ddr_muld(k_over_N_ddr, tp->m), ddr_muld(nc_over_N_ddr, tp->m), ddr_mul(k_over_N_ddr, tp->n), ddr_mul(nc_over_N_ddr, tp->n)};
  const dd_real cell_ddrs[4] = {tp->m11, tp->m12, tp->m21, tp->m22};
  const dd_real dev_ddr = ddr_mul_pwr2(ddr_accurate_div(tp->d_s, ddr_mul_pwr2(tp->N, ldexp(1.0, -tp->e))), ldexp(1.0, tp->e));
  dd_real bd0_sum_ddr = ddr_maked(0.0);
  dd_real stirlerr_sum_ddr = ddr_negate(ddr_stirlerr(tp->N));
  dd_real log_sum_ddr = ddr_negate(ddr_log(tp->N));
  double half_log_2pi_mult = -1;
  const dd_real margin_ddrs[4] = {ddr_maked(tp->m), tp->n, ddr_maked(tp->k), tp->nc};
  for (uint32_t i = 0; i != 4; ++i) {
    // A zero margin is only possible with midp at a degenerate distribution.
    if (!ddr_is_zero(margin_ddrs[i])) {
      stirlerr_sum_ddr = ddr_add(stirlerr_sum_ddr, ddr_stirlerr(margin_ddrs[i]));
      log_sum_ddr = ddr_add(log_sum_ddr, ddr_log(margin_ddrs[i]));
      half_log_2pi_mult += 1;
    }
  }
  for (uint32_t i = 0; i != 4; ++i) {
    const dd_real cell_ddr = cell_ddrs[i];
    if (ddr_is_zero(cell_ddr)) {
      bd0_sum_ddr = ddr_add(bd0_sum_ddr, mu_ddrs[i]);
      continue;
    }
    const dd_real cell_dev_ddr = ((i == 0) || (i == 3))? dev_ddr : ddr_negate(dev_ddr);
    bd0_sum_ddr = ddr_add(bd0_sum_ddr, loader_bd0_d(cell_ddr, mu_ddrs[i], cell_dev_ddr));
    stirlerr_sum_ddr = ddr_sub(stirlerr_sum_ddr, ddr_stirlerr(cell_ddr));
    log_sum_ddr = ddr_sub(log_sum_ddr, ddr_log(cell_ddr));
    half_log_2pi_mult -= 1;
  }
  return ddr_add3(ddr_negate(bd0_sum_ddr), stirlerr_sum_ddr, ddr_add(ddr_mul_pwr2(log_sum_ddr, 0.5), ddr_muld(_ddr_half_log_2pi, half_log_2pi_mult)));
}

// Returns the expansion order to use, or 0 for summation.  Mirrors
// PhyperUniformOrder() with both_sides = 0, but takes the shifted log odds
// ratio from the exact deviation.
static uint32_t PhyperHugeUniformOrder(const PhyperHugeTable* tp) {
  const double aa = tp->m11.x[0] + 0.5;
  const double bb = tp->m12.x[0] - 0.5;
  const double cc = tp->m21.x[0] - 0.5;
  const double dd = tp->m22.x[0] + 0.5;
  if ((bb <= 0) || (cc <= 0)) {
    return 0;
  }
  const double vv = 1.0 / (1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd);
  if (!(vv >= HYPERGEOM_UNIFORM_J4_MIN_V)) {
    return 0;
  }
  const uint32_t order = (vv >= HYPERGEOM_UNIFORM_J2_MIN_V)? 2 : ((vv >= HYPERGEOM_UNIFORM_J3_MIN_V)? 3 : 4);
  const double scale = ldexp(1.0, -tp->e);
  const double tt = log1p(tp->dev_s.x[0] / ((bb * scale) * (cc * scale)));
  const double abs_t = fabs(tt);
  const double tail_terms = 97.0 / (sqrt(tt * tt + 97.0 / vv) + abs_t);
  if (tail_terms <= HYPERGEOM_UNIFORM_MIN_TAIL_TERMS) {
    return 0;
  }
  const uint32_t near_center = (abs_t * sqrt(vv) < 1.25 * HypergeomUniformWCrit(order));
  double uniform_cost;
  if (!near_center) {
    uniform_cost = kPhyperUniformCost[order];
  } else {
    if (order == 4) {
      return 0;
    }
    uniform_cost = kPhyperUniformCenterCost[order];
  }
  return (tail_terms > uniform_cost)? order : 0;
}

// Sum of P(X = j) / P(X = m11) over the lower tail j <= m11 (if !is_upper)
// or the upper tail j > m11, with the j = m11 term weighted by 1/2 if midp
// (i.e. included in the upper sum and halved in the lower one).
static dd_real PhyperHugeTailSum(const PhyperHugeTable* tp, uint32_t is_upper, uint32_t midp) {
  // Cells that decrease / increase as we step into the tail.
  const dd_real dec1_ddr = is_upper? tp->m12 : tp->m11;
  const dd_real dec2_ddr = is_upper? tp->m21 : tp->m22;
  const dd_real inc1_ddr = is_upper? tp->m11 : tp->m12;
  const dd_real inc2_ddr = is_upper? tp->m22 : tp->m21;
  dd_real sum_ddr = ddr_maked(is_upper? (midp? 0.5 : 0.0) : (midp? 0.5 : 1.0));
  dd_real term_ddr = ddr_maked(1.0);
  for (double dj = 0; ; dj += 1) {
    const dd_real numer1_ddr = ddr_addd(dec1_ddr, -dj);
    const dd_real numer2_ddr = ddr_addd(dec2_ddr, -dj);
    if ((numer1_ddr.x[0] <= 0) || (numer2_ddr.x[0] <= 0)) {
      break;
    }
    // Ratio of consecutive likelihoods; the two quotients can't overflow.
    const dd_real ratio_ddr = ddr_mul(ddr_accurate_div(numer1_ddr, ddr_addd(inc1_ddr, dj + 1)), ddr_accurate_div(numer2_ddr, ddr_addd(inc2_ddr, dj + 1)));
    term_ddr = ddr_mul(term_ddr, ratio_ddr);
    sum_ddr = ddr_add(sum_ddr, term_ddr);
    // The likelihood is log-concave, so once the ratio is below 1, the
    // remaining terms are bounded by a geometric series.
    const double rr = ratio_ddr.x[0];
    if ((rr < 1.0) && (term_ddr.x[0] * rr < (1.0 - rr) * sum_ddr.x[0] * k2m64 * k2m44 * (1.0 / 16))) {
      break;
    }
  }
  return sum_ddr;
}

double PhyperHuge(double q, double m, dd_real n_ddr, double k, uint32_t lower_tail, uint32_t midp, uint32_t logp) {
  const double n_hi = n_ddr.x[0];
  const double n_lo = n_ddr.x[1];
  PhyperExpansion expansion;
  // Support is [max(0, k - n), min(k, m)].  Compare exactly.
  {
    // q + n - k < 0?  The sign of a nonoverlapping expansion is the sign of
    // its largest component.
    expansion.len = 0;
    PhyperExpansionGrow(n_lo, &expansion);
    PhyperExpansionGrow(n_hi, &expansion);
    PhyperExpansionGrow(-k, &expansion);
    PhyperExpansionGrow(q, &expansion);
    const uint32_t below = (q < 0) || (expansion.comp[expansion.len - 1] < 0);
    const uint32_t above = (q > k) || (q > m) || ((q == fmin(k, m)) && (!midp));
    if (below || above) {
      const uint32_t is_one = (above == lower_tail);
      if (logp) {
        return is_one? 0.0 : -INFINITY_D;
      }
      return is_one? 1.0 : 0.0;
    }
  }
  PhyperHugeTable table;
  table.m = m;
  table.n = n_ddr;
  table.k = k;
  table.m11 = ddr_maked(q);
  table.m12 = ddr_add2d(m, -q);  // exact
  table.m21 = ddr_add2d(k, -q);  // exact
  // m22 = n - k + q: still in the expansion.
  table.m22 = PhyperExpansionToDdr(&expansion);
  expansion.len = 0;
  PhyperExpansionGrow(n_lo, &expansion);
  PhyperExpansionGrow(n_hi, &expansion);
  PhyperExpansionGrow(m, &expansion);
  table.N = PhyperExpansionToDdr(&expansion);
  PhyperExpansionGrow(-k, &expansion);
  table.nc = PhyperExpansionToDdr(&expansion);
  PhyperExpansionGrow(-k, &expansion);
  table.nc_minus_n = PhyperExpansionToDdr(&expansion);
  int32_t ee = ilogb(table.N.x[0]) - 450;
  if (ee < 0) {
    ee = 0;
  }
  table.e = ee;
  {
    // D * 2^{-2e} = (q*m + q*n - m*k) * 2^{-2e}.  Scaling by 2^{-e} is exact,
    // and since everything is an integer, all the two-prod components are
    // multiples of 2^{-2e} >= 2^{-902}: no underflow.
    const double scale = ldexp(1.0, -ee);
    const double q_s = q * scale;
    const double m_s = m * scale;
    const double nh_s = n_hi * scale;
    const double nl_s = n_lo * scale;
    const double k_s = k * scale;
    expansion.len = 0;
    PhyperExpansionAddProd(q_s, m_s, &expansion);
    PhyperExpansionAddProd(q_s, nh_s, &expansion);
    PhyperExpansionAddProd(q_s, nl_s, &expansion);
    PhyperExpansionAddProd(-m_s, k_s, &expansion);
    table.d_s = PhyperExpansionToDdr(&expansion);
    PhyperExpansionGrow(0.5 * m_s * scale, &expansion);
    PhyperExpansionGrow(0.5 * nh_s * scale, &expansion);
    PhyperExpansionGrow(0.5 * nl_s * scale, &expansion);
    table.dev_s = PhyperExpansionToDdr(&expansion);
  }
  // Compute log of the smaller-ish tail: the lower tail P(X <= q) if
  // dev <= 0, otherwise the upper tail P(X > q) (midp-adjusted).
  uint32_t is_upper = (table.dev_s.x[0] > 0);
  dd_real ln_tail_ddr;
  const uint32_t order = PhyperHugeUniformOrder(&table);
  if (order) {
    HuHugeInput hin;
    hin.a = ddr_addd(table.m11, 0.5);
    hin.b = ddr_addd(table.m12, -0.5);
    hin.c = ddr_addd(table.m21, -0.5);
    hin.d = ddr_addd(table.m22, 0.5);
    hin.K = ddr_maked(m);
    hin.M = n_ddr;
    hin.n = ddr_maked(k);
    hin.nc = table.nc;
    hin.N = table.N;
    hin.nc_minus_n = table.nc_minus_n;
    hin.dev_s = table.dev_s;
    hin.e = ee;
    ln_tail_ddr = HypergeomUniformLnTailHuge(&hin, order, &is_upper);
    // Upper: T + P(X = q)/2.  Lower: T - P(X = q)/2 >= T/2.  Where the
    // expansion applies (|t| < ~0.194), the log of the adjustment factor is
    // at most ~0.2 in magnitude, and its absolute error is ~|log(T)| *
    // 2^{-104}.  So once |log(T)| > 2^90, it's negligible (and it can't be
    // computed this way anyway, since log(P(X = q)) - log(T) would be
    // garbage).
    if (midp && (ln_tail_ddr.x[0] > -0x1p90)) {
      const dd_real ln_prob_ddr = PhyperHugeLnProb(&table);
      dd_real half_ratio_ddr = ddr_mul_pwr2(ddr_exp(ddr_sub(ln_prob_ddr, ln_tail_ddr)), 0.5);
      if (!is_upper) {
        half_ratio_ddr = ddr_negate(half_ratio_ddr);
      }
      ln_tail_ddr = ddr_add(ln_tail_ddr, ddr_log1p(half_ratio_ddr));
    }
  } else {
    const dd_real sum_ddr = PhyperHugeTailSum(&table, is_upper, midp);
    if (ddr_is_zero(sum_ddr)) {
      // Empty upper tail (q is at the top of the support, without midp).
      const uint32_t is_one = lower_tail;
      if (logp) {
        return is_one? 0.0 : -INFINITY_D;
      }
      return is_one? 1.0 : 0.0;
    }
    ln_tail_ddr = ddr_add(PhyperHugeLnProb(&table), ddr_log(sum_ddr));
  }
  if (is_upper != lower_tail) {
    if (logp) {
      return ln_tail_ddr.x[0];
    }
    if (ln_tail_ddr.x[0] < -800.0) {
      return 0.0;
    }
    return ddr_to_double_unscale128(ddr_exp(ddr_add(ln_tail_ddr, _ddr_128log2)));
  }
  // Complement; the tail computed above is at most ~1/2 (for tiny tables,
  // somewhat more), so there's no harmful cancellation.
  if (!logp) {
    return -ddr_subd(ddr_exp(ln_tail_ddr), 1.0).x[0];
  }
  return ddr_log1p_negexp(ln_tail_ddr);
}

#ifdef __cplusplus
}
#endif
