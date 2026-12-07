#ifndef __HYPERGEOM_UNIFORM_H__
#define __HYPERGEOM_UNIFORM_H__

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

// Uniform (double-saddlepoint / Temme erfc) asymptotic expansion of the
// hypergeometric cdf: the analogue of BASYM for the binomial cdf.  Its cost
// is O(1), independent of the table size, while direct summation costs
// O(sigma) near the mode.
//
// With N = m11 + m12 + m21 + m22, and the cells shifted by the midpoint
// correction (a, b, c, d) = (m11 + 1/2, m12 - 1/2, m21 - 1/2, m22 + 1/2):
// - D := ad - bc = m11*m22 - m12*m21 + N/2 (computed exactly) gives the
//   side of the mean;
// - w := sign(D) * sqrt(2 * sum_{4 cells} bd0(cell, cell mean)) is the
//   signed "Temme variable";
// - lower P(X <= m11) = Phi(w) + phi(w) * corr      (D <= 0),
//   upper P(X > m11)  = Phi(-w) - phi(w) * corr     (D > 0),
//   where corr is the order-J correction, evaluated with runtime Taylor
//   series ("jets"; see hypergeom_uniform.cc).
// Relative truncation error is ~C_J * V^{-(J+1)}, where
// V = 1 / (1/a + 1/b + 1/c + 1/d) is the local variance.  For
// |t| < 0.194 (t = log(ad/(bc)); this is implied by a predicted direct-
// summation length above 250 terms), J = 2 stays below 2^{-67} for
// V >= 8.5e5, J = 3 for V >= 2.4e4, and J = 4 for V >= 3e3.  Deeper tails
// need larger V, and are cheap to sum directly anyway.
//
// For |w| < W_CRIT[J] (0.05 for J = 2, 0.12 for J = 3, 0.3 for J = 4) the
// correction loses accuracy to cancellation between its pole terms.  For
// J = 2 and 3, corr is then Lagrange-interpolated from six nodes at
// |w| ~ W_CRIT..3*W_CRIT ("centre scheme"; ~6x the cost).  J = 4 has no
// centre scheme (six nodes are not accurate enough at V ~ 3e3), so it must
// only be used for |w| >= 0.3.
//
// The expansion and its jet evaluation were developed by a collaborator
// (hypergeom_paper/dev/).  This implementation was checked against their
// rigorous arb reference values (15,522 tables, N up to 2^50) and against
// 60-digit ratio summation (855 tables).  Worst log-tail errors where the
// expansion applies: 2^{-71.4} (J = 2), 2^{-78.0} (J = 2 centre),
// 2^{-71.0} (J = 3), 2^{-72.3} (J = 3 centre), 2^{-71.3} (J = 4), apart
// from N ~ 2^50 tables, where |ln P| * 2^{-106} (the conditioning floor of any double-double
// method) already exceeds 2^{-67}.

#include "plink2_base.h"
#include "plink2_highprec.h"

#ifdef __cplusplus
namespace plink2 {
#endif

// Minimum V for which each order meets the accuracy target.
#define HYPERGEOM_UNIFORM_J2_MIN_V 8.5e5
#define HYPERGEOM_UNIFORM_J3_MIN_V 2.4e4
#define HYPERGEOM_UNIFORM_J4_MIN_V 3e3

// Returns log(P(X <= m11)) and sets *is_upper_ptr to 0 when D <= 0;
// otherwise returns log(P(X > m11)) and sets *is_upper_ptr to 1.  (The
// returned tail is at most ~1/2, so the complement can be computed without
// harmful cancellation.)
// order must be 2, 3, or 4.  m11..m22 must be nonnegative integers with sum
// < 2^52.  For the result to be accurate, V must be at least
// HYPERGEOM_UNIFORM_J{order}_MIN_V and |t| must be below ~0.194; with
// order 4, |w| must also be at least HypergeomUniformWCrit(4).
// If center_ptr is non-null, *center_ptr is set to 1 when |w| <
// HypergeomUniformWCrit(order), and 0 otherwise.  (For order 2 or 3, the
// centre scheme was then used; for order 4, the result is inaccurate, and
// NaN at w = 0.)
dd_real HypergeomUniformLnTail(double m11, double m12, double m21, double m22, uint32_t order, uint32_t* is_upper_ptr, uint32_t* center_ptr);

// Inputs for HypergeomUniformLnTailHuge(), which handles tables whose cells
// need not be exactly representable as doubles, up to N ~ 2^900.  The
// caller derives everything from the exact cells; products that could
// overflow are passed scaled by 2^{-2e} (individual values by 2^{-e}).
typedef struct HuHugeInputStruct {
  // Shifted cells m11 + 1/2, m12 - 1/2, m21 - 1/2, m22 + 1/2.
  dd_real a;
  dd_real b;
  dd_real c;
  dd_real d;
  dd_real K;  // m11 + m12
  dd_real M;  // m21 + m22
  dd_real n;  // m11 + m21
  dd_real nc;  // m12 + m22
  dd_real N;
  dd_real nc_minus_n;  // N - 2n, from the exact cells
  dd_real dev_s;  // (m11*m22 - m12*m21 + N/2) * 2^{-2e}, from the exact cells
  int32_t e;
} HuHugeInput;

// Same contract as HypergeomUniformLnTail() (including the V, |t|, and
// order-4 |w| requirements), except that the centre-scheme flag isn't
// reported.  For V >= 2^140, the leading-order correction is used regardless
// of order (the jet recurrences would overflow).
dd_real HypergeomUniformLnTailHuge(const HuHugeInput* hp, uint32_t order, uint32_t* is_upper_ptr);

// Double-precision variant, for PhyperApprox(): relative error ~2^{-51}
// (worst observed 2^{-51.0}).  Represents the same tail as
// HypergeomUniformLnTail(), returning 1 for the upper tail P(X > m11) and 0
// for the lower tail P(X <= m11), as
//   *mant_ptr * exp(*ln_scale_hi_ptr + *ln_scale_lo_ptr).
// order must be 1 or 2.  For the result to be accurate, V must be at least
// HYPERGEOM_UNIFORM_APPROX_J{order}_MIN_V and the predicted double-precision
// tail-sum length 76.2 / (sqrt(t^2 + 76.2/V) + |t|) must exceed
// HYPERGEOM_UNIFORM_APPROX_MIN_TAIL_TERMS.
#define HYPERGEOM_UNIFORM_APPROX_J1_MIN_V 1.2e7
#define HYPERGEOM_UNIFORM_APPROX_J2_MIN_V 3.5e4
#define HYPERGEOM_UNIFORM_APPROX_MIN_TAIL_TERMS 40.0
uint32_t HypergeomUniformApproxTail(double m11, double m12, double m21, double m22, uint32_t order, double* ln_scale_hi_ptr, double* ln_scale_lo_ptr, double* mant_ptr);

// Returns the order to pass to HypergeomUniformApproxTail() for this table
// (1 or 2), or 0 if neither meets the accuracy target.  m12 and m21 must be
// >= 1.  Also sets *tail_terms_ptr to the predicted double-precision
// tail-summation length (see above) and *center_ptr to the number of centre-
// scheme nodes HypergeomUniformApproxTail() will evaluate (0 if |w| is large
// enough that it isn't used, otherwise 4 or 6).  Outputs other than *vv_ptr
// are only set when V >= HYPERGEOM_UNIFORM_APPROX_J2_MIN_V.
uint32_t HypergeomUniformApproxOrder(double m11, double m12, double m21, double m22, double* tail_terms_ptr, double* vv_ptr, uint32_t* center_ptr);

// The W_CRIT threshold described above.
HEADER_INLINE double HypergeomUniformWCrit(uint32_t order) {
  return (order == 2)? 0.05 : ((order == 3)? 0.12 : 0.3);
}

// The expansion's V thresholds were fitted for |t| < 0.194; a predicted
// dd_real tail-summation length V(sqrt(t^2 + 97/V) - |t|) above this many
// terms implies that.
#define HYPERGEOM_UNIFORM_MIN_TAIL_TERMS 250.0

// Returns the order to pass to HypergeomUniformLnTail() for this table (the
// cheapest of 2, 3, and 4 that meets the accuracy target), or 0 if no order
// does.  m12 and m21 must be >= 1.  Also sets *tail_terms_ptr to the
// predicted dd_real tail-summation length (see above), *abs_t_ptr to |t|,
// *vv_ptr to V, and *center_ptr to 1 if the centre scheme is predicted to be
// used (with a 1.25x safety margin on W_CRIT), 0 otherwise.  The outputs are
// set even when 0 is returned, unless V < HYPERGEOM_UNIFORM_J4_MIN_V (then
// only *vv_ptr is set).
uint32_t HypergeomUniformOrder(double m11, double m12, double m21, double m22, double* tail_terms_ptr, double* abs_t_ptr, double* vv_ptr, uint32_t* center_ptr);

#ifdef __cplusplus
}
#endif

#endif  // __HYPERGEOM_UNIFORM_H__
