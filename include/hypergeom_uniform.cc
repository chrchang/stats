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

#include "hypergeom_uniform.h"
#include "special_func.h"

namespace plink2 {

// The order-J correction is evaluated by "runtime jets": truncated Taylor
// series in tau = t - t_hat along the saddle curve, combined via
// Lagrange-Buermann inversion.  This is a port of jet_correction<T, J>()
// from the collaborator's prototype (derivation in
// hypergeom_paper/dev/notes/jets.md).  It is numerically equivalent to the
// generated closed forms it replaces (agreement to ~2^{-100} at the tail
// scale for |w| >= 3; the same pole-cancellation loss near w = 0), and takes
// ~9x fewer operations at J = 3.  Outline, with all series to degree 2J:
//  1. Saddle curve by the Taylor method on the ODE
//       A1' = r1 V, A2' = -r2 V, r1' = -2 e1 V, r2' = 2 e2 V,
//     where Hi = 1/(A1+A2) and V = A1 A2 Hi = psi''.
//  2. Row cumulants c_m = sum_rows sum_a L[m][a] A alpha^(a-1) r^(m-2a)
//     (alpha = A e; L holds the integer coefficients of the logistic
//     derivatives), c_m to degree 2J-(m-2).  (The cheaper recursion
//     C_{m+1} = (1 + A_other/A_this) C_m' is unstable when the two rows'
//     A values are very unequal.)
//  3. Inner amplitude grades by Lagrange-Buermann: with
//     a_j = 2 (-1)^j c_{j+2} Hi / (j+2)!,
//       G[k] = (-1)^k (2k-1)!! Hi^k [xi^2k] (1 + sum_j a_j xi^j)^{-(2k+1)/2},
//     and the strict-truncation amplitudes B^(g) = sH sum_{k<=g/2} G[k].
//     B0^(g) likewise at t = 0, with scalars.
//  4. Kernel kappa = -1/(2 S cosh(tau/2) + 2 C sinh(tau/2)).
//  5. Temme map, also by Lagrange-Buermann (no series reversion):
//       F_p[B] = [tau^p] B kappa W^{-(p+1)/2},
//       W = sum_i 2 V_i tau^i / ((i+1)(i+2)).
//  6. Sigma = sum_m (-1)^m (2m-1)!! (F_2m[B^(2(J-m))] + B0^(2(J-m))/w^(2m+1));
//     the correction is Sigma / B0^(2J).
// Series powers use the J.C.P. Miller recurrence
//   k f_0 P_k = sum_j ((alpha+1) j - k) f_j P_{k-j}.
// Every sum of products goes through a compensated dot-product accumulator
// (Ogita-Rump-Oishi "Dot2" style), which is ~1.5-2x faster than chained dd
// additions with no accuracy loss.
namespace hu_internal {

// Loop unrolling for the jet code, with the count given by the enclosing
// template's kUnroll parameter.  Full unrolling (the loop bounds are
// compile-time constants once the outer loops are unrolled) lets the
// compiler keep the short double series in registers: JetCorrection<2, DS>()
// is ~3x faster with it, at -O2 under both clang and gcc, which otherwise
// leave these loops rolled.  The DD instantiations (J up to 4) don't get it:
// it would multiply this file's compile time by ~15 and its code size by
// ~3.5.
#if defined(__clang__) || (defined(__GNUC__) && (__GNUC__ >= 8))
#  define HU_UNROLL _Pragma("GCC unroll kUnroll")
#else
#  define HU_UNROLL
#endif


struct DD {
  dd_real v;
  DD() {}
  DD(int i) : v(ddr_maked(i)) {}
  // Prevent accidental double -> int -> DD conversion.
  DD(double) = delete;
  explicit DD(dd_real x) : v(x) {}
};

static inline DD operator+(DD a, DD b) {
  return DD(ddr_add(a.v, b.v));
}

static inline DD operator-(DD a) {
  return DD(ddr_negate(a.v));
}

static inline DD operator*(DD a, DD b) {
  return DD(ddr_mul(a.v, b.v));
}

static inline DD operator/(DD a, DD b) {
  return DD(ddr_accurate_div(a.v, b.v));
}

static inline DD sqrt(DD a) {
  return DD(ddr_sqrt(a.v));
}

// Multiplication by an exact double (small integer or half-integer).
static inline DD Muld(DD a, double b) {
  return DD(ddr_muld(a.v, b));
}

// Compensated accumulator for sums of dd products: the high word is updated
// with an exact two_sum, its rounding error and the products' low-order
// parts are accumulated in a double, and one renormalization happens at the
// end.  Error ~n u^2 sum |a_i b_i| (u = 2^{-53}).
struct Acc {
  double hi;
  double lo;
  Acc() : hi(0.0), lo(0.0) {}
  void Fma(DD a, DD b) {
    double e;
    double t;
    const double p = qd_two_prod(a.v.x[0], b.v.x[0], &e);
    e += a.v.x[0] * b.v.x[1] + a.v.x[1] * b.v.x[0];
    hi = qd_two_sum(hi, p, &t);
    lo += t + e;
  }
  void Fmad(DD a, double c) {
    double e;
    double t;
    const double p = qd_two_prod(a.v.x[0], c, &e);
    e += a.v.x[1] * c;
    hi = qd_two_sum(hi, p, &t);
    lo += t + e;
  }
  void Add(DD a) {
    double t;
    hi = qd_two_sum(hi, a.v.x[0], &t);
    lo += t + a.v.x[1];
  }
  DD Get() const {
    double e;
    const double s = qd_two_sum(hi, lo, &e);
    return DD(ddr_make(s, e));
  }
};

// Plain double counterpart of DD, for the double-precision variant
// (HypergeomUniformApproxTail()).
struct DS {
  double v;
  DS() {}
  DS(int i) : v(i) {}
  DS(double) = delete;
  explicit DS(dd_real x) : v(x.x[0]) {}
  static DS Make(double x) {
    DS r;
    r.v = x;
    return r;
  }
};

static inline DS operator+(DS a, DS b) {
  return DS::Make(a.v + b.v);
}

static inline DS operator-(DS a) {
  return DS::Make(-a.v);
}

static inline DS operator*(DS a, DS b) {
  return DS::Make(a.v * b.v);
}

static inline DS operator/(DS a, DS b) {
  return DS::Make(a.v / b.v);
}

static inline DS sqrt(DS a) {
  return DS::Make(::sqrt(a.v));
}

static inline DS Muld(DS a, double b) {
  return DS::Make(a.v * b);
}

struct AccS {
  double s;
  AccS() : s(0.0) {}
  void Fma(DS a, DS b) {
    s += a.v * b.v;
  }
  void Fmad(DS a, double c) {
    s += a.v * c;
  }
  void Add(DS a) {
    s += a.v;
  }
  DS Get() const {
    return DS::Make(s);
  }
};

template <typename T> struct AccOf;
template <> struct AccOf<DD> {
  typedef Acc type;
};
template <> struct AccOf<DS> {
  typedef AccS type;
};

// [tau^k] of a*b.
template <int32_t kUnroll, typename T> static inline T Conv(const T* a, const T* b, int32_t k) {
  typename AccOf<T>::type s;
  HU_UNROLL
  for (int32_t i = 0; i <= k; ++i) {
    s.Fma(a[i], b[k - i]);
  }
  return s.Get();
}

// Constant tables, built once per J.
template <int32_t J, typename T = DD> struct JetConst {
  static constexpr int32_t kDeg = 2 * J;
  T inv[kDeg + 3];  // 1/k
  T afac[kDeg + 1];  // 2 (-1)^j / (j+2)!
  T kc[kDeg + 1];  // 1/(2^(i-1) i!): series coefficients of 2cosh(tau/2), 2sinh(tau/2)
  T wc[kDeg + 1];  // 2/((i+1)(i+2))
  // Logistic derivatives l_m(alpha, r) = sum_a L[m][a] alpha^a r^(m-2a).
  double L[kDeg + 3][J + 2];
  JetConst() {
    inv[0] = DD(0);
    for (int32_t k = 1; k <= kDeg + 2; ++k) {
      inv[k] = DD(1) / DD(k);
    }
    for (int32_t j = 0; j <= kDeg; ++j) {
      DD f(1);
      for (int32_t i = 2; i <= j + 2; ++i) {
        f = f * DD(i);
      }
      afac[j] = DD((j % 2)? -2 : 2) / f;
      DD g(1);
      for (int32_t i = 2; i <= j; ++i) {
        g = g * DD(i);
      }
      kc[j] = DD(2) / (g * DD(1 << j));
      wc[j] = DD(2) / DD((j + 1) * (j + 2));
    }
    for (int32_t m = 0; m <= kDeg + 2; ++m) {
      for (int32_t a = 0; a <= J + 1; ++a) {
        L[m][a] = 0;
      }
    }
    L[2][1] = 1;
    // d(alpha^a r^b) = a alpha^a r^(b+1) - 2b alpha^(a+1) r^(b-1)
    for (int32_t m = 2; m < kDeg + 2; ++m) {
      for (int32_t a = 1; (a <= J + 1) && (2 * a <= m); ++a) {
        const int32_t b = m - 2 * a;
        L[m + 1][a] += a * L[m][a];
        if ((b > 0) && (a + 1 <= J + 1)) {
          L[m + 1][a + 1] -= 2.0 * b * L[m][a];
        }
      }
    }
  }
};

// The DS tables are the DD tables' high words.
template <int32_t J> struct JetConst<J, DS> {
  static constexpr int32_t kDeg = 2 * J;
  DS inv[kDeg + 3];
  DS afac[kDeg + 1];
  DS kc[kDeg + 1];
  DS wc[kDeg + 1];
  double L[kDeg + 3][J + 2];
  JetConst() {
    const JetConst<J, DD> src;
    for (int32_t k = 0; k <= kDeg + 2; ++k) {
      inv[k] = DS(src.inv[k].v);
    }
    for (int32_t j = 0; j <= kDeg; ++j) {
      afac[j] = DS(src.afac[j].v);
      kc[j] = DS(src.kc[j].v);
      wc[j] = DS(src.wc[j].v);
    }
    for (int32_t m = 0; m <= kDeg + 2; ++m) {
      for (int32_t a = 0; a <= J + 1; ++a) {
        L[m][a] = src.L[m][a];
      }
    }
  }
};

template <int32_t J, typename T> static const JetConst<J, T>& GetJetConst() {
  static const JetConst<J, T> c;
  return c;
}

// (-1)^k (2k-1)!!
static inline double SignedDoubleFactorial(int32_t k) {
  double df = 1;
  for (int32_t i = 3; i <= 2 * k - 1; i += 2) {
    df *= i;
  }
  return (k % 2)? -df : df;
}

// See the outline above.  Inputs are the saddle-point quantities A1, A2, r1,
// r2, e1, e2, Hi, sH, S, C, and their t = 0 counterparts A10, r0, Hi0, sH0;
// w is the signed Temme variable.
// If split is non-null, it is filled with the pieces of the split form used
// by HypergeomUniformApproxTail(): split[0] = the m >= 1 terms of Sigma /
// B0^(2J) ("rest"), split[1] = g, split[2] = g0, where the amplitudes are
// B^(2J) = sH (1 + g) and B0^(2J) = sH0 (1 + g0).
//
// kUnroll: see HU_UNROLL.
template <int32_t J, typename T, int32_t kUnroll = 1> static T JetCorrection(T A1, T A2, T r1, T r2, T e1, T e2, T Hi, T sH, T S, T C, T A10, T r0, T Hi0, T sH0, T w, T* split) {
  typedef typename AccOf<T>::type Acc;
  constexpr int32_t kDeg = 2 * J;
  const JetConst<J, T>& kc = GetJetConst<J, T>();
  // 1. ODE Taylor method: A1, A2, r1, r2, Hi, V to degree kDeg.
  T a1[kDeg + 1];
  T a2[kDeg + 1];
  T q1[kDeg + 1];
  T q2[kDeg + 1];
  T h[kDeg + 1];
  T v[kDeg + 1];
  T p12[kDeg + 1];
  T sa[kDeg + 1];
  a1[0] = A1;
  a2[0] = A2;
  q1[0] = r1;
  q2[0] = r2;
  h[0] = Hi;
  HU_UNROLL
  for (int32_t k = 0; k <= kDeg; ++k) {
    if (k > 0) {
      sa[k] = a1[k] + a2[k];
      Acc s;
      HU_UNROLL
      for (int32_t j = 1; j <= k; ++j) {
        s.Fma(sa[j], h[k - j]);
      }
      h[k] = -(Hi * s.Get());
    }
    p12[k] = Conv<kUnroll>(a1, a2, k);
    v[k] = Conv<kUnroll>(p12, h, k);
    if (k < kDeg) {
      const T ik = kc.inv[k + 1];
      a1[k + 1] = Conv<kUnroll>(q1, v, k) * ik;
      a2[k + 1] = -(Conv<kUnroll>(q2, v, k) * ik);
      const T vk = v[k] * ik;
      q1[k + 1] = -Muld(e1 * vk, 2.0);
      q2[k + 1] = Muld(e2 * vk, 2.0);
    }
  }
  // sH = Hi^{1/2} (Miller, alpha = 1/2).
  T sh[kDeg + 1];
  sh[0] = sH;
  {
    const T iH = T(1) / Hi;
    HU_UNROLL
    for (int32_t k = 1; k <= kDeg; ++k) {
      Acc s;
      HU_UNROLL
      for (int32_t j = 1; j <= k; ++j) {
        s.Fmad(h[j] * sh[k - j], 1.5 * j - k);
      }
      sh[k] = s.Get() * (iH * kc.inv[k]);
    }
  }
  // 2. Row cumulants c[m] (m = 3..kDeg+2) to degree kDeg-(m-2), built from
  //    the monomials Y_a' r^b, Y_a' = A alpha^a'.
  T c[kDeg + 3][kDeg + 1];
  {
    Acc cacc[kDeg + 3][kDeg + 1];
    HU_UNROLL
    for (uint32_t row = 0; row != 2; ++row) {
      const T* aa = row? a2 : a1;
      const T* rr = row? q2 : q1;
      const T ee = row? e2 : e1;
      T al[kDeg + 1];
      HU_UNROLL
      for (int32_t i = 0; i <= kDeg - 2; ++i) {
        al[i] = aa[i] * ee;
      }
      T yy[kDeg + 1];
      T xx[kDeg + 1];
      HU_UNROLL
      for (int32_t i = 0; i <= kDeg; ++i) {
        yy[i] = aa[i];
      }
      HU_UNROLL
      for (int32_t ap = 0; 2 * ap <= kDeg; ++ap) {
        const int32_t dy = kDeg - 2 * ap;  // degree of Y_ap
        if (ap > 0) {
          // yy <- yy * al in place: [tau^k] only reads entries <= k, so
          // descending k never reads an updated entry.
          HU_UNROLL
          for (int32_t k = dy; k >= 0; --k) {
            yy[k] = Conv<kUnroll>(yy, al, k);
          }
        }
        HU_UNROLL
        for (int32_t k = 0; k <= dy; ++k) {
          xx[k] = yy[k];
        }
        HU_UNROLL
        for (int32_t b = 0; b <= dy; ++b) {
          const int32_t m = 2 * ap + 2 + b;
          const int32_t deg = dy - b;
          if (b > 0) {
            // xx <- xx * r, to degree deg (in place, as above)
            HU_UNROLL
            for (int32_t k = deg; k >= 0; --k) {
              xx[k] = Conv<kUnroll>(xx, rr, k);
            }
          }
          if ((m >= 3) && (kc.L[m][ap + 1] != 0)) {
            HU_UNROLL
            for (int32_t k = 0; k <= deg; ++k) {
              cacc[m][k].Fmad(xx[k], kc.L[m][ap + 1]);
            }
          }
        }
      }
    }
    HU_UNROLL
    for (int32_t m = 3; m <= kDeg + 2; ++m) {
      HU_UNROLL
      for (int32_t i = 0; i <= kDeg - (m - 2); ++i) {
        c[m][i] = cacc[m][i].Get();
      }
    }
  }
  // a_j = afac_j c_{j+2} Hi, to degree kDeg-j.
  T aj[kDeg + 1][kDeg + 1];
  HU_UNROLL
  for (int32_t j = 1; j <= kDeg; ++j) {
    HU_UNROLL
    for (int32_t k = 0; k <= kDeg - j; ++k) {
      aj[j][k] = Conv<kUnroll>(c[j + 2], h, k) * kc.afac[j];
    }
  }
  // 3. Amplitude grades G[k] (degree kDeg-2k), as cumulative sums
  //    gs[k] = sum_{k'<=k} G[k'].
  T gs[J + 1][kDeg + 1];
  HU_UNROLL
  for (int32_t i = 0; i <= kDeg; ++i) {
    gs[0][i] = T((i == 0)? 1 : 0);
  }
  {
    T hp[kDeg + 1];  // Hi^k, degree kDeg-2k
    HU_UNROLL
    for (int32_t i = 0; i <= kDeg; ++i) {
      hp[i] = h[i];
    }
    T pp[2 * J + 1][kDeg + 1];
    HU_UNROLL
    for (int32_t k = 1; k <= J; ++k) {
      const int32_t dk = kDeg - 2 * k;
      if (k > 1) {
        // hp <- hp * h in place (see yy above).
        HU_UNROLL
        for (int32_t q = dk; q >= 0; --q) {
          hp[q] = Conv<kUnroll>(hp, h, q);
        }
      }
      const double ap1 = 0.5 - k;  // alpha + 1, alpha = -(2k+1)/2
      HU_UNROLL
      for (int32_t q = 0; q <= dk; ++q) {
        pp[0][q] = T((q == 0)? 1 : 0);
      }
      HU_UNROLL
      for (int32_t nn = 1; nn <= 2 * k; ++nn) {
        HU_UNROLL
        for (int32_t q = 0; q <= dk; ++q) {
          // sum_j cf_j sum_i aj[j][i] pp[nn-j][q-i]; pp[0] = 1, so the
          // j = nn term is cf * aj[nn][q].
          Acc s;
          HU_UNROLL
          for (int32_t j = 1; j < nn; ++j) {
            s.Fmad(Conv<kUnroll>(aj[j], pp[nn - j], q), ap1 * j - nn);
          }
          s.Fmad(aj[nn][q], ap1 * nn - nn);
          pp[nn][q] = s.Get() * kc.inv[nn];
        }
      }
      const double df = SignedDoubleFactorial(k);
      HU_UNROLL
      for (int32_t q = 0; q <= dk; ++q) {
        Acc s;
        s.Add(gs[k - 1][q]);
        s.Fmad(Conv<kUnroll>(hp, pp[2 * k], q), df);
        gs[k][q] = s.Get();
      }
    }
  }
  // B0^(g) at t = 0: c_m/c_2 = sum_a L[m][a] alpha0^(a-1) r0^(m-2a).
  T g0s[J + 1];
  {
    const T al0 = A10 * e1;
    T alpow[J + 2];
    T rpow[kDeg + 3];
    alpow[0] = T(1);
    HU_UNROLL
    for (int32_t a = 1; a <= J + 1; ++a) {
      alpow[a] = alpow[a - 1] * al0;
    }
    rpow[0] = T(1);
    HU_UNROLL
    for (int32_t b = 1; b <= kDeg + 2; ++b) {
      rpow[b] = rpow[b - 1] * r0;
    }
    T a0[kDeg + 1];
    HU_UNROLL
    for (int32_t j = 1; j <= kDeg; ++j) {
      const int32_t m = j + 2;
      Acc s;
      HU_UNROLL
      for (int32_t a = 1; (2 * a <= m) && (a <= J + 1); ++a) {
        if (kc.L[m][a] != 0) {
          s.Fmad(alpow[a - 1] * rpow[m - 2 * a], kc.L[m][a]);
        }
      }
      a0[j] = s.Get() * kc.afac[j];
    }
    g0s[0] = T(1);
    T hk(1);
    T p0[2 * J + 1];
    HU_UNROLL
    for (int32_t k = 1; k <= J; ++k) {
      hk = hk * Hi0;
      const double ap1 = 0.5 - k;
      p0[0] = T(1);
      HU_UNROLL
      for (int32_t nn = 1; nn <= 2 * k; ++nn) {
        Acc s;
        HU_UNROLL
        for (int32_t j = 1; j <= nn; ++j) {
          s.Fmad(a0[j] * p0[nn - j], ap1 * j - nn);
        }
        p0[nn] = s.Get() * kc.inv[nn];
      }
      g0s[k] = g0s[k - 1] + Muld(hk * p0[2 * k], SignedDoubleFactorial(k));
    }
  }
  // 4. Kernel kappa to degree kDeg.
  T kap[kDeg + 1];
  {
    T den[kDeg + 1];
    HU_UNROLL
    for (int32_t i = 0; i <= kDeg; ++i) {
      den[i] = ((i % 2)? C : S) * kc.kc[i];
    }
    const T id = T(1) / den[0];
    kap[0] = -id;
    HU_UNROLL
    for (int32_t k = 1; k <= kDeg; ++k) {
      Acc s;
      HU_UNROLL
      for (int32_t j = 1; j <= k; ++j) {
        s.Fma(den[j], kap[k - j]);
      }
      kap[k] = -(s.Get() * id);
    }
  }
  // 5./6. Temme map and assembly.
  T ww[kDeg + 1];
  HU_UNROLL
  for (int32_t i = 0; i <= kDeg; ++i) {
    ww[i] = v[i] * kc.wc[i];
  }
  const T iv = T(1) / v[0];
  const T isv = sqrt(iv);
  const T iw = T(1) / w;
  const T iw2 = iw * iw;
  T wpow = iw;  // 1/w^(2m+1)
  T p0pow = isv;  // V^{-(2m+1)/2}
  Acc sig;
  Acc rest_acc;
  T b0top(0);
  double dfm = 1;
  HU_UNROLL
  for (int32_t m = 0; m <= J; ++m) {
    const int32_t p = 2 * m;
    const int32_t gk = J - m;  // grade index g/2
    if (m > 0) {
      dfm *= 2 * m - 1;
      wpow = wpow * iw2;
      p0pow = p0pow * iv;
    }
    // B^(g) = sH * gs[gk] and bk = B^(g) * kappa, to degree p.
    T bg[kDeg + 1];
    T bk[kDeg + 1];
    HU_UNROLL
    for (int32_t q = 0; q <= p; ++q) {
      bg[q] = Conv<kUnroll>(sh, gs[gk], q);
    }
    HU_UNROLL
    for (int32_t q = 0; q <= p; ++q) {
      bk[q] = Conv<kUnroll>(bg, kap, q);
    }
    const T b0g = sH0 * g0s[gk];
    if (m == 0) {
      b0top = b0g;
    }
    // W^{-(p+1)/2} to degree p.
    T ph[kDeg + 1];
    ph[0] = p0pow;
    const double ap1 = 0.5 - m;  // alpha + 1, alpha = -(p+1)/2
    HU_UNROLL
    for (int32_t k = 1; k <= p; ++k) {
      Acc s;
      HU_UNROLL
      for (int32_t j = 1; j <= k; ++j) {
        s.Fmad(ww[j] * ph[k - j], ap1 * j - k);
      }
      ph[k] = s.Get() * (iv * kc.inv[k]);
    }
    // R_p = [tau^p] bk * ph + b0g / w^(p+1)
    Acc rr;
    HU_UNROLL
    for (int32_t q = 0; q <= p; ++q) {
      rr.Fma(bk[q], ph[p - q]);
    }
    rr.Fma(b0g, wpow);
    sig.Fmad(rr.Get(), (m % 2)? -dfm : dfm);
    if (m > 0) {
      rest_acc.Fmad(rr.Get(), (m % 2)? -dfm : dfm);
    }
  }
  if (split) {
    split[0] = rest_acc.Get() / b0top;
    split[1] = gs[J][0] + T(-1);
    split[2] = g0s[J] + T(-1);
  }
  return sig.Get() / b0top;
}

}  // namespace hu_internal

using hu_internal::DD;

// mu * phi1(v), where phi1(v) = (1+v)log1p(v) - v; i.e. Loader's bd0(x, mu)
// with x = mu(1+v).  v must be computed from the exact deviation, not as
// x/mu - 1.  For -1/2 <= v <= 1, uses the series in u = v/(2+v):
//   mu * [v*u + 2(1+v) * sum_{j>=1} u^{2j+1}/(2j+1)]
// which has little cancellation, is accurate to ~2^{-104} relative, and
// needs at most ~70 terms.  (ddr_log1pmx() is only accurate to ~2^{-70} |v|
// here, which costs ~10 bits at |w| ~ 10.)  Outside that range the direct
// formula loses at most ~2 bits; the series would need ~1900 terms at
// v = -0.99, and unboundedly many as v -> -1.
static dd_real HuBd0(dd_real mu_ddr, dd_real v_ddr) {
  if ((v_ddr.x[0] > 1.0) || (v_ddr.x[0] < -0.5)) {
    const dd_real onepv_ddr = ddr_addd(v_ddr, 1.0);
    return ddr_mul(mu_ddr, ddr_sub(ddr_mul(onepv_ddr, ddr_log(onepv_ddr)), v_ddr));
  }
  const dd_real u_ddr = ddr_accurate_div(v_ddr, ddr_addd(v_ddr, 2.0));
  const dd_real u2_ddr = ddr_sqr(u_ddr);
  dd_real upow_ddr = u_ddr;
  dd_real sum_ddr = ddr_maked(0.0);
  for (double dj = 3; ; dj += 2) {
    upow_ddr = ddr_mul(upow_ddr, u2_ddr);
    const dd_real term_ddr = ddr_divd(upow_ddr, dj);
    sum_ddr = ddr_add(sum_ddr, term_ddr);
    if (fabs(term_ddr.x[0]) <= fabs(sum_ddr.x[0]) * k2m64 * k2m44) {
      break;
    }
  }
  const dd_real inner_ddr = ddr_add(ddr_mul(v_ddr, u_ddr), ddr_mul_pwr2(ddr_mul(ddr_addd(v_ddr, 1.0), sum_ddr), 2.0));
  return ddr_mul(mu_ddr, inner_ddr);
}

static const dd_real kHuRecipSqrt2Pi = {{0.3989422804014327, -2.49232720227773e-17}};

// Fixed margins.  Every quantity the expansion uses is formed from exact
// integer products (two-prod) plus the exact deviation D, with one rounding
// each; forming cells as K - x, or 1 - n/N, loses up to ~50 bits when a cell
// or n/N's complement is tiny relative to N.
typedef struct HuMarginsStruct {
  double N;  // m11 + m12 + m21 + m22
  double K;  // m11 + m12
  double M;  // m21 + m22
  double n;  // m11 + m21
  dd_real Kn;  // K * n, exact
  dd_real Knc;  // K * (N - n)
  dd_real Mn;  // M * n
  dd_real Mnc;  // M * (N - n)
} HuMargins;

// w^2 / 2 at deviation D.  Each cell deviates from its mean by +/-D/N, so
// v_cell = +/-D / (row total * column total).
static dd_real HuHalfW2(const HuMargins* mp, dd_real d_ddr) {
  const double N = mp->N;
  const dd_real negd_ddr = ddr_negate(d_ddr);
  dd_real e_ddr = HuBd0(ddr_divd(mp->Kn, N), ddr_accurate_div(d_ddr, mp->Kn));
  e_ddr = ddr_add(e_ddr, HuBd0(ddr_divd(mp->Knc, N), ddr_accurate_div(negd_ddr, mp->Knc)));
  e_ddr = ddr_add(e_ddr, HuBd0(ddr_divd(mp->Mn, N), ddr_accurate_div(negd_ddr, mp->Mn)));
  return ddr_add(e_ddr, HuBd0(ddr_divd(mp->Mnc, N), ddr_accurate_div(d_ddr, mp->Mnc)));
}

static inline dd_real HuSignedW(dd_real half_w2_ddr, dd_real d_ddr) {
  const dd_real w_ddr = ddr_sqrt(ddr_mul_pwr2(half_w2_ddr, 2.0));
  return (d_ddr.x[0] < 0)? ddr_negate(w_ddr) : w_ddr;
}

// Order-J correction at deviation D, given w(D).
static dd_real HuCorrection(const HuMargins* mp, dd_real d_ddr, dd_real w_ddr, uint32_t order) {
  const double N = mp->N;
  const double K = mp->K;
  const double M = mp->M;
  const double n = mp->n;
  const double nc = N - n;
  const double N_minus_2n = N - 2 * n;  // exact
  // Shifted cells: a = (Kn + D)/N, b = (K(N-n) - D)/N, c = (Mn - D)/N,
  // d = (M(N-n) + D)/N.
  const dd_real a_ddr = ddr_divd(ddr_add(mp->Kn, d_ddr), N);
  const dd_real b_ddr = ddr_divd(ddr_sub(mp->Knc, d_ddr), N);
  const dd_real c_ddr = ddr_divd(ddr_sub(mp->Mn, d_ddr), N);
  const dd_real d_cell_ddr = ddr_divd(ddr_add(mp->Mnc, d_ddr), N);
  // Tilted variances, A1 = ab/K, A2 = cd/M.
  const DD A1(ddr_divd(ddr_mul(a_ddr, b_ddr), K));
  const DD A2(ddr_divd(ddr_mul(c_ddr, d_cell_ddr), M));
  // r1 = (b - a)/K = (K(N-2n) - 2D)/(NK), r2 = (d - c)/M = (M(N-2n) + 2D)/(NM)
  const dd_real twod_ddr = ddr_mul_pwr2(d_ddr, 2.0);
  const DD r1(ddr_accurate_div(ddr_sub(ddr_mul2d(K, N_minus_2n), twod_ddr), ddr_mul2d(N, K)));
  const DD r2(ddr_accurate_div(ddr_add(ddr_mul2d(M, N_minus_2n), twod_ddr), ddr_mul2d(N, M)));
  const DD e1(ddr_accurate_div(ddr_maked(1.0), ddr_maked(K)));
  const DD e2(ddr_accurate_div(ddr_maked(1.0), ddr_maked(M)));
  const DD Hi = DD(1) / (A1 + A2);
  const DD sH = sqrt(Hi);
  // S = sinh(t/2) = D / (2 sqrt(abcd)), C = cosh(t/2) = (ad + bc)/(2 sqrt(abcd))
  const dd_real ad_ddr = ddr_mul(a_ddr, d_cell_ddr);
  const dd_real bc_ddr = ddr_mul(b_ddr, c_ddr);
  const dd_real two_sqrt_abcd_ddr = ddr_mul_pwr2(ddr_sqrt(ddr_mul(ad_ddr, bc_ddr)), 2.0);
  const DD S(ddr_accurate_div(d_ddr, two_sqrt_abcd_ddr));
  const DD C(ddr_accurate_div(ddr_add(ad_ddr, bc_ddr), two_sqrt_abcd_ddr));
  // Values at t = 0: p(1-p) = n(N-n)/N^2, r0 = 1 - 2p = (N-2n)/N,
  // Hi0 = N/(n(N-n)).
  const dd_real nnc_ddr = ddr_mul2d(n, nc);
  const dd_real pq_ddr = ddr_divd(ddr_divd(nnc_ddr, N), N);
  const DD A10(ddr_muld(pq_ddr, K));
  const DD r0(ddr_divd(ddr_maked(N_minus_2n), N));
  const DD Hi0(ddr_accurate_div(ddr_maked(N), nnc_ddr));
  const DD sH0 = sqrt(Hi0);
  const DD W(w_ddr);
  if (order == 2) {
    return hu_internal::JetCorrection<2, DD>(A1, A2, r1, r2, e1, e2, Hi, sH, S, C, A10, r0, Hi0, sH0, W, nullptr).v;
  }
  if (order == 3) {
    return hu_internal::JetCorrection<3, DD>(A1, A2, r1, r2, e1, e2, Hi, sH, S, C, A10, r0, Hi0, sH0, W, nullptr).v;
  }
  return hu_internal::JetCorrection<4, DD>(A1, A2, r1, r2, e1, e2, Hi, sH, S, C, A10, r0, Hi0, sH0, W, nullptr).v;
}

uint32_t HypergeomUniformOrder(double m11, double m12, double m21, double m22, double* tail_terms_ptr, double* abs_t_ptr, double* vv_ptr, uint32_t* center_ptr) {
  // Cells shifted by the midpoint correction.
  const double aa = m11 + 0.5;
  const double bb = m12 - 0.5;
  const double cc = m21 - 0.5;
  const double dd = m22 + 0.5;
  const double vv = 1.0 / (1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd);
  *vv_ptr = vv;
  if (vv < HYPERGEOM_UNIFORM_J4_MIN_V) {
    return 0;
  }
  const uint32_t order = (vv >= HYPERGEOM_UNIFORM_J2_MIN_V)? 2 : ((vv >= HYPERGEOM_UNIFORM_J3_MIN_V)? 3 : 4);
  const double mxx = aa + bb + cc + dd;
  // D = ad - bc; plain double precision is fine here.
  const double dev = m11 * m22 - m12 * m21 + 0.5 * mxx;
  // Log odds ratio of the shifted table.
  const double tt = log1p(dev / (bb * cc));
  const double abs_t = fabs(tt);
  *abs_t_ptr = abs_t;
  const double tail_terms = 97.0 / (sqrt(tt * tt + 97.0 / vv) + abs_t);
  *tail_terms_ptr = tail_terms;
  // |w| ~ |t| sqrt(V) near the centre; the 1.25 factor is a safety margin.
  const uint32_t near_center = (abs_t * sqrt(vv) < 1.25 * HypergeomUniformWCrit(order));
  *center_ptr = near_center;
  if (tail_terms <= HYPERGEOM_UNIFORM_MIN_TAIL_TERMS) {
    return 0;
  }
  if (near_center && (order == 4)) {
    // No centre scheme for J = 4.
    return 0;
  }
  return order;
}

dd_real HypergeomUniformLnTail(double m11, double m12, double m21, double m22, uint32_t order, uint32_t* is_upper_ptr, uint32_t* center_ptr) {
  HuMargins margins;
  margins.K = m11 + m12;
  margins.M = m21 + m22;
  margins.n = m11 + m21;
  margins.N = margins.K + margins.M;
  const double nc = margins.N - margins.n;
  margins.Kn = ddr_mul2d(margins.K, margins.n);
  margins.Knc = ddr_mul2d(margins.K, nc);
  margins.Mn = ddr_mul2d(margins.M, margins.n);
  margins.Mnc = ddr_mul2d(margins.M, nc);
  // D = m11*m22 - m12*m21 + N/2.  Never form it as ad - bc in floating
  // point (~20 bits lost near the centre).  The two products are exact, and
  // ddr_ieee_sub()'s result is accurate to ~2^{-106} relative whatever the
  // cancellation.  (ddr_sub() also happens to be exact here, since every
  // word is an integer below 2^52, but that argument is fragile, and this is
  // the one subtraction whose relative accuracy everything downstream relies
  // on; it runs once per call, so the IEEE version costs nothing measurable.)
  const dd_real d_ddr = ddr_addd(ddr_ieee_sub(ddr_mul2d(m11, m22), ddr_mul2d(m12, m21)), 0.5 * margins.N);
  const dd_real half_w2_ddr = HuHalfW2(&margins, d_ddr);
  const double w_crit = HypergeomUniformWCrit(order);
  dd_real corr_ddr;
  // w^2 / 2 < w_crit^2 / 2  <=>  |w| < w_crit
  const uint32_t center = (half_w2_ddr.x[0] < 0.5 * w_crit * w_crit);
  if ((!center) || (order == 4)) {
    // (Order 4 has no centre scheme; see hypergeom_uniform.h.)
    corr_ddr = HuCorrection(&margins, d_ddr, HuSignedW(half_w2_ddr, d_ddr), order);
  } else {
    // corr(D) is analytic in D through 0.  Evaluate it at six nodes
    //   D_j = xi_j * w_crit * sqrt(V_mu) * N,  xi = -3, -2, -1, 1, 2, 3,
    // where V_mu = 1/(sum of 1/(cell means)) = KMn(N-n)/N^3, and
    // Lagrange-interpolate.  Only consistency between each node's D_j and
    // w(D_j) matters, so the scale is computed in plain double precision.
    const double N = margins.N;
    const double v_mu = (margins.K * margins.M / N) * (margins.n * nc / N) / N;
    const double scale = w_crit * sqrt(v_mu) * N;
    const dd_real u_ddr = ddr_divd(d_ddr, scale);
    static const double kNodes[6] = {-3, -2, -1, 1, 2, 3};
    corr_ddr = ddr_maked(0.0);
    for (uint32_t j = 0; j != 6; ++j) {
      const dd_real dj_ddr = ddr_mul2d(kNodes[j], scale);  // exact
      const dd_real wj_ddr = HuSignedW(HuHalfW2(&margins, dj_ddr), dj_ddr);
      const dd_real corrj_ddr = HuCorrection(&margins, dj_ddr, wj_ddr, order);
      dd_real basis_numer_ddr = ddr_maked(1.0);
      double basis_denom = 1.0;
      for (uint32_t i = 0; i != 6; ++i) {
        if (i == j) {
          continue;
        }
        basis_numer_ddr = ddr_mul(basis_numer_ddr, ddr_subd(u_ddr, kNodes[i]));
        basis_denom *= kNodes[j] - kNodes[i];  // exact
      }
      corr_ddr = ddr_add(corr_ddr, ddr_mul(corrj_ddr, ddr_divd(basis_numer_ddr, basis_denom)));
    }
  }
  if (center_ptr) {
    *center_ptr = center;
  }
  // lower = Phi(w) + phi(w) corr  (w <= 0)
  //       = e^{-w^2/2} [erfcx(|w|/sqrt(2))/2 + corr/sqrt(2pi)]
  // upper = Phi(-w) - phi(w) corr  (w > 0)
  //       = e^{-w^2/2} [erfcx(|w|/sqrt(2))/2 - corr/sqrt(2pi)]
  // |w|/sqrt(2) = sqrt(w^2/2).  Working in log space keeps far tails from
  // underflowing.
  const uint32_t is_upper = (d_ddr.x[0] > 0);
  *is_upper_ptr = is_upper;
  dd_real corr_term_ddr = ddr_mul(corr_ddr, kHuRecipSqrt2Pi);
  if (is_upper) {
    corr_term_ddr = ddr_negate(corr_term_ddr);
  }
  const dd_real bracket_ddr = ddr_add(ddr_mul_pwr2(erfcx_hp_ddr(ddr_sqrt(half_w2_ddr), half_w2_ddr), 0.5), corr_term_ddr);
  return ddr_sub(ddr_log(bracket_ddr), half_w2_ddr);
}


// ---- Huge-table variant (HypergeomUniformLnTailHuge()) ----
//
// Same algorithm as HypergeomUniformLnTail(), for tables up to N ~ 2^900.
// Differences:
// - Cells and margins are dd values rounded from the caller's exact cells,
//   and D (and N - 2n) come from exact expansion arithmetic.  Only D needs
//   to be exact; everything else tolerates ~2^{-104} relative error.
// - Products of two counts are formed from values scaled by 2^{-e}, so they
//   can't overflow.
// - At the observed D, the shifted cells are taken directly from the exact
//   cells, instead of as (Kn + D)/N etc.: with N this large, a cell can be
//   ~2^850 times smaller than its row or column, and that subtraction would
//   lose everything.  (At the centre-scheme nodes the cells are within a few
//   standard deviations of their means, so the formula is fine there.)

// See HypergeomUniformLnTailHuge().  (2^140)
static const double kHuHugeLeadingOrderMinV = 0x1p140;

typedef struct HuHugeMarginsStruct {
  const HuHugeInput* in;
  double scale;  // 2^{-e}
  double unscale;  // 2^e
  dd_real N_s;
  dd_real Kn_s;
  dd_real Knc_s;
  dd_real Mn_s;
  dd_real Mnc_s;
} HuHugeMargins;

static dd_real HuHugeHalfW2(const HuHugeMargins* mp, dd_real dev_s_ddr) {
  const HuHugeInput* in = mp->in;
  const dd_real negd_ddr = ddr_negate(dev_s_ddr);
  // Cell means: K n / N etc., formed without overflow.
  const dd_real n_over_N_ddr = ddr_accurate_div(in->n, in->N);
  const dd_real nc_over_N_ddr = ddr_accurate_div(in->nc, in->N);
  dd_real e_ddr = HuBd0(ddr_mul(in->K, n_over_N_ddr), ddr_accurate_div(dev_s_ddr, mp->Kn_s));
  e_ddr = ddr_add(e_ddr, HuBd0(ddr_mul(in->K, nc_over_N_ddr), ddr_accurate_div(negd_ddr, mp->Knc_s)));
  e_ddr = ddr_add(e_ddr, HuBd0(ddr_mul(in->M, n_over_N_ddr), ddr_accurate_div(negd_ddr, mp->Mn_s)));
  return ddr_add(e_ddr, HuBd0(ddr_mul(in->M, nc_over_N_ddr), ddr_accurate_div(dev_s_ddr, mp->Mnc_s)));
}

// If use_exact_cells is set, dev_s_ddr must be the observed table's.
static dd_real HuHugeCorrection(const HuHugeMargins* mp, dd_real dev_s_ddr, dd_real w_ddr, uint32_t order, uint32_t use_exact_cells) {
  const HuHugeInput* in = mp->in;
  const double scale = mp->scale;
  const double unscale = mp->unscale;
  // Scaled shifted cells.
  dd_real a_s_ddr;
  dd_real b_s_ddr;
  dd_real c_s_ddr;
  dd_real d_s_ddr;
  if (use_exact_cells) {
    a_s_ddr = ddr_mul_pwr2(in->a, scale);
    b_s_ddr = ddr_mul_pwr2(in->b, scale);
    c_s_ddr = ddr_mul_pwr2(in->c, scale);
    d_s_ddr = ddr_mul_pwr2(in->d, scale);
  } else {
    a_s_ddr = ddr_accurate_div(ddr_add(mp->Kn_s, dev_s_ddr), mp->N_s);
    b_s_ddr = ddr_accurate_div(ddr_sub(mp->Knc_s, dev_s_ddr), mp->N_s);
    c_s_ddr = ddr_accurate_div(ddr_sub(mp->Mn_s, dev_s_ddr), mp->N_s);
    d_s_ddr = ddr_accurate_div(ddr_add(mp->Mnc_s, dev_s_ddr), mp->N_s);
  }
  const dd_real K_s_ddr = ddr_mul_pwr2(in->K, scale);
  const dd_real M_s_ddr = ddr_mul_pwr2(in->M, scale);
  // A1 = ab/K, A2 = cd/M (unscaled).
  const DD A1(ddr_mul_pwr2(ddr_mul(ddr_accurate_div(a_s_ddr, K_s_ddr), b_s_ddr), unscale));
  const DD A2(ddr_mul_pwr2(ddr_mul(ddr_accurate_div(c_s_ddr, M_s_ddr), d_s_ddr), unscale));
  // r1 = (K(N-2n) - 2D)/(NK), r2 = (M(N-2n) + 2D)/(NM)
  const dd_real ncmn_s_ddr = ddr_mul_pwr2(in->nc_minus_n, scale);
  const dd_real twod_s_ddr = ddr_mul_pwr2(dev_s_ddr, 2.0);
  const DD r1(ddr_accurate_div(ddr_sub(ddr_mul(K_s_ddr, ncmn_s_ddr), twod_s_ddr), ddr_mul(mp->N_s, K_s_ddr)));
  const DD r2(ddr_accurate_div(ddr_add(ddr_mul(M_s_ddr, ncmn_s_ddr), twod_s_ddr), ddr_mul(mp->N_s, M_s_ddr)));
  const DD e1(ddr_accurate_div(ddr_maked(1.0), in->K));
  const DD e2(ddr_accurate_div(ddr_maked(1.0), in->M));
  const DD Hi = DD(1) / (A1 + A2);
  const DD sH = sqrt(Hi);
  // S = D / (2 sqrt(abcd)), C = (ad + bc) / (2 sqrt(abcd)); all scaled.
  const dd_real ad_s_ddr = ddr_mul(a_s_ddr, d_s_ddr);
  const dd_real bc_s_ddr = ddr_mul(b_s_ddr, c_s_ddr);
  const dd_real two_sqrt_abcd_s_ddr = ddr_mul_pwr2(ddr_mul(ddr_sqrt(ad_s_ddr), ddr_sqrt(bc_s_ddr)), 2.0);
  const DD S(ddr_accurate_div(dev_s_ddr, two_sqrt_abcd_s_ddr));
  const DD C(ddr_accurate_div(ddr_add(ad_s_ddr, bc_s_ddr), two_sqrt_abcd_s_ddr));
  // p(1-p) = n(N-n)/N^2, r0 = (N-2n)/N, Hi0 = N/(n(N-n)).
  const dd_real n_over_N_ddr = ddr_accurate_div(in->n, in->N);
  const dd_real nc_over_N_ddr = ddr_accurate_div(in->nc, in->N);
  const DD A10(ddr_mul(ddr_mul(n_over_N_ddr, nc_over_N_ddr), in->K));
  const DD r0(ddr_accurate_div(in->nc_minus_n, in->N));
  const DD Hi0(ddr_accurate_div(ddr_accurate_div(in->N, in->n), in->nc));
  const DD sH0 = sqrt(Hi0);
  const DD W(w_ddr);
  if (order == 0) {
    // Leading-order correction (the m = 0 term of JetCorrection(), with the
    // amplitude grades dropped): 1/w - sqrt(Hi/Hi0) / (2 S sqrt(V0)), with
    // V0 = A1 A2 Hi.  Relative truncation error is O(1/V).
    const DD v0 = A1 * (A2 * Hi);  // A1 * A2 can overflow
    return (DD(1) / W + -(sH / (sH0 * Muld(S, 2.0) * sqrt(v0)))).v;
  }
  if (order == 2) {
    return hu_internal::JetCorrection<2, DD>(A1, A2, r1, r2, e1, e2, Hi, sH, S, C, A10, r0, Hi0, sH0, W, nullptr).v;
  }
  if (order == 3) {
    return hu_internal::JetCorrection<3, DD>(A1, A2, r1, r2, e1, e2, Hi, sH, S, C, A10, r0, Hi0, sH0, W, nullptr).v;
  }
  return hu_internal::JetCorrection<4, DD>(A1, A2, r1, r2, e1, e2, Hi, sH, S, C, A10, r0, Hi0, sH0, W, nullptr).v;
}

dd_real HypergeomUniformLnTailHuge(const HuHugeInput* hp, uint32_t order, uint32_t* is_upper_ptr) {
  HuHugeMargins margins;
  margins.in = hp;
  margins.scale = ldexp(1.0, -hp->e);
  margins.unscale = ldexp(1.0, hp->e);
  const double scale = margins.scale;
  margins.N_s = ddr_mul_pwr2(hp->N, scale);
  const dd_real K_s_ddr = ddr_mul_pwr2(hp->K, scale);
  const dd_real M_s_ddr = ddr_mul_pwr2(hp->M, scale);
  const dd_real n_s_ddr = ddr_mul_pwr2(hp->n, scale);
  const dd_real nc_s_ddr = ddr_mul_pwr2(hp->nc, scale);
  margins.Kn_s = ddr_mul(K_s_ddr, n_s_ddr);
  margins.Knc_s = ddr_mul(K_s_ddr, nc_s_ddr);
  margins.Mn_s = ddr_mul(M_s_ddr, n_s_ddr);
  margins.Mnc_s = ddr_mul(M_s_ddr, nc_s_ddr);
  const dd_real dev_s_ddr = hp->dev_s;
  const dd_real half_w2_ddr = HuHugeHalfW2(&margins, dev_s_ddr);
  const double w_crit = HypergeomUniformWCrit(order);
  dd_real corr_ddr;
  const uint32_t center = (half_w2_ddr.x[0] < 0.5 * w_crit * w_crit);
  // The jet recurrences carry powers of V up to ~V^{+-(2J+3)}, which
  // overflow/underflow for V beyond ~2^140 (NaN by 2^450).  There, the
  // higher-order terms are negligible anyway: the leading-order correction
  // is accurate to O(1/V), and near the centre the whole correction is
  // O((1 + |w|) / sqrt(V)) relative to the result.
  const double vv = 1.0 / (1.0 / hp->a.x[0] + 1.0 / hp->b.x[0] + 1.0 / hp->c.x[0] + 1.0 / hp->d.x[0]);
  if (vv >= kHuHugeLeadingOrderMinV) {
    if (half_w2_ddr.x[0] < 0.5) {
      corr_ddr = ddr_maked(0.0);
    } else {
      corr_ddr = HuHugeCorrection(&margins, dev_s_ddr, HuSignedW(half_w2_ddr, dev_s_ddr), 0, 1);
    }
  } else if ((!center) || (order == 4)) {
    corr_ddr = HuHugeCorrection(&margins, dev_s_ddr, HuSignedW(half_w2_ddr, dev_s_ddr), order, 1);
  } else {
    // See HypergeomUniformLnTail().  V_mu = KMn(N-n)/N^3, formed without
    // overflow; the node spacing is scaled by 2^{-2e} like D.
    const double Nd = hp->N.x[0];
    const double v_mu = (hp->K.x[0] / Nd) * hp->M.x[0] * (hp->n.x[0] / Nd) * (hp->nc.x[0] / Nd);
    const double node_scale_s = w_crit * sqrt(v_mu) * (Nd * scale) * scale;
    const dd_real u_ddr = ddr_divd(dev_s_ddr, node_scale_s);
    static const double kNodes[6] = {-3, -2, -1, 1, 2, 3};
    corr_ddr = ddr_maked(0.0);
    for (uint32_t j = 0; j != 6; ++j) {
      const dd_real dj_ddr = ddr_mul2d(kNodes[j], node_scale_s);  // exact
      const dd_real wj_ddr = HuSignedW(HuHugeHalfW2(&margins, dj_ddr), dj_ddr);
      const dd_real corrj_ddr = HuHugeCorrection(&margins, dj_ddr, wj_ddr, order, 0);
      dd_real basis_numer_ddr = ddr_maked(1.0);
      double basis_denom = 1.0;
      for (uint32_t i = 0; i != 6; ++i) {
        if (i == j) {
          continue;
        }
        basis_numer_ddr = ddr_mul(basis_numer_ddr, ddr_subd(u_ddr, kNodes[i]));
        basis_denom *= kNodes[j] - kNodes[i];  // exact
      }
      corr_ddr = ddr_add(corr_ddr, ddr_mul(corrj_ddr, ddr_divd(basis_numer_ddr, basis_denom)));
    }
  }
  const uint32_t is_upper = (dev_s_ddr.x[0] > 0);
  *is_upper_ptr = is_upper;
  dd_real corr_term_ddr = ddr_mul(corr_ddr, kHuRecipSqrt2Pi);
  if (is_upper) {
    corr_term_ddr = ddr_negate(corr_term_ddr);
  }
  const dd_real bracket_ddr = ddr_add(ddr_mul_pwr2(erfcx_hp_ddr(ddr_sqrt(half_w2_ddr), half_w2_ddr), 0.5), corr_term_ddr);
  return ddr_sub(ddr_log(bracket_ddr), half_w2_ddr);
}


// ---- Double-precision variant (HypergeomUniformApproxTail()) ----
//
// Port of the collaborator's PhyperApprox (derivation and measurements
// in hypergeom_paper/dev/notes/approx.md), with the
// generated closed forms replaced by JetCorrection<J, DS>().  Differences
// from the dd algorithm above:
// - Orders 1 and 2, with the accuracy thresholds refitted for ~2^{-54}
//   truncation error.
// - H = w^2/2 is still computed in extended precision (HuaHalfW2()): H
//   carries the conditioning, and a double H would cost ~4 H * 2^{-53}
//   relative error.
// - The m = 0 term is split.  In far tails, the m = 0 part of corr,
//   F0/B0 + 1/w, is a cancellation between two ~1/|w| terms, which caps a
//   double evaluation at ~2^{-51} relative error everywhere.  With exact
//   inputs F0 = -(1+g) sqrt(KM)/D, so
//     F0/B0 + 1/w = 1/w - (1+g)/((1+g0) z),  z = D/L,  L^2 = KMn(N-n)/N,
//   and the mantissa M(y) + sgn corr becomes
//     (M(y) - 1/y) + (1 + (g-g0)/(1+g0))/|z| + sgn rest,  y = |w|,
//   where rest is the m >= 1 part of corr.  (M(y) - 1/y is evaluated in dd.)
// - The centre scheme is used for |w| < 3.5, and interpolates only the
//   smooth part Q = (g0-g)/((1+g0) z) + rest; delta = 1/w - 1/z =
//   -(w^2-z^2)/(z w (z+w)) is computed directly at D, from w^2 - z^2 =
//   sum_c T_c (no cancellation within each cell's T_c).

static const double kHuaWCrit = 3.5;

// Coefficients of S(u) = sum_j u^j / (2 ceil(j/2) + 1), double and dd.
typedef struct HuaSCoeffsStruct {
  double c[80];
  dd_real cd[80];
} HuaSCoeffs;

static HuaSCoeffs MakeHuaSCoeffs() {
  HuaSCoeffs coeffs;
  for (uint32_t j = 0; j != 80; ++j) {
    const double q = 2 * ((j + 1) / 2) + 1;
    coeffs.cd[j] = ddr_accurate_div(ddr_maked(1.0), ddr_maked(q));
    coeffs.c[j] = coeffs.cd[j].x[0];
  }
  return coeffs;
}

static const HuaSCoeffs* GetHuaSCoeffs() {
  // (Thread-safe initialization.)
  static const HuaSCoeffs coeffs = MakeHuaSCoeffs();
  return &coeffs;
}

// Number of Horner steps for S(u) to reach ~2^{-56}, given |u| < 2^{-e}.
static inline int32_t HuaSTerms(double au, int32_t* e_ptr) {
  const int32_t e = -ilogb(au) - 1;  // au < 2^{-e}, e >= 1 since au <= 1/3
  *e_ptr = e;
  const int32_t m = 56 / e + 1;
  return (m > 79)? 79 : m;
}

// S(u) for |u| <= 1/3, with the leading Horner steps (until |u|^j0 <
// 2^{-13}) in dd and the rest in double.
static dd_real HuaSExt(const HuaSCoeffs* scp, dd_real u_ddr) {
  const double au = fabs(u_ddr.x[0]);
  if (au == 0) {
    return ddr_maked(1.0);
  }
  int32_t e;
  const int32_t m = HuaSTerms(au, &e);
  int32_t j0 = 13 / e + 1;
  if (j0 > m) {
    j0 = m;
  }
  double r = scp->c[m];
  for (int32_t j = m - 1; j >= j0; --j) {
    r = r * u_ddr.x[0] + scp->c[j];
  }
  dd_real acc_ddr = ddr_maked(r);
  for (int32_t j = j0 - 1; j >= 0; --j) {
    acc_ddr = ddr_add(ddr_mul(acc_ddr, u_ddr), scp->cd[j]);
  }
  return acc_ddr;
}

// (S(u) - 1)/u in double.
static double HuaRDbl(const HuaSCoeffs* scp, double u) {
  const double au = fabs(u);
  if (au == 0) {
    return scp->c[1];
  }
  int32_t e;
  const int32_t m = HuaSTerms(au, &e);
  double r = scp->c[m];
  for (int32_t j = m - 1; j >= 1; --j) {
    r = r * u + scp->c[j];
  }
  return r;
}

static double HuaSDbl(const HuaSCoeffs* scp, double u) {
  return 1.0 + u * HuaRDbl(scp, u);
}

static const double kHuaSigns[4] = {1.0, -1.0, -1.0, 1.0};

// H = w^2/2 at the exact deviation D, in extended precision.  With X2 = 2D,
// cell products P_c (Kn, K(N-n), Mn, M(N-n)), Q_c = 4 P_c + s_c X2 and u_c
// = s_c X2 / Q_c,
//   H = X2^2/(2N) sum_c S(u_c)/Q_c
// has no cancellation.  Cells with |u_c| > 1/3 (rare) use HuBd0().
static dd_real HuaHalfW2(const HuMargins* mp, dd_real d_ddr) {
  if (d_ddr.x[0] == 0.0) {
    return ddr_maked(0.0);
  }
  const HuaSCoeffs* scp = GetHuaSCoeffs();
  const double N = mp->N;
  const dd_real x2_ddr = ddr_mul_pwr2(d_ddr, 2.0);
  const dd_real prods[4] = {mp->Kn, mp->Knc, mp->Mn, mp->Mnc};
  dd_real g_ddr = ddr_maked(0.0);
  dd_real hl_ddr = ddr_maked(0.0);
  for (uint32_t c = 0; c != 4; ++c) {
    const dd_real sx2_ddr = (kHuaSigns[c] > 0)? x2_ddr : ddr_negate(x2_ddr);
    const dd_real q_ddr = ddr_add(ddr_mul_pwr2(prods[c], 4.0), sx2_ddr);
    // 1/Q to ~2^{-104} with one division: iq1 = fl(1/Q_hi), then one Newton
    // step on the exact residual 1 - Q iq1.  (Two ddr_accurate_div() calls
    // per cell were ~1/3 of HypergeomUniformApproxTail()'s time.)
    const double iq1 = 1.0 / q_ddr.x[0];
    double resid_lo;
    const double resid_hi = qd_two_prod(q_ddr.x[0], iq1, &resid_lo);
    const double resid = ((1.0 - resid_hi) - resid_lo) - q_ddr.x[1] * iq1;
    double iq2;
    const double iq_hi = qd_quick_two_sum(iq1, iq1 * resid, &iq2);
    const dd_real iq_ddr = ddr_make(iq_hi, iq2);
    const dd_real u_ddr = ddr_mul(sx2_ddr, iq_ddr);
    if (fabs(u_ddr.x[0]) <= (1.0 / 3.0)) {
      g_ddr = ddr_add(g_ddr, ddr_mul(HuaSExt(scp, u_ddr), iq_ddr));
    } else {
      const dd_real sd_ddr = (kHuaSigns[c] > 0)? d_ddr : ddr_negate(d_ddr);
      hl_ddr = ddr_add(hl_ddr, HuBd0(ddr_divd(prods[c], N), ddr_accurate_div(sd_ddr, prods[c])));
    }
  }
  return ddr_add(ddr_divd(ddr_mul(ddr_sqr(x2_ddr), g_ddr), 2.0 * N), hl_ddr);
}

// The same in plain double, at a real deviation dh (centre nodes, where only
// consistency between w and dh matters).  pd holds the rounded P_c.
static double HuaHalfW2Dbl(const double* pd, double N, double dh) {
  if (dh == 0.0) {
    return 0.0;
  }
  const HuaSCoeffs* scp = GetHuaSCoeffs();
  const double x2 = 2.0 * dh;
  double g = 0.0;
  double hl = 0.0;
  for (uint32_t c = 0; c != 4; ++c) {
    const double sx2 = kHuaSigns[c] * x2;
    const double iq = 1.0 / (4.0 * pd[c] + sx2);
    const double u = sx2 * iq;
    if (fabs(u) <= (1.0 / 3.0)) {
      g += HuaSDbl(scp, u) * iq;
    } else {
      const double v = sx2 / (2.0 * pd[c]);
      hl += (pd[c] / N) * ((v == -1.0)? 1.0 : ((1.0 + v) * log1p(v) - v));
    }
  }
  return x2 * x2 * g / (2.0 * N) + hl;
}

// w^2 - z^2 = sum_c T_c, T_c = (X2^2/(4N P_c)) u_c (R(u_c)(1 - u_c) - 1),
// in double (only its relative accuracy matters).
static double HuaSumT(const double* pd, double N, double dh) {
  const HuaSCoeffs* scp = GetHuaSCoeffs();
  const double x2 = 2.0 * dh;
  const double c0 = x2 * x2 / (4.0 * N);
  double tsum = 0.0;
  for (uint32_t c = 0; c != 4; ++c) {
    const double sx2 = kHuaSigns[c] * x2;
    const double inv = 1.0 / (pd[c] * (4.0 * pd[c] + sx2));  // 1/(P Q)
    const double u = sx2 * pd[c] * inv;
    if (fabs(u) <= (1.0 / 3.0)) {
      tsum += c0 * sx2 * inv * (HuaRDbl(scp, u) * (1.0 - u) - 1.0);
    } else {
      const double v = sx2 / (2.0 * pd[c]);
      tsum += 2.0 * (pd[c] / N) * ((v == -1.0)? 1.0 : ((1.0 + v) * log1p(v) - v)) - c0 / pd[c];
    }
  }
  return tsum;
}

// Fixed-margin inputs of the double jets.
typedef struct HuaMarginsStruct {
  HuMargins m;
  double pd[4];  // rounded Kn, K(N-n), Mn, M(N-n)
  double k_nm2n;  // rounded K(N-2n)
  double m_nm2n;  // rounded M(N-2n)
  double nk;  // N K
  double nm;  // N M
  double e1;
  double e2;
  double a10;
  double r0;
  double hi0;
  double sh0;
  double l;  // sqrt(KMn(N-n)/N)
} HuaMargins;

// Jet split pieces at shifted cells a..d (r1, r2: their row asymmetries),
// deviation dh and signed w.  Returns rest; sets *g_ptr and *g0_ptr.
static double HuaJetSplit(const HuaMargins* hp, double a, double b, double c, double d, double r1, double r2, double dh, double w, uint32_t order, double* g_ptr, double* g0_ptr) {
  using hu_internal::DS;
  const double A1 = a * b / hp->m.K;
  const double A2 = c * d / hp->m.M;
  const double Hi = 1.0 / (A1 + A2);
  const double ad = a * d;
  const double bc = b * c;
  const double rad2 = 2.0 * sqrt(ad * bc);
  DS split[3];
  const DS w_ds = DS::Make(w);
  if (order == 1) {
    hu_internal::JetCorrection<1, DS, 32>(DS::Make(A1), DS::Make(A2), DS::Make(r1), DS::Make(r2), DS::Make(hp->e1), DS::Make(hp->e2), DS::Make(Hi), DS::Make(sqrt(Hi)), DS::Make(dh / rad2), DS::Make((ad + bc) / rad2), DS::Make(hp->a10), DS::Make(hp->r0), DS::Make(hp->hi0), DS::Make(hp->sh0), w_ds, split);
  } else {
    hu_internal::JetCorrection<2, DS, 32>(DS::Make(A1), DS::Make(A2), DS::Make(r1), DS::Make(r2), DS::Make(hp->e1), DS::Make(hp->e2), DS::Make(Hi), DS::Make(sqrt(Hi)), DS::Make(dh / rad2), DS::Make((ad + bc) / rad2), DS::Make(hp->a10), DS::Make(hp->r0), DS::Make(hp->hi0), DS::Make(hp->sh0), w_ds, split);
  }
  *g_ptr = split[1].v;
  *g0_ptr = split[2].v;
  return split[0].v;
}

// Q = (g0 - g)/((1 + g0) z) + rest at a real node deviation dh != 0, cells
// rounded from the margins (no cancellation near the mean).
static double HuaNodeQ(const HuaMargins* hp, double dh, uint32_t order) {
  const double N = hp->m.N;
  const double n2 = 2.0 * N;
  const double d2 = 2.0 * dh;
  const double a = (2.0 * hp->pd[0] + d2) / n2;
  const double b = (2.0 * hp->pd[1] - d2) / n2;
  const double c = (2.0 * hp->pd[2] - d2) / n2;
  const double d = (2.0 * hp->pd[3] + d2) / n2;
  const double r1 = (hp->k_nm2n - d2) / hp->nk;
  const double r2 = (hp->m_nm2n + d2) / hp->nm;
  const double y = sqrt(2.0 * HuaHalfW2Dbl(hp->pd, N, dh));
  double g;
  double g0;
  const double rest = HuaJetSplit(hp, a, b, c, d, r1, r2, dh, (dh > 0)? y : -y, order, &g, &g0);
  const double z = dh / hp->l;
  return (g0 - g) / ((1.0 + g0) * z) + rest;
}

static const dd_real kHuaSqrt2 = {{1.4142135623730951, -9.667293313452913e-17}};
static const dd_real kHuaSqrtHalfPi = {{1.2533141373155003, -9.164013966042665e-17}};
static const dd_real kHuaLnSqrt2Pi = {{0.9189385332046728, -3.878294158067242e-17}};

uint32_t HypergeomUniformApproxOrder(double m11, double m12, double m21, double m22, double* tail_terms_ptr, double* vv_ptr, uint32_t* center_ptr) {
  // Cells shifted by the midpoint correction.
  const double aa = m11 + 0.5;
  const double bb = m12 - 0.5;
  const double cc = m21 - 0.5;
  const double dd = m22 + 0.5;
  const double vv = 1.0 / (1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd);
  *vv_ptr = vv;
  if (vv < HYPERGEOM_UNIFORM_APPROX_J2_MIN_V) {
    return 0;
  }
  const double mxx = aa + bb + cc + dd;
  const double dev = m11 * m22 - m12 * m21 + 0.5 * mxx;
  const double tt = log1p(dev / (bb * cc));
  const double abs_t = fabs(tt);
  const double tail_terms = 76.2 / (sqrt(tt * tt + 76.2 / vv) + abs_t);
  *tail_terms_ptr = tail_terms;
  const uint32_t order = (vv >= HYPERGEOM_UNIFORM_APPROX_J1_MIN_V)? 1 : 2;
  // |w| ~ |t| sqrt(V); see the centre-scheme branch below.
  if (abs_t * sqrt(vv) >= kHuaWCrit) {
    *center_ptr = 0;
  } else {
    *center_ptr = ((order == 1) || (vv >= 1e6))? 4 : 6;
  }
  return (tail_terms > HYPERGEOM_UNIFORM_APPROX_MIN_TAIL_TERMS)? order : 0;
}

uint32_t HypergeomUniformApproxTail(double m11, double m12, double m21, double m22, uint32_t order, double* ln_scale_hi_ptr, double* ln_scale_lo_ptr, double* mant_ptr) {
  HuaMargins hm;
  HuMargins* mp = &hm.m;
  mp->K = m11 + m12;
  mp->M = m21 + m22;
  mp->n = m11 + m21;
  mp->N = mp->K + mp->M;
  const double N = mp->N;
  const double K = mp->K;
  const double M = mp->M;
  const double n = mp->n;
  const double nc = N - n;
  mp->Kn = ddr_mul2d(K, n);
  mp->Knc = ddr_mul2d(K, nc);
  mp->Mn = ddr_mul2d(M, n);
  mp->Mnc = ddr_mul2d(M, nc);
  // Exact D; see HypergeomUniformLnTail().
  const dd_real d_ddr = ddr_addd(ddr_ieee_sub(ddr_mul2d(m11, m22), ddr_mul2d(m12, m21)), 0.5 * N);
  const dd_real half_w2_ddr = HuaHalfW2(mp, d_ddr);
  hm.pd[0] = mp->Kn.x[0];
  hm.pd[1] = mp->Knc.x[0];
  hm.pd[2] = mp->Mn.x[0];
  hm.pd[3] = mp->Mnc.x[0];
  const double N_minus_2n = N - 2 * n;  // exact
  const dd_real k_nm2n_ddr = ddr_mul2d(K, N_minus_2n);
  const dd_real m_nm2n_ddr = ddr_mul2d(M, N_minus_2n);
  hm.k_nm2n = k_nm2n_ddr.x[0];
  hm.m_nm2n = m_nm2n_ddr.x[0];
  hm.nk = N * K;
  hm.nm = N * M;
  hm.e1 = 1.0 / K;
  hm.e2 = 1.0 / M;
  const double nnc = ddr_mul2d(n, nc).x[0];
  hm.a10 = K * (nnc / (N * N));
  hm.r0 = N_minus_2n / N;
  hm.hi0 = N / nnc;
  hm.sh0 = sqrt(hm.hi0);
  // L^2 = KMn(N-n)/N from exact products.
  const dd_real l_ddr = ddr_sqrt(ddr_divd(ddr_mul(ddr_mul2d(K, M), ddr_mul2d(n, nc)), N));
  hm.l = l_ddr.x[0];

  const uint32_t is_upper = (d_ddr.x[0] > 0);
  const double dh = d_ddr.x[0];
  // y = |w| = sqrt(2H); M(y) = sqrt(pi/2) erfcx(y/sqrt(2)), y/sqrt(2) = sqrt(H).
  const dd_real sqrt_h_ddr = ddr_sqrt(half_w2_ddr);
  const dd_real y_ddr = ddr_mul(sqrt_h_ddr, kHuaSqrt2);
  const double y = y_ddr.x[0];
  double mant;
  if (y >= kHuaWCrit) {
    // The mantissa only needs M(y) to about double precision, so the
    // polynomial erfcx approximation (~1 ULP here, x = y/sqrt(2) >= 2.47;
    // ~7x faster than erfcx_ddr()) is used, plus the first-order correction
    // for sqrt(H)'s low word: erfcx'(x) = 2x erfcx(x) - 2/sqrt(pi).  (On the
    // arb reference sets, this moves the worst J2 error from 2^-51.5 to
    // 2^-51.2.)  erfcx_approx_ddr() depends on fma(), which is a slow
    // software routine without hardware FMA support (e.g. baseline x86-64
    // builds), so erfcx_ddr() is used there instead.
#ifdef USE_FMA
    const double sqrt_h = sqrt_h_ddr.x[0];
    dd_real erfcx_approx = erfcx_approx_ddr(sqrt_h);
    erfcx_approx = ddr_addd(erfcx_approx, sqrt_h_ddr.x[1] * (2.0 * sqrt_h * erfcx_approx.x[0] - 1.1283791670955126));
    const dd_real mills_ddr = ddr_mul(erfcx_approx, kHuaSqrtHalfPi);
#else
    const dd_real mills_ddr = ddr_mul(erfcx_ddr(sqrt_h_ddr), kHuaSqrtHalfPi);
#endif
    // Cells and row asymmetries from exact numerators, one rounding each
    // before the division.
    const dd_real twod_ddr = ddr_mul_pwr2(d_ddr, 2.0);
    const double a = ddr_add(mp->Kn, d_ddr).x[0] / N;
    const double b = ddr_sub(mp->Knc, d_ddr).x[0] / N;
    const double c = ddr_sub(mp->Mn, d_ddr).x[0] / N;
    const double d = ddr_add(mp->Mnc, d_ddr).x[0] / N;
    const double r1 = ddr_sub(k_nm2n_ddr, twod_ddr).x[0] / hm.nk;
    const double r2 = ddr_add(m_nm2n_ddr, twod_ddr).x[0] / hm.nm;
    double g;
    double g0;
    const double rest = HuaJetSplit(&hm, a, b, c, d, r1, r2, dh, is_upper? y : -y, order, &g, &g0);
    // 1/|z| = L/|D|
    const double inv_abs_z = ddr_accurate_div(l_ddr, (dh < 0)? ddr_negate(d_ddr) : d_ddr).x[0];
    const double rem0 = ddr_sub(mills_ddr, ddr_accurate_div(ddr_maked(1.0), y_ddr)).x[0];
    const double gr = (g - g0) / (1.0 + g0);
    mant = rem0 + (inv_abs_z + gr * inv_abs_z) + (is_upper? -rest : rest);
  } else {
    // (erfcx_ddr() here: the polynomial is less accurate near 0, and the
    // node evaluations below dominate the cost anyway.)
    const dd_real mills_ddr = ddr_mul(erfcx_ddr(sqrt_h_ddr), kHuaSqrtHalfPi);
    // Centre scheme: nodes xi * h, h = w_crit sqrt(V_mu) N, V_mu = L^2/N^2.
    const double v_mu = (K / N) * (M / N) * (n / N) * nc;
    const double h = kHuaWCrit * sqrt(v_mu) * N;
    // 4 nodes (xi = +-1, +-2) suffice for J = 1, and for J = 2 when V >= 1e6;
    // otherwise 6.
    const double vv = 1.0 / (1.0 / (m11 + 0.5) + 1.0 / (m12 - 0.5) + 1.0 / (m21 - 0.5) + 1.0 / (m22 + 0.5));
    const int32_t half_nodes = ((order == 1) || (vv >= 1e6))? 2 : 3;
    double qq = 0.0;
    for (int32_t j = -half_nodes; j <= half_nodes; ++j) {
      if (!j) {
        continue;
      }
      double basis = 1.0;
      for (int32_t i = -half_nodes; i <= half_nodes; ++i) {
        if ((!i) || (i == j)) {
          continue;
        }
        basis *= (dh - i * h) / ((j - i) * h);
      }
      qq += HuaNodeQ(&hm, j * h, order) * basis;
    }
    double delta;
    if (dh == 0.0) {
      // delta(0) = (L^3/(6N)) sum_c s_c/P_c^2.
      double s3 = 0.0;
      for (uint32_t c = 0; c != 4; ++c) {
        s3 += kHuaSigns[c] / (hm.pd[c] * hm.pd[c]);
      }
      delta = hm.l * hm.l * hm.l / (6.0 * N) * s3;
    } else {
      const double abs_z = ddr_accurate_div((dh < 0)? ddr_negate(d_ddr) : d_ddr, l_ddr).x[0];
      const double z = is_upper? abs_z : -abs_z;
      const double w = is_upper? y : -y;
      delta = -HuaSumT(hm.pd, N, dh) / (z * w * (z + w));
    }
    const double corr = delta + qq;
    mant = mills_ddr.x[0] + (is_upper? -corr : corr);
  }
  // tail = mant * exp(-H - ln sqrt(2 pi))
  const dd_real ln_scale_ddr = ddr_negate(ddr_add(half_w2_ddr, kHuaLnSqrt2Pi));
  *ln_scale_hi_ptr = ln_scale_ddr.x[0];
  *ln_scale_lo_ptr = ln_scale_ddr.x[1];
  *mant_ptr = mant;
  return is_upper;
}

}  // namespace plink2
