// Independent MPFR reference for the binomial cdf, valid for any n up to (and
// past) 2^900, with a driver that checks exact_tests' Pbinom() and
// PbinomApprox() against it.  See README.md in this directory.
//
// P(X > k) = I_p(a, b) with a = k+1, b = n-k.  Both tails are written as
//   exp(ln prefactor) * integral of exp(psi(s)) ds,
//   psi(s) = (a-1) log1p(s/p) + (b-1) log1p(-s/q),
// and the integral on the side of p away from the integrand's mode is
// evaluated by composite 64-point Gauss-Legendre quadrature at 1400 bits, with
// panels sized so that psi drops by ~6 per panel, out to psi < max(psi) - 270.
// Direct summation is infeasible near the mean once n is large, hence the
// quadrature.  If the integrated side turns out to be the larger one (e.g.
// mode on the boundary, k = 0 and p << 1/n), the other side is integrated
// too, and the larger one is taken as log1p(-smaller).
//
// Modes (first argument):
//   check (default): read "tag k n p" lines on stdin; for each of
//     (lower, upper, log lower, log upper) print
//       <Pbinom> <PbinomApprox> <reference rounded to double>
//       <Pbinom ULP error> <PbinomApprox ULP error>
//     (doubles in %a format; ULP errors are against the unrounded
//     reference).  Summarize with pbinom_huge_n_accuracy.py.
//   sum: cross-check the quadrature against direct MPFR summation (only for
//     cases where that takes <= 2e7 terms per side); prints ln-differences.
//   gl: cross-check 64-point against 48-point Gauss-Legendre.

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <mpfr.h>
#include "include/binom.h"
#include "include/plink2_highprec.h"
using namespace plink2;

static const int PREC = 1400;
static int g_np = 64;
static int g_npanel = 0;
static mpfr_t gl_x[128], gl_w[128];

static int g_gl_init = 0;

static void InitGL(int np) {
  if (g_gl_init) {
    for (int i = 0; i < g_gl_init; ++i) {
      mpfr_clear(gl_x[i]);
      mpfr_clear(gl_w[i]);
    }
  }
  g_gl_init = np;
  // Newton on P_np.
  mpfr_t x, p0, p1, p2, dp, tmp;
  mpfr_inits2(PREC, x, p0, p1, p2, dp, tmp, (mpfr_ptr)0);
  for (int i = 0; i < np; ++i) {
    mpfr_init2(gl_x[i], PREC);
    mpfr_init2(gl_w[i], PREC);
    mpfr_set_d(x, cos(M_PI * (i + 0.75) / (np + 0.5)), MPFR_RNDN);
    for (int it = 0; it < 100; ++it) {
      mpfr_set_ui(p0, 1, MPFR_RNDN);
      mpfr_set(p1, x, MPFR_RNDN);
      for (int j = 2; j <= np; ++j) {
        // p2 = ((2j-1) x p1 - (j-1) p0)/j
        mpfr_mul(p2, x, p1, MPFR_RNDN);
        mpfr_mul_ui(p2, p2, 2 * j - 1, MPFR_RNDN);
        mpfr_mul_ui(tmp, p0, j - 1, MPFR_RNDN);
        mpfr_sub(p2, p2, tmp, MPFR_RNDN);
        mpfr_div_ui(p2, p2, j, MPFR_RNDN);
        mpfr_set(p0, p1, MPFR_RNDN);
        mpfr_set(p1, p2, MPFR_RNDN);
      }
      // dp = np (x p1 - p0)/(x^2-1)
      mpfr_mul(dp, x, p1, MPFR_RNDN);
      mpfr_sub(dp, dp, p0, MPFR_RNDN);
      mpfr_mul_ui(dp, dp, np, MPFR_RNDN);
      mpfr_sqr(tmp, x, MPFR_RNDN);
      mpfr_sub_ui(tmp, tmp, 1, MPFR_RNDN);
      mpfr_div(dp, dp, tmp, MPFR_RNDN);
      mpfr_div(tmp, p1, dp, MPFR_RNDN);
      mpfr_sub(x, x, tmp, MPFR_RNDN);
      if (mpfr_zero_p(tmp) || (mpfr_get_exp(tmp) < -PREC + 8)) {
        if (it > 3) break;
      }
    }
    mpfr_set(gl_x[i], x, MPFR_RNDN);
    // w = 2/((1-x^2) dp^2)
    mpfr_sqr(tmp, x, MPFR_RNDN);
    mpfr_ui_sub(tmp, 1, tmp, MPFR_RNDN);
    mpfr_mul(tmp, tmp, dp, MPFR_RNDN);
    mpfr_mul(tmp, tmp, dp, MPFR_RNDN);
    mpfr_ui_div(gl_w[i], 2, tmp, MPFR_RNDN);
  }
  mpfr_clears(x, p0, p1, p2, dp, tmp, (mpfr_ptr)0);
}

// psi(s) = am1 log1p(s/p) + bm1 log1p(-s/q)
static void Psi(mpfr_t out, const mpfr_t s, const mpfr_t am1, const mpfr_t bm1, const mpfr_t p, const mpfr_t q, mpfr_t t1, mpfr_t t2) {
  mpfr_div(t1, s, p, MPFR_RNDN);
  mpfr_log1p(t1, t1, MPFR_RNDN);
  mpfr_mul(t1, t1, am1, MPFR_RNDN);
  mpfr_div(t2, s, q, MPFR_RNDN);
  mpfr_neg(t2, t2, MPFR_RNDN);
  mpfr_log1p(t2, t2, MPFR_RNDN);
  mpfr_mul(t2, t2, bm1, MPFR_RNDN);
  mpfr_add(out, t1, t2, MPFR_RNDN);
}

static int IntegrateSide(int lower_side, mpfr_t J, const mpfr_t am1, const mpfr_t bm1, const mpfr_t p, const mpfr_t q) {
  mpfr_t s, sn, t1, t2, h, c, node, val, lnpref, tmp, dir, psi_p, psi_pp, step, lim, maxpsi;
  mpfr_inits2(PREC, s, sn, t1, t2, h, c, node, val, lnpref, tmp, dir, psi_p, psi_pp, step, lim, maxpsi, (mpfr_ptr)0);
  if (lower_side) {
    mpfr_set_si(dir, -1, MPFR_RNDN);
    mpfr_neg(lim, p, MPFR_RNDN);  // s >= -p
  } else {
    mpfr_set_si(dir, 1, MPFR_RNDN);
    mpfr_set(lim, q, MPFR_RNDN);  // s <= q
  }
  mpfr_set_zero(maxpsi, 1);
  mpfr_set_zero(s, 1);
  mpfr_set_zero(J, 1);
  int last = 0;
  int npanel = 0;
  while (!last) {
    // derivatives at t = p + s: psi' = am1/t - bm1/(1-t); psi'' = -am1/t^2 - bm1/(1-t)^2
    mpfr_add(t1, p, s, MPFR_RNDN);       // t
    mpfr_sub(t2, q, s, MPFR_RNDN);       // 1 - t
    mpfr_div(psi_p, am1, t1, MPFR_RNDN);
    mpfr_div(tmp, bm1, t2, MPFR_RNDN);
    mpfr_sub(psi_p, psi_p, tmp, MPFR_RNDN);
    mpfr_abs(psi_p, psi_p, MPFR_RNDN);
    mpfr_sqr(t1, t1, MPFR_RNDN);
    mpfr_div(psi_pp, am1, t1, MPFR_RNDN);
    mpfr_sqr(t2, t2, MPFR_RNDN);
    mpfr_div(tmp, bm1, t2, MPFR_RNDN);
    mpfr_add(psi_pp, psi_pp, tmp, MPFR_RNDN);
    // step = (-|psi'| + sqrt(psi'^2 + 2*D*psi''))/psi'' with D = 6, or D/|psi'| if psi'' == 0
    const double D = 6.0;
    if (mpfr_zero_p(psi_pp)) {
      if (mpfr_zero_p(psi_p)) {
        mpfr_set_ui(step, 2, MPFR_RNDN);
      } else {
        mpfr_d_div(step, D, psi_p, MPFR_RNDN);
      }
    } else {
      mpfr_sqr(tmp, psi_p, MPFR_RNDN);
      mpfr_mul_d(t1, psi_pp, 2 * D, MPFR_RNDN);
      mpfr_add(tmp, tmp, t1, MPFR_RNDN);
      mpfr_sqrt(tmp, tmp, MPFR_RNDN);
      // numerically stable form: 2D/(|psi'| + sqrt(...))
      mpfr_add(tmp, tmp, psi_p, MPFR_RNDN);
      mpfr_d_div(step, 2 * D, tmp, MPFR_RNDN);
    }
    mpfr_mul(step, step, dir, MPFR_RNDN);
    mpfr_add(sn, s, step, MPFR_RNDN);
    if (lower_side? (mpfr_cmp(sn, lim) <= 0) : (mpfr_cmp(sn, lim) >= 0)) {
      mpfr_set(sn, lim, MPFR_RNDN);
      last = 1;
    }
    // panel [s, sn]: c = (s+sn)/2, h = (sn-s)/2
    mpfr_add(c, s, sn, MPFR_RNDN); mpfr_div_2ui(c, c, 1, MPFR_RNDN);
    mpfr_sub(h, sn, s, MPFR_RNDN); mpfr_div_2ui(h, h, 1, MPFR_RNDN);
    mpfr_set_zero(lnpref, 1);
    for (int i = 0; i < g_np; ++i) {
      mpfr_mul(node, h, gl_x[i], MPFR_RNDN);
      mpfr_add(node, node, c, MPFR_RNDN);
      Psi(val, node, am1, bm1, p, q, t1, t2);
      mpfr_exp(val, val, MPFR_RNDN);
      mpfr_mul(val, val, gl_w[i], MPFR_RNDN);
      mpfr_add(lnpref, lnpref, val, MPFR_RNDN);
    }
    mpfr_abs(h, h, MPFR_RNDN);
    mpfr_mul(lnpref, lnpref, h, MPFR_RNDN);
    mpfr_add(J, J, lnpref, MPFR_RNDN);
    mpfr_set(s, sn, MPFR_RNDN);
    ++npanel;
    if (!last) {
      Psi(val, s, am1, bm1, p, q, t1, t2);
      if (mpfr_cmp(val, maxpsi) > 0) mpfr_set(maxpsi, val, MPFR_RNDN);
      mpfr_sub_ui(tmp, maxpsi, 270, MPFR_RNDN);
      if (mpfr_cmp(val, tmp) < 0) break;
    }
    if (npanel > 100000) { fprintf(stderr, "too many panels\n"); exit(1); }
  }
  mpfr_clears(s, sn, t1, t2, h, c, node, val, lnpref, tmp, dir, psi_p, psi_pp, step, lim, maxpsi, (mpfr_ptr)0);
  return npanel;
}

static void LnPrefactor(mpfr_t out, const mpfr_t J, const mpfr_t a, const mpfr_t b, const mpfr_t am1, const mpfr_t bm1, const mpfr_t p, const mpfr_t q) {
  mpfr_t tmp, t1;
  mpfr_inits2(PREC, tmp, t1, (mpfr_ptr)0);
  mpfr_log(out, J, MPFR_RNDN);
  mpfr_log(tmp, p, MPFR_RNDN); mpfr_mul(tmp, tmp, am1, MPFR_RNDN); mpfr_add(out, out, tmp, MPFR_RNDN);
  mpfr_log(tmp, q, MPFR_RNDN); mpfr_mul(tmp, tmp, bm1, MPFR_RNDN); mpfr_add(out, out, tmp, MPFR_RNDN);
  mpfr_add(t1, a, b, MPFR_RNDN);
  mpfr_lngamma(tmp, t1, MPFR_RNDN); mpfr_add(out, out, tmp, MPFR_RNDN);
  mpfr_lngamma(tmp, a, MPFR_RNDN); mpfr_sub(out, out, tmp, MPFR_RNDN);
  mpfr_lngamma(tmp, b, MPFR_RNDN); mpfr_sub(out, out, tmp, MPFR_RNDN);
  mpfr_clears(tmp, t1, (mpfr_ptr)0);
}

// Returns ln(upper tail) in lnU, ln(lower tail) in lnL.
static void RefTails(double k, double n, double pd, mpfr_t lnU, mpfr_t lnL) {
  mpfr_t a, b, am1, bm1, p, q, s, sn, t1, t2, J, h, c, node, val, lnpref, tmp, dir, psi_p, psi_pp, step, lim;
  mpfr_inits2(PREC, a, b, am1, bm1, p, q, s, sn, t1, t2, J, h, c, node, val, lnpref, tmp, dir, psi_p, psi_pp, step, lim, (mpfr_ptr)0);
  mpfr_set_d(a, k, MPFR_RNDN); mpfr_add_ui(a, a, 1, MPFR_RNDN);
  mpfr_set_d(b, n, MPFR_RNDN); mpfr_sub_d(b, b, k, MPFR_RNDN);
  mpfr_sub_ui(am1, a, 1, MPFR_RNDN);
  mpfr_sub_ui(bm1, b, 1, MPFR_RNDN);
  mpfr_set_d(p, pd, MPFR_RNDN);
  mpfr_ui_sub(q, 1, p, MPFR_RNDN);
  // Integrand mode t* = am1/(am1+bm1); integrate [0,p] if p <= t*, else [p,1].
  // (If am1+bm1 == 0, n == 1: integrand constant; either works.)
  mpfr_add(tmp, am1, bm1, MPFR_RNDN);
  int lower_side;  // 1: integrate s in [-p, 0] -> upper binomial tail
  if (mpfr_zero_p(tmp)) {
    lower_side = 1;
  } else {
    // p <= am1/(am1+bm1)  <=>  p*(am1+bm1) <= am1
    mpfr_mul(tmp, tmp, p, MPFR_RNDN);
    lower_side = (mpfr_cmp(tmp, am1) <= 0);
  }
  int npanel = IntegrateSide(lower_side, J, am1, bm1, p, q);
  LnPrefactor(lnpref, J, a, b, am1, bm1, p, q);
  if (mpfr_cmp_d(lnpref, -0.6931471805599453) > 0) {
    // integrated side >= ~1/2: other side directly too
    npanel += IntegrateSide(!lower_side, J, am1, bm1, p, q);
    LnPrefactor(tmp, J, a, b, am1, bm1, p, q);
    if (mpfr_cmp_d(tmp, -1.3862943611198906) < 0) {
      // other side < 1/4: big side = log1p(-small) avoids truncation floor
      mpfr_exp(lnpref, tmp, MPFR_RNDN); mpfr_neg(lnpref, lnpref, MPFR_RNDN); mpfr_log1p(lnpref, lnpref, MPFR_RNDN);
    }
  } else {
    mpfr_exp(tmp, lnpref, MPFR_RNDN); mpfr_neg(tmp, tmp, MPFR_RNDN); mpfr_log1p(tmp, tmp, MPFR_RNDN);
  }
  if (lower_side) { mpfr_set(lnU, lnpref, MPFR_RNDN); mpfr_set(lnL, tmp, MPFR_RNDN); }
  else { mpfr_set(lnL, lnpref, MPFR_RNDN); mpfr_set(lnU, tmp, MPFR_RNDN); }
  g_npanel = npanel;
  mpfr_clears(a, b, am1, bm1, p, q, s, sn, t1, t2, J, h, c, node, val, lnpref, tmp, dir, psi_p, psi_pp, step, lim, (mpfr_ptr)0);
}

// Direct summation reference (only for modest tails): returns ln(upper), ln(lower).
static int RefSum(double k, double n, double pd, mpfr_t lnU, mpfr_t lnL, long maxterms) {
  // sum pmf from k+1 upward and from k downward, each until term < 2^-300 relative,
  // relative to pmf(k).
  mpfr_t p, q, r, lik, su, sl, tmp, lnpmf;
  mpfr_inits2(PREC, p, q, r, lik, su, sl, tmp, lnpmf, (mpfr_ptr)0);
  mpfr_set_d(p, pd, MPFR_RNDN); mpfr_ui_sub(q, 1, p, MPFR_RNDN);
  // ln pmf(k)
  mpfr_set_d(tmp, n + 1, MPFR_RNDN); mpfr_lngamma(lnpmf, tmp, MPFR_RNDN);
  mpfr_set_d(tmp, k + 1, MPFR_RNDN); mpfr_lngamma(tmp, tmp, MPFR_RNDN); mpfr_sub(lnpmf, lnpmf, tmp, MPFR_RNDN);
  mpfr_set_d(tmp, n - k + 1, MPFR_RNDN); mpfr_lngamma(tmp, tmp, MPFR_RNDN); mpfr_sub(lnpmf, lnpmf, tmp, MPFR_RNDN);
  mpfr_log(tmp, p, MPFR_RNDN); mpfr_mul_d(tmp, tmp, k, MPFR_RNDN); mpfr_add(lnpmf, lnpmf, tmp, MPFR_RNDN);
  mpfr_log(tmp, q, MPFR_RNDN); mpfr_mul_d(tmp, tmp, n - k, MPFR_RNDN); mpfr_add(lnpmf, lnpmf, tmp, MPFR_RNDN);
  int ok = 1;
  mpfr_set_ui(lik, 1, MPFR_RNDN); mpfr_set_ui(sl, 1, MPFR_RNDN);
  long cnt = 0;
  for (double j = k; j > 0; j -= 1) {
    // pmf(j-1)/pmf(j) = j q / ((n-j+1) p)
    mpfr_mul_d(lik, lik, j, MPFR_RNDN); mpfr_mul(lik, lik, q, MPFR_RNDN);
    mpfr_div_d(lik, lik, n - j + 1, MPFR_RNDN); mpfr_div(lik, lik, p, MPFR_RNDN);
    mpfr_add(sl, sl, lik, MPFR_RNDN);
    if (mpfr_get_exp(lik) < mpfr_get_exp(sl) - 320) break;
    if (++cnt > maxterms) { ok = 0; break; }
  }
  mpfr_set_ui(lik, 1, MPFR_RNDN); mpfr_set_zero(su, 1);
  cnt = 0;
  for (double j = k + 1; j <= n; j += 1) {
    // pmf(j)/pmf(j-1) = (n-j+1) p / (j q)
    mpfr_mul_d(lik, lik, n - j + 1, MPFR_RNDN); mpfr_mul(lik, lik, p, MPFR_RNDN);
    mpfr_div_d(lik, lik, j, MPFR_RNDN); mpfr_div(lik, lik, q, MPFR_RNDN);
    mpfr_add(su, su, lik, MPFR_RNDN);
    if (mpfr_get_exp(lik) < mpfr_get_exp(su) - 320 && !mpfr_zero_p(su)) break;
    if (++cnt > maxterms) { ok = 0; break; }
  }
  mpfr_log(tmp, sl, MPFR_RNDN); mpfr_add(lnL, lnpmf, tmp, MPFR_RNDN);
  if (mpfr_zero_p(su)) mpfr_set_inf(lnU, -1);
  else { mpfr_log(tmp, su, MPFR_RNDN); mpfr_add(lnU, lnpmf, tmp, MPFR_RNDN); }
  mpfr_clears(p, q, r, lik, su, sl, tmp, lnpmf, (mpfr_ptr)0);
  return ok;
}

// ULP error of got vs exact value v (mpfr).  ulp taken from the double nearest v.
static double UlpErr(double got, const mpfr_t v, mpfr_t tmp) {
  double vd = mpfr_get_d(v, MPFR_RNDN);
  if (mpfr_inf_p(v)) return (got == vd)? 0.0 : INFINITY;
  if (vd == 0.0) return (got == 0.0)? 0.0 : INFINITY;
  int e; frexp(vd, &e);
  double ulp = ldexp(1.0, e - 53);
  if (fabs(vd) < 2.2250738585072014e-308) ulp = ldexp(1.0, -1074);
  mpfr_set_d(tmp, got, MPFR_RNDN);
  mpfr_sub(tmp, tmp, v, MPFR_RNDN);
  return fabs(mpfr_get_d(tmp, MPFR_RNDN)) / ulp;
}

int main(int argc, char** argv) {
  char mode = 'q';
  if (argc > 1) {
    if (!strcmp(argv[1], "sum")) {
      mode = 'x';
    } else if (!strcmp(argv[1], "gl")) {
      mode = 'g';
    } else if (strcmp(argv[1], "check")) {
      fprintf(stderr, "Usage: %s [check | sum | gl] < cases\n", argv[0]);
      return 1;
    }
  }
  mpfr_set_emin(mpfr_get_emin_min()); mpfr_set_emax(mpfr_get_emax_max());
  InitGL(g_np);
  mpfr_t lnU, lnL, lnU2, lnL2, v, tmp;
  mpfr_inits2(PREC, lnU, lnL, lnU2, lnL2, v, tmp, (mpfr_ptr)0);
  double k, n, p;
  char tag[256];
  while (scanf("%255s %lf %lf %lf", tag, &k, &n, &p) == 4) {
    RefTails(k, n, p, lnU, lnL);
    if (mode == 'x') {
      if (!RefSum(k, n, p, lnU2, lnL2, 20000000)) { printf("%s skip\n", tag); fflush(stdout); continue; }
      mpfr_sub(tmp, lnU, lnU2, MPFR_RNDN); double dU = mpfr_get_d(tmp, MPFR_RNDN);
      mpfr_sub(tmp, lnL, lnL2, MPFR_RNDN); double dL = mpfr_get_d(tmp, MPFR_RNDN);
      printf("%s k=%.17g n=%.17g p=%.17g dlnU=%.3e dlnL=%.3e panels=%d\n", tag, k, n, p, dU, dL, g_npanel);
      fflush(stdout);
      continue;
    }
    if (mode == 'g') {
      int np0 = g_np; g_np = 48; InitGL(48);
      RefTails(k, n, p, lnU2, lnL2);
      g_np = np0; InitGL(np0);
      mpfr_sub(tmp, lnU, lnU2, MPFR_RNDN); double dU = mpfr_get_d(tmp, MPFR_RNDN);
      mpfr_sub(tmp, lnL, lnL2, MPFR_RNDN); double dL = mpfr_get_d(tmp, MPFR_RNDN);
      printf("%s dlnU=%.3e dlnL=%.3e\n", tag, dU, dL);
      fflush(stdout);
      continue;
    }
    td_real p_tdr = tdr_make1(p);
    // columns: tag k n p | for (complement, logp) in (0,0),(1,0),(0,1),(1,1):
    //   exact approx ref exact_ulp_err approx_ulp_err
    printf("%s %.17g %.17g %.17g", tag, k, n, p);
    for (int logp = 0; logp < 2; ++logp) {
      for (int comp = 0; comp < 2; ++comp) {
        mpfr_t* lnv = comp? &lnU : &lnL;
        if (logp) mpfr_set(v, *lnv, MPFR_RNDN);
        else mpfr_exp(v, *lnv, MPFR_RNDN);
        double vd = mpfr_get_d(v, MPFR_RNDN);
        double g1 = Pbinom(k, n, p_tdr, comp, logp);
        double g2 = PbinomApprox(k, n, p_tdr, comp, 0, logp);
        // (Subnormal references are handled by the summary script.)
        printf(" %a %a %a %.4g %.4g", g1, g2, vd, UlpErr(g1, v, tmp), UlpErr(g2, v, tmp));
      }
    }
    printf("\n");
    fflush(stdout);
  }
  return 0;
}
