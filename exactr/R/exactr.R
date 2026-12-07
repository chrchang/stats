is.boolean <- function(x) {
  is.logical(x) && length(x) == 1 && !is.na(x)
}

#' Binomial distribution cdf
#'
#' Cumulative distribution function for binomial distribution with parameters
#' `size` and `prob`.
#'
#' @param q vector of success counts.
#' @param size number of trials (zero or more).
#' @param prob probability of success on each trial.
#' @param lower.tail logical; if TRUE, probabilities are P\[X <= x\],
#'   otherwise, P\[X > x\].
#' @param log.p logical; if TRUE, probabilities p are given as log(p).
#' @param approx logical; if FALSE (the default), aim for bit-exact results,
#'   otherwise use a faster algorithm (which is still more accurate than R
#'   4.6.1 pbinom() and scipy 1.18 stats.binom.cdf()).
#'
#' @details Based on the BFRAC and BASYM components of Boost's TOMS 708
#' implementation, and the QD high-precision library.
#'
#' @return cdf(q).
#'
#' @references DiDonato AR, Morris AH (1992) Algorithm 708: Significant digit
#'   computation of the incomplete beta function ratios.  ACM Transactions on
#'   Mathematical Software (TOMS), 18.
#'
#' @references Hida Y, Li XS, Bailey DH (2001) Algorithms for quad-double
#'   precision floating point arithmetic.  Proceedings of the 15th IEEE
#'   Symposium on Computer Arithmetic.
#'
#' @keywords internal
pbinom <- function(q, size, prob=0.5, lower.tail=TRUE, log.p=FALSE, approx=FALSE) {
  if (!is.numeric(q)) {
    stop("'q' must be a numeric vector")
  }
  if (!is.numeric(size)) {
    stop("'size' must be a numeric vector")
  }
  if (!is.numeric(prob)) {
    stop("'prob' must be a numeric vector")
  }
  if (!is.boolean(lower.tail)) {
    stop("'lower.tail' must be a single boolean value")
  }
  if (!is.boolean(log.p)) {
    stop("'log.p' must be a single boolean value")
  }
  if (!is.boolean(approx)) {
    stop("'approx' must be a single boolean value")
  }
  result <- pbinom_cpp(q, size, prob, lower.tail, log.p, FALSE, approx, 1.0)
  return(result)
}

#' Binomial distribution ppf
#'
#' Probability point function for binomial distribution with parameters
#' `size` and `prob`.
#'
#' @param p vector of probabilities to find quantiles for.
#' @param size number of trials (zero or more).
#' @param prob probability of success on each trial.
#' @param lower.tail logical; if TRUE, probabilities are P\[X <= x\],
#'   otherwise, P\[X > x\].
#' @param log.p logical; if TRUE, probabilities p are given as log(p).
#'
#' @details Starts with CLT-based initial guess, follows with Newton iteration
#' to find a close-enough pmf value before evaluating cdf.
#'
#' @return ppf(p).
#'
#' @keywords internal
qbinom <- function(p, size, prob=0.5, lower.tail=TRUE, log.p=FALSE) {
  if (!is.numeric(p)) {
    stop("'p' must be a numeric vector")
  }
  if (!is.numeric(size)) {
    stop("'size' must be a numeric vector")
  }
  if (!is.numeric(prob)) {
    stop("'prob' must be a numeric vector")
  }
  if (!is.boolean(lower.tail)) {
    stop("'lower.tail' must be a single boolean value")
  }
  if (!is.boolean(log.p)) {
    stop("'log.p' must be a single boolean value")
  }
  result <- qbinom_cpp(p, size, prob, lower.tail, log.p)
  return(result)
}

#' Exact Binomial Test
#'
#' Performs an exact test of a simple null hypothesis about the probability of
#' success in a Bernoulli experiment.
#'
#' @param x number of successes, or a vector of length 2 giving the number of
#'   successes and failures, respectively.
#' @param n number of trials; ignored if `x` has length 2.
#' @param p hypothesized probability of success; or numerator if p.denom
#'   specified.
#' @param alternative indicates the alternative hypothesis and must be one of
#'   "`two.sided`", "`greater`", or "`less`".  You can specify just the initial
#'   letter.
#' @param conf.level confidence level for the returned confidence interval.
#' @param midp logical; if TRUE, midp-value is returned in place of p-value.
#' @param log.p logical; if TRUE, log.p.value is calculated and returned.
#'   (p.value is still returned.)  log.p.value remains accurate when p.value
#'   underflows to zero.
#' @param p.denom optional denominator of hypothesized success probability.
#'
#' @details Confidence intervals are obtained by a procedure first given in
#'   Clopper and Pearson (1934).  This guarantees that the confidence level is
#'   at least `conf.level`, but in general does not give the shortest-length
#'   confidence intervals.
#'
#'   For the two-sided test, outcome probabilities are only considered to be
#'   tied if they agree to ~40 significant digits.  This behavior allows the
#'   test to remain highly accurate for very large cases.  However, it comes
#'   with a drawback: in small textbook cases where `p` is an exact fraction
#'   subject to rounding error (e.g. 1/3) and ties are not improbable, it is no
#'   longer sufficient to specify `p`=1/3, because that incurs too much
#'   rounding error.  For reliable tie recognition in that scenario, represent
#'   the fraction exactly by specifying e.g. `p`=1 and `p.denom`=3.
#'
#' @return A list with class "`htest`" containing the following components:
#'   \item{statistic}{the number of successes.}
#'   \item{parameter}{the number of trials.}
#'   \item{p.value}{the p- or midp-value of the test.}
#'   \item{log.p.value}{the log-p- or log-midp-value of the test.  Only present if argument `log.p = TRUE`.}
#'   \item{conf.int}{a confidence interval for the probability of success.}
#'   \item{estimate}{the estimated probability of success.}
#'   \item{null.value}{the probability of success under the null, `p`.}
#'   \item{alternative}{a character string describing the alternative hypothesis.}
#'   \item{method}{the character string "`Exact binomial test`" or "`Exact binomial test (midp)`".}
#'   \item{data.name}{a character string giving the names of the data.}
#'
#' @references Clopper CJ, Pearson ES (1934) The use of confidence or fiducial
#'   limits illustrated in the case of the binomial.  Biometrika, 26.
#'   \doi{10.2307/2331986}.
#'
#' @examples
#' ## Conover (1971), p. 97f.
#' ## Under (the assumption of) simple Mendelian inheritance, a cross
#' ##  between plants of two particular genotypes produces progeny 1/4 of
#' ##  which are "dwarf" and 3/4 of which are "giant", respectively.
#' ##  In an experiment to determine if this assumption is reasonable, a
#' ##  cross results in progeny having 243 dwarf and 682 giant plants.
#' ##  If "giant" is taken as success, the null hypothesis is that p =
#' ##  3/4 and the alternative that p != 3/4.
#' binom.test(c(682, 243), p = 3/4)
#' binom.test(c(682, 243), p = 3, p.denom = 4)
#' binom.test(682, 682 + 243, p = 3/4)
#' ## Large case where R 4.6 binom.test has less than 4 digits of accuracy.
#' binom.test(10079999, 21000000, p = 0.48)
#'
#' @export
binom.test <- function(x, n, p=0.5,
                       alternative=c("two.sided", "less", "greater"),
                       conf.level=0.95, midp=FALSE, log.p=FALSE, p.denom=1) {
  ## This closely follows the GPL-2.0-or-later binom.test.R from R 4.6.0, since
  ## it is designed to be a drop-in replacement.
  ##
  ## If p.denom is judged to be an inadequate solution to the small-case
  ## tie-recognition problem, an alternative is to define e.g. snap.max=1e6 and
  ## snap.eps=1e-14, and snap p to "exactly" (up to the internal ~48 digit
  ## td_real precision) Fraction.limit_denominator(snap.max) when that
  ## corresponds to relative error <= snap.eps.  This would be friendlier to
  ## some students, but I don't like it because it distorts results in a
  ## nonobvious way across the board.
  DNAME <- deparse1(substitute(x))
  xr <- round(x)

  if (any(is.na(x) | (x < 0)) || max(abs(x-xr)) > 1e-7) {
    stop("'x' must be nonnegative and integer")
  }
  x <- xr
  if (length(x) == 2L) {
    ## x gives successes and failures
    n <- sum(x)
    x <- x[1L]
  } else if (length(x) == 1L) {
    ## x gives successes, n gives trials
    nr <- round(n)
    if ((length(n) > 1L) || is.na(n) || (n < 1) || abs(n-nr) > 1e-7 || (x > nr)) {
      stop("'n' must be a positive intever >= 'x'")
    }
    DNAME <- paste(DNAME, "and", deparse1(substitute(n)))
    n <- nr
  } else {
    stop("incorrect length of 'x'")
  }

  if (length(p) > 1L || is.na(p) || length(p.denom) > 1L || is.na(p.denom) || p.denom == 0 || sign(p) == -sign(p.denom) || abs(p) > abs(p.denom)) {
    stop("'p'/'p.denom' must be a single number between 0 and 1")
  }

  alternative <- match.arg(alternative)

  if (!((length(conf.level) == 1L) && is.finite(conf.level) &&
        (conf.level > 0) && (conf.level < 1))) {
    stop("'conf.level' must be a single number between 0 and 1")
  }

  if (!is.boolean(midp)) {
    stop("'midp' must be a single boolean value")
  }

  P_OR_LNPVAL <- switch(alternative,
                        less = pbinom_cpp(x, n, p, TRUE, log.p, midp, TRUE, p.denom),
                        ## P[X >= x] = P[X > x-1], but with midp we want
                        ## P[X > x] + 0.5 * P[X = x].
                        greater = pbinom_cpp(if (midp) x else x - 1, n, p, FALSE, log.p, midp, TRUE, p.denom),
                        two.sided = binom_2sided_pval(x, n, p, midp, log.p, p.denom))

  p.L <- function(x, alpha) {
    if (x == 0) {  # No solution
      0
    } else {
      # todo: check if this is also worth reimplementing within the package
      qbeta(alpha, x, n - x + 1)
    }
  }
  p.U <- function(x, alpha) {
    if (x == n) {
      1
    } else {
      qbeta(1 - alpha, x + 1, n - x)
    }
  }
  CINT <- switch(alternative,
                 less = c(0, p.U(x, 1 - conf.level)),
                 greater = c(p.L(x, 1 - conf.level), 1),
                 two.sided = {
                   alpha <- (1 - conf.level) / 2
                   c(p.L(x, alpha), p.U(x, alpha))
                 })
  attr(CINT, "conf.level") <- conf.level

  ESTIMATE <- x / n

  names(x) <- "number of successes"
  names(n) <- "number of trials"
  names(ESTIMATE) <-
  names(p) <- "probability of success"

  METHOD <- "Exact binomial test"
  if (midp) {
    METHOD <- paste(METHOD, "(midp)")
  }

  if (log.p) {
    structure(list(statistic = x,
                   parameter = n,
                   p.value = exp(P_OR_LNPVAL),
                   log.p.value = P_OR_LNPVAL,
                   conf.int = CINT,
                   estimate = ESTIMATE,
                   null.value = p,
                   alternative = alternative,
                   method = METHOD,
                   data.name = DNAME),
              class = "htest")
  } else {
    structure(list(statistic = x,
                   parameter = n,
                   p.value = P_OR_LNPVAL,
                   conf.int = CINT,
                   estimate = ESTIMATE,
                   null.value = p,
                   alternative = alternative,
                   method = METHOD,
                   data.name = DNAME),
              class = "htest")
  }
}

#' Poisson distribution cdf
#'
#' Cumulative distribution function for Poisson distribution with parameter
#' `lambda`.
#'
#' @param q vector of event counts.
#' @param lambda vector of (non-negative) means.
#' @param lower.tail logical; if TRUE, probabilities are P\[X <= x\],
#'   otherwise, P\[X > x\].
#' @param log.p logical; if TRUE, probabilities p are given as log(p).
#' @param approx logical; if FALSE (the default), aim for bit-exact results,
#'   otherwise use a faster algorithm (which is still more accurate than R
#'   4.6.1 ppois() and scipy 1.18 stats.poisson.cdf()).
#'
#' @details Probabilities are computed as (Loader's-algorithm log-pmf) times
#'   (relative-likelihood tail sum), where the tail sum is evaluated by direct
#'   summation, a continued fraction, or Temme's uniform asymptotic expansion,
#'   depending on the region.  When `approx=FALSE`, these are evaluated with
#'   double-double arithmetic, and relative error should be <1 ULP (usually
#'   <0.5 ULP); otherwise, relative error is usually within a few ULPs.
#'
#' @return cdf(q).
#'
#' @keywords internal
ppois <- function(q, lambda, lower.tail=TRUE, log.p=FALSE, approx=FALSE) {
  if (!is.numeric(q)) {
    stop("'q' must be a numeric vector")
  }
  if (!is.numeric(lambda)) {
    stop("'lambda' must be a numeric vector")
  }
  if (!is.boolean(lower.tail)) {
    stop("'lower.tail' must be a single boolean value")
  }
  if (!is.boolean(log.p)) {
    stop("'log.p' must be a single boolean value")
  }
  if (!is.boolean(approx)) {
    stop("'approx' must be a single boolean value")
  }
  result <- ppois_cpp(q, lambda, lower.tail, log.p, FALSE, approx)
  return(result)
}

#' Exact Poisson tests
#'
#' Performs an exact test of a simple null hypothesis about the rate parameter
#' in Poisson distribution, or for the ratio between two rate parameters.
#'
#' @param x number of events.  A vector of length one or two.
#' @param T time base for event count.  A vector of length one or two.
#' @param r hypothesized rate or rate ratio.
#' @param alternative indicates the alternative hypothesis and must be one of
#'   "`two.sided`", "`greater`", or "`less`".  You can specify just the initial
#'   letter.
#' @param conf.level confidence level for the returned confidence interval.
#' @param midp logical; if TRUE, midp-value is returned in place of p-value.
#' @param log.p logical; if TRUE, log.p.value is calculated and returned.
#'   (p.value is still returned.)  log.p.value remains accurate when p.value
#'   underflows to zero.
#'
#' @details Confidence intervals are computed similarly to those of
#'   [binom.test()] in the one-sample case, and using [binom.test()] in the
#'   two-sample case.
#'
#'   In the one-sample case, the expected count is `(r * T)`; this product is
#'   evaluated exactly (rather than rounded to a double-precision number)
#'   before computing the p-value.  The two-sided p-value is the sum of
#'   probabilities of all counts no more likely than `x`; like [binom.test()],
#'   it is computed in time independent of `(r * T)` (instead of time
#'   proportional to it), and probabilities are only considered to be tied if
#'   they agree to ~40 significant digits (rather than within a relative
#'   tolerance of 1e-7).  `(r * T)` must be less than 2^50 in the two-sided
#'   case.
#'
#'   As with `p` in [binom.test()], this means that ties are not recognized
#'   when `(r * T)` is intended to be an integer but is subject to rounding
#'   error; e.g. `T = 3, r = 1/3` yields an expected count slightly less than
#'   1, so `x = 0` is treated as the unique mode.  For reliable tie recognition
#'   in that scenario, specify `T` and `r` such that their product is exact
#'   (e.g. `T = 1, r = 1`).
#'
#'   In the two-sample case, the test is reduced to a binomial test via
#'   conditioning on the total count; this calls [binom.test()] with
#'   `p = r * T[1]` and `p.denom = r * T[1] + T[2]`.
#'
#' @return A list with class "`htest`" containing the following components:
#'   \item{statistic}{the number of events (in the first sample if there are two.)}
#'   \item{parameter}{the corresponding expected count.}
#'   \item{p.value}{the p- or midp-value of the test.}
#'   \item{log.p.value}{the log-p- or log-midp-value of the test.  Only present if argument `log.p = TRUE`.}
#'   \item{conf.int}{a confidence interval for the rate or rate ratio.}
#'   \item{estimate}{the estimated rate or rate ratio.}
#'   \item{null.value}{the rate or rate ratio under the null, `r`.}
#'   \item{alternative}{a character string describing the alternative hypothesis.}
#'   \item{method}{the character string "`Exact Poisson test`" or "`Comparison of Poisson rates`" as appropriate, with " (midp)" appended when `midp = TRUE`.}
#'   \item{data.name}{a character string giving the names of the data.}
#'
#' @examples
#' ### These are paraphrased from data sets in the ISwR package
#'
#' ## SMR, Welsh Nickel workers
#' poisson.test(137, 24.19893)
#'
#' ## eba1977, compare Fredericia to other three cities for ages 55-59
#' poisson.test(c(11, 6 + 8 + 7), c(800, 1083 + 1050 + 878))
#'
#' ## Large case where R 4.6 poisson.test is very slow
#' poisson.test(1000123456, r = 1e9)
#'
#' @export
poisson.test <- function(x, T=1, r=1,
                         alternative=c("two.sided", "less", "greater"),
                         conf.level=0.95, midp=FALSE, log.p=FALSE) {
  ## This closely follows the GPL-2.0-or-later poisson.test.R from R 4.6.0,
  ## since it is designed to be a drop-in replacement.
  DNAME <- deparse1(substitute(x))
  DNAME <- paste(DNAME, "time base:", deparse1(substitute(T)))
  if ((l <- length(x)) != length(T)) {
    if (length(T) == 1L) {
      T <- rep(T, l)
    } else {
      stop("'x' and 'T' have incompatible length")
    }
  }
  xr <- round(x)

  if (any(!is.finite(x) | (x < 0)) || max(abs(x-xr)) > 1e-7) {
    stop("'x' must be finite, nonnegative, and integer")
  }
  x <- xr

  if (any(is.na(T) | (T < 0))) {
    stop("'T' must be nonnegative")
  }

  if ((k <- length(x)) < 1L) {
    stop("not enough data")
  }
  if (k > 2L) {
    stop("the case k > 2 is unimplemented")
  }
  if (!missing(r) && (length(r) > 1 || is.na(r) || r < 0)) {
    stop("'r' must be a single positive number")
  }
  alternative <- match.arg(alternative)

  if (!((length(conf.level) == 1L) && is.finite(conf.level) &&
        (conf.level > 0) && (conf.level < 1))) {
    stop("'conf.level' must be a single number between 0 and 1")
  }

  if (!is.boolean(midp)) {
    stop("'midp' must be a single boolean value")
  }
  if (!is.boolean(log.p)) {
    stop("'log.p' must be a single boolean value")
  }

  if (k == 2) {
    RVAL <- binom.test(x, sum(x), r * T[1L],
                       alternative=alternative, conf.level=conf.level,
                       midp=midp, log.p=log.p, p.denom=r * T[1L] + T[2L])

    RVAL$data.name <- DNAME
    RVAL$statistic <- c(count1 = x[1L])
    RVAL$parameter <- c("expected count1" = sum(x) * r * T[1L]/sum(T * c(1, r)))
    RVAL$estimate <- c("rate ratio" = (x[1L]/T[1L])/(x[2L]/T[2L]))
    pp <- RVAL$conf.int
    RVAL$conf.int <- pp/(1 - pp)*T[2L]/T[1L]
    names(r) <- "rate ratio"
    RVAL$null.value <- r

    RVAL$method <- "Comparison of Poisson rates"
    if (midp) {
      RVAL$method <- paste(RVAL$method, "(midp)")
    }
    return(RVAL)
  }

  P_OR_LNPVAL <- switch(alternative,
                        less = poisson_1sided_pval(x, T, r, FALSE, midp, log.p),
                        greater = poisson_1sided_pval(x, T, r, TRUE, midp, log.p),
                        two.sided = poisson_2sided_pval(x, T, r, midp, log.p))

  p.L <- function(x, alpha) {
    if (x == 0) {  # No solution
      0
    } else {
      qgamma(alpha, x)
    }
  }
  p.U <- function(x, alpha) {
    qgamma(1 - alpha, x + 1)
  }
  CINT <- switch(alternative,
                 less = c(0, p.U(x, 1 - conf.level)),
                 greater = c(p.L(x, 1 - conf.level), Inf),
                 two.sided = {
                   alpha <- (1 - conf.level) / 2
                   c(p.L(x, alpha), p.U(x, alpha))
                 }) / T
  attr(CINT, "conf.level") <- conf.level

  ESTIMATE <- x / T

  names(T) <- "time base"
  names(x) <- "number of events"
  names(ESTIMATE) <-
  names(r) <- "event rate"

  METHOD <- "Exact Poisson test"
  if (midp) {
    METHOD <- paste(METHOD, "(midp)")
  }

  RVAL <- list(statistic = x,
               parameter = T,
               p.value = if (log.p) exp(P_OR_LNPVAL) else P_OR_LNPVAL)
  if (log.p) {
    RVAL$log.p.value <- P_OR_LNPVAL
  }
  structure(c(RVAL,
              list(conf.int = CINT,
                   estimate = ESTIMATE,
                   null.value = r,
                   alternative = alternative,
                   method = METHOD,
                   data.name = DNAME)),
            class = "htest")
}

#' Hypergeometric distribution cdf
#'
#' Cumulative distribution function for hypergeometric distribution with
#' parameters `m`, `n`, and `k`.
#'
#' @param q vector which can be interpreted as numbers of white balls drawn
#'   without replacement from an urn which contains both black and white balls.
#' @param m the number of white balls in the urn.
#' @param n the number of black balls in the urn; m+n can be as large as
#'   2^900.
#' @param k the number of balls drawn from the urn, must be in \[0, m+n\].
#' @param lower.tail logical; if TRUE, probabilities are P\[X <= x\],
#'   otherwise, P\[X > x\].
#' @param log.p logical; if TRUE, probabilities p are given as log(p).
#' @param approx logical; if FALSE (the default), aim for bit-exact results,
#'   otherwise use a faster algorithm (which is still more accurate than R
#'   4.6.1 phyper() and scipy 1.18 stats.hypergeom.cdf()).  Has no effect
#'   when m+n >= 2^52.
#'
#' @details Based on the QD high-precision library.
#'
#' @return cdf(q).
#'
#' @references Hida Y, Li XS, Bailey DH (2001) Algorithms for quad-double
#'   precision floating point arithmetic.  Proceedings of the 15th IEEE
#'   Symposium on Computer Arithmetic.
#'
#' @keywords internal
phyper <- function(q, m, n, k, lower.tail=TRUE, log.p=FALSE, approx=FALSE) {
  if (!is.numeric(q)) {
    stop("'q' must be a numeric vector")
  }
  if (!is.numeric(m)) {
    stop("'m' must be a numeric vector")
  }
  if (!is.numeric(n)) {
    stop("'n' must be a numeric vector")
  }
  if (!is.numeric(k)) {
    stop("'k' must be a numeric vector")
  }
  if (!is.boolean(lower.tail)) {
    stop("'lower.tail' must be a single boolean value")
  }
  if (!is.boolean(log.p)) {
    stop("'log.p' must be a single boolean value")
  }
  if (!is.boolean(approx)) {
    stop("'approx' must be a single boolean value")
  }
  result <- phyper_cpp(q, m, n, k, lower.tail, log.p, FALSE, approx)
  return(result)
}

#' Hypergeometric distribution ppf
#'
#' Probability point function for hypergeometric distribution with parameters
#' `m`, `n`, and `k`.
#'
#' @param p vector of probabilities to find quantiles for.
#' @param m the number of white balls in the urn.
#' @param n the number of black balls in the urn.
#' @param k the number of balls drawn from the urn, must be in \[0, m+n\].
#'   m+n must be less than 2^52.
#' @param lower.tail logical; if TRUE, probabilities are P\[X <= x\],
#'   otherwise, P\[X > x\].
#' @param log.p logical; if TRUE, probabilities p are given as log(p).
#'
#' @details Returns the smallest x with P\[X <= x\] >= p (or, if
#'   `lower.tail = FALSE`, P\[X > x\] <= p), comparing against p with
#'   enough precision that the result is exact up to a half-ulp adjustment of
#'   p (so that `qhyper(phyper(x, ...), ...)` returns x).  Large cases use a
#'   uniform asymptotic expansion, so the cost is a few microseconds to tens of
#'   microseconds regardless of m+n; stats::qhyper() takes O(k) time, and in R
#'   4.7.0-devel can be off by more than 1 when m+n is large (e.g. by 24 at
#'   m+n ~ 2^35), and loses all upper-tail precision for p < 2^-53.
#'
#' @return ppf(p).
#'
#' @examples
#' qhyper(0.5, 2^29, 2^29, 3e8)
#' qhyper(1e-20, 500, 500, 300, lower.tail = FALSE)
#'
#' @export
qhyper <- function(p, m, n, k, lower.tail=TRUE, log.p=FALSE) {
  if (!is.numeric(p)) {
    stop("'p' must be a numeric vector")
  }
  if (!is.numeric(m)) {
    stop("'m' must be a numeric vector")
  }
  if (!is.numeric(n)) {
    stop("'n' must be a numeric vector")
  }
  if (!is.numeric(k)) {
    stop("'k' must be a numeric vector")
  }
  if (!is.boolean(lower.tail)) {
    stop("'lower.tail' must be a single boolean value")
  }
  if (!is.boolean(log.p)) {
    stop("'log.p' must be a single boolean value")
  }
  result <- qhyper_cpp(p, m, n, k, lower.tail, log.p)
  return(result)
}

#' Fisher's Exact Test for Count Data
#'
#' Performs Fisher's exact test for testing the null of independence of rows
#' and columns in a contingency table with fixed marginals.
#'
#' @param x either a two-dimensional contingency table in matrix form, or a
#'   factor object.
#' @param y a factor object; ignored if `x` is a matrix.
#' @param workspace a number specifying the size of the workspace used in the
#'   network algorithm, in units of 4 bytes.  Only used for non-simulated
#'   p-values on tables larger than 2x3 (see 'Details').  For `FEXACT`, this
#'   also increases the internal stack size which allows larger problems to
#'   be solved, sometimes needing hours.  In such cases,
#'   `simulate.p.values = TRUE` may be more reasonable.  The default of
#'   67108864 (256 MiB) is much larger than `stats::fisher.test()`'s default of
#'   200000, which is too small for many moderately-sized tables.  (`FEXACT`
#'   allocates the entire workspace on each call, which costs roughly a
#'   millisecond.)  For the network algorithm used for most other tables,
#'   `max(4 * workspace, 256 * 2^20)` bytes (256 MiB with the default) is the
#'   memory limit (`Inf` for no limit); see 'Details'.  Removing the limit, or
#'   setting it above the free physical memory, is dangerous: on a hard table
#'   the network algorithm can consume several GB within seconds (well before
#'   a typical `time.limit`, and often before you would notice and interrupt
#'   it) until the system runs out of memory, which can make the machine
#'   unresponsive, crash it, or get R or other processes killed.
#' @param hybrid a logical.  Only used for tables handled by `FEXACT`, in
#'   which cases it indicates whether the exact probabilities (default) or a
#'   hybrid approximation thereof should be computed.
#' @param hybridPars a numeric vector of length 3, by default describing
#'   "Cochran's conditions" for the validity of the chi-squared approximation,
#'   see 'Details'.
#' @param control a list with named components for low-level algorithm control.
#'   At present the only one used is "`mult`", a positive integer >= 2 with
#'   default 30 used only for tables handled by `FEXACT`.  This says how many
#'   times as much space should be allocated to paths as to keys: see file
#'   '`fexact.c`' in the base R stats source code.
#' @param or the hypothesized odds ratio; or numerator if or.denom specified.
#'   Only used in the 2x2 case.
#' @param alternative indicates the alternative hypothesis and must be one of
#'   "`two.sided`", "`greater`" or "`less`".  You can specify just the initial
#'   letter.  Only used in the 2x2 case.
#' @param pval.only logical indicating if only the p-value (and, in the 2x2
#'   case, the null odds ratio) should be returned.  In the 2x2 case, this
#'   skips the conditional MLE odds ratio computation.  Matches the R 4.7
#'   stats::fisher.test() option of the same name.
#' @param conf.int logical indicating if a confidence interval for the odds
#'   ratio in a 2x2 table should be computed (and returned).  Defaults to
#'   `!pval.only`; may not be TRUE if `pval.only` is TRUE.
#' @param conf.level confidence level for the returned confidence interval.
#'   Only used in the 2x2 case and if `conf.int = TRUE`.
#' @param simulate.p.value a logical indicating whether to compute p-values by
#'   Monte Carlo simulation, in larger-than-2x3 tables.
#' @param B an integer specifying the number of replicates used in the Monte
#'   Carlo test when `simulate.p.value` is true.
#' @param midp logical; if TRUE, midp-value is returned in place of p-value.
#'   Not yet supported for tables forwarded to `FEXACT` (see 'Details').
#' @param log.p logical; if TRUE, log.p.value is calculated and returned.
#'   (p.value is still returned.)  log.p.value usually remains accurate when
#'   p.value underflows to zero; a warning is printed when that is not the
#'   case.
#' @param or.denom optional denominator of hypothesized odds ratio.
#' @param time.limit maximum running time in seconds (default 3600) for
#'   2xk and 3xk tables larger than 2x3; if the exact computation takes
#'   longer, it is abandoned and an error is signalled.  `Inf` removes the
#'   limit.  See 'Details'.
#'
#' @details If `x` is a matrix, it is taken as a two-dimensional contingency
#'   table, and hence its entries should be nonnegative integers.  Otherwise,
#'   both `x` and `y` must be vectors or factors of the same length.
#'   Incomplete cases are removed, vectors are coerced into factor objects, and
#'   the contingency table is computed from these.
#'
#'   For `or=1` two-sided tests on 2x2, 2xk, kx2, 3xk, and kx3 tables,
#'   computations are based on the algorithm described in Chang et al. (2015)
#'   and extensions of it.  For larger 2xk and 3xk tables, these are combined
#'   with two ideas from the network algorithm of Mehta and Patel (1983):
#'   merging all partial tables which leave the same subproblem behind (via a
#'   meet-in-the-middle split of the columns, which works well with large
#'   counts), and reusing the results of subproblems whose fixed cells have
#'   the same probability (which works well with small counts).  Unlike
#'   `FEXACT`, which merges partial tables whose probabilities are within a
#'   relative tolerance of about 1e-7, only exactly-equal probabilities are
#'   merged, so the p-value is computed to nearly full double precision.
#'   (When `simulate.p.value = TRUE`, all tables larger than 2x3 are instead
#'   handled by the base R code.)  For other tests on 2x2 tables, p-values are
#'   obtained directly using the (central or non-central) hypergeometric
#'   distribution.
#'
#'   Tables with at least 4 rows and 4 columns (but at most 8 nonempty rows or
#'   at most 8 nonempty columns) are handled by the network algorithm described
#'   below for 3xk tables, with the same exact tie handling, `midp` support,
#'   and accuracy.  If its memory limit (see `workspace`) would be exceeded, or
#'   the table is larger, the computation is forwarded to
#'   `stats::fisher.test()`, which is based on a C version of the FORTRAN
#'   subroutine `FEXACT` which implements the network developed by Mehta and
#'   Patel (1983, 1986) and improved by Clarkson, Fan and Joe (1993).  The
#'   FORTRAN code can be obtained from <https://netlib.org/toms/643>.  Note the
#'   latter fails (with an error message) when the entries of the table are too
#'   large.  (It transposes the table if necessary so it has no more rows than
#'   columns.  One constraint is that the product of the row marginals be less
#'   than (2^31 - 1).)
#'
#'   For 2x2 tables, the null of conditional independence is equivalent to the
#'   hypothesis that the odds ratio equals one.  'Exact' inference can be based
#"   on observing that in general, given all marginal totals fixed, the first
#'   element of the contingency table has a non-central hypergeometric
#'   distribution with non-centrality parameter given by the odds ratio
#'   (Fisher, 1935).  The alternative for a one-sided test is based on the odds
#'   ratio, so `alternative = greater` is a test of the odds ratio being bigger
#'   than `or`.  Two-sided tests are based on the probabilities of the tables,
#'   and take as "more extreme" all tables with probabilities less than or
#'   equal to that of the observed table, the p-value being the sum of such
#'   probabilities.
#'
#'   For tables handled by `FEXACT` and `hybrid = TRUE`, asymptotic chi-squared
#'   probabilities are only used of the 'Cochran conditions' (or modified
#'   version thereof) specified by
#'   `hybridPars = c(expect = 5, percent = 80, Emin = 1)` are satisfied, that
#'   is if no cell has expected counts less than 1 (`= Emin`) and more than 80%
#'   (`= percent`) of the cells have expected counts at least 5 (`= expect`),
#'   otherwise the exact calculation is used.  A corresponding `if()` decision
#'   is made for all sub-tables considered.
#'
#'   For tables handled by `FEXACT`, internal tables can be too large for the
#'   exact test in which case an error is signalled.  Apart from increasing
#'   `workspace` sufficiently, which then may lead to very long running times,
#'   using `simulate.p.value = TRUE` may then often be sufficient and hence
#'   advisable.
#'
#'   3xk tables (unless the observed table is close to the mode), and 2xk
#'   tables with at least 8 nonempty columns and small counts (total at most
#'   288, and at most 25 times the number of columns), are first handled by a network
#'   algorithm, which merges partial tables leaving the same subproblem and
#'   bounds each subproblem's most and least probable completions; it is
#'   usually much faster than the alternative on these tables.  Its main
#'   workspace (its past-value lists, node records, hash tables, sort buffers,
#'   and log-factorial tables) is limited to `max(4 * workspace, 256 * 2^20)`
#'   bytes, leaving room for the fallback below within roughly the same total;
#'   small allocations are not counted, so memory use can exceed the limit
#'   slightly (by up to ~5% in tests).  With many columns and moderate counts,
#'   a larger `workspace` can help a lot (e.g. many 2x10-2x32 tables with
#'   totals ~200-300 need a limit of 256-512 MiB, and then take under a second
#'   instead of many seconds to minutes).  When the limit would be exceeded, the
#'   computation falls back to the search described below.
#'
#'   The search (used for other 2xk and 3xk tables, and as the fallback) is
#'   not subject to the `workspace` limit.  Their memory use grows with the difficulty of the
#'   problem: it is usually well under 50 MB, and internal caps bound it to
#'   roughly 250 MB for tables with up to ~20 columns (growing slowly with
#'   more columns), which is only approached by problems taking many seconds
#'   (e.g. a 3x5 table with total 450 and p ~= 0.02 took ~15 seconds and
#'   ~180 MB before the network algorithm was added).  Running time grows
#'   quickly with the number of columns and the table total, especially when
#'   the p-value is extremely small; in the latter case, note that p-values
#'   below ~1e-323 are computed much more quickly when `log.p = FALSE`, since
#'   they're just reported as zero.
#'
#'   Running time is hard to predict in advance for these tables (it can
#'   vary by orders of magnitude between tables of similar shape and total),
#'   so instead of refusing hopeless problems up front, the computation is
#'   abandoned with an error once it has run for `time.limit` seconds (one
#'   hour by default); `simulate.p.value = TRUE` is then usually the best
#'   option.  These computations can also be interrupted in the usual way
#'   (e.g. with Ctrl-C).  `time.limit` does not apply to tables handled by
#'   `FEXACT`.
#'
#'   Simulation is done conditional on the row and column marginals, and works
#'   only if the marginals are strictly positive.  (A C translation of the
#'   algorithm of Patefield (1981) is used.)  Note that the default number of
#'   replicates (`B = 2000`) implies a minimum p-value of about 0.0005
#'   (1/(`B`+1)).
#'
#' @return A list with class "`htest`" containing the following components:
#'   \item{p.value}{the p- or midp-value of the test.}
#'   \item{log.p.value}{the log-p- or log-midp-value of the test.  Only present if argument `log.p = TRUE`.}
#'   \item{conf.int}{a confidence interval for the odds ratio.  Only present in the 2x2 case and if argument `conf.int = TRUE`.}
#'   \item{estimate}{an estimate of the odds ratio.  Note that the _conditional_ Maximum Likelihood Estimate (MLE) rather than the unconditional MLE (the sample odds ratio) is used.  Only present in the 2x2 case, and if argument `pval.only = FALSE`.}
#'   \item{null.value}{the odds ratio under the null, `or`.  Only present in the 2x2 case.}
#'   \item{alternative}{a character string describing the alternative hypothesis.}
#'   \item{method}{character string starting with "`Fisher's Exact Test for Count Data`".}
#'   \item{data.name}{a character string giving the name(s) of the data.}
#'
#' @references Fisher RA (1935) The logic of inductive inference.  Journal of
#'   the Royal Statistical Society Series A, 98.
#'   \doi{10.2307/2342435}.
#'
#' @references Chang CC, Chow CC, Tellier LCAM, Vattikuti S, Purcell SM, Lee JJ
#'   (2015) Second-generation PLINK: rising to the challenge of larger and
#'   richer datasets.  GigaScience, 4.
#'   \doi{10.1186/s13742-015-0047-8}.
#'
#' @references Mehta CR and Patel NR (1983) A network algorithm for performing
#'   Fisher's exact test in `r`x`c` contingency tables.  Journal of the
#'   American Statistical Association, 78.
#'   \doi{10.1080/01621459.1983.10477989}.
#'
#' @references Mehta CR and Patel NR (1986) Algorithm 643: FEXACT, a FORTRAN
#'   subroutine for Fisher's exact test on unordered `r`x`c` contingency
#'   tables.  ACM Transactions on Mathematical Software, 12.
#'   \doi{10.1145/6497.214326}.
#'
#' @references Clarkson DB, Fan Y, Joe H (1993) A Remark on Algorithm 643:
#'   FEXACT: An Algorithm for Performing Fisher's Exact Test in `r`x`c`
#'   Contingency Tables.  ACM Transactions on Mathematical Software, 19.
#'   \doi{10.1145/168173.168412}.
#'
#' @references Patefield WM (1981) Algorithm AS 159: An efficient method of
#'   generating `r`x`c` tables with given row and column totals.  Applied
#'   Statistics, 30.  \doi{10.2307/2346669}.
#'
#' @examples
#' ## Agresti (1990, p. 61f; 2002, p. 91) Fisher's Tea Drinker
#' ## A British woman claimed to be able to distinguish whether milk or
#' ##  tea was added to the cup first.  To test, she was given 8 cups of
#' ##  tea, in four of which milk was added first.  The null hypothesis
#' ##  is that there is no association between the true order of pouring
#' ##  and the woman's guess, the alternative that there is a positive
#' ##  association (that the odds ratio is greater than 1).
#' TeaTasting <-
#' matrix(c(3, 1, 1, 3),
#'        nrow = 2,
#'        dimnames = list(Guess = c("Milk", "Tea"),
#'                        Truth = c("Milk", "Tea")))
#' fisher.test(TeaTasting, alternative = "greater")
#' ## => p = 0.2429, association could not be established
#'
#' ## Fisher (1962, 1970), Criminal convictions of like-sex twins
#' Convictions <- matrix(c(2, 10, 15, 3), nrow = 2,
#' 	                 dimnames = list(c("Dizygotic", "Monozygotic"),
#'		                         c("Convicted", "Not convicted")))
#' Convictions
#' fisher.test(Convictions, alternative = "less")
#' fisher.test(Convictions, conf.int = FALSE)
#' (fisher.test(Convictions, conf.level = 0.95) -> ft)$conf.int
#'  fisher.test(Convictions, conf.level = 0.99)$conf.int
#'
#' ## Some r x c tables with many small expected counts, so the chi-squared
#' ## approximation is inadvisable: chisq.test() reports p-values of 0.0020,
#' ## 0.92, and 0.00013 for these, vs. exact p-values of 0.018, 0.98, and 0.012.
#' ## R 4.6's algorithm can't handle these within a minute, even with
#' ## workspace = 67108864 (it runs for over two minutes on the first two, and
#' ## fails with a hash key overflow on the third), but they complete within a
#' ## fraction of a second with the new algorithm.
#' result <- fisher.test(matrix(c(33, 44, 23, 14, 31, 40, 24, 24,
#'                                73, 55, 29, 26, 0, 0, 0, 3), nrow=4))
#' result$p.value
#' fisher.test(matrix(c(166, 141, 110, 2, 0, 0, 4, 6, 3,
#'                      160, 138, 108, 173, 163, 118, 82, 73, 53), nrow=3))
#' fisher.test(matrix(c(212, 992, 1099, 53, 339, 373, 84, 374, 469,
#'                      2, 0, 0), nrow=3))
#'
#' @export
fisher.test <- function(x, y = NULL, workspace = 67108864, hybrid = FALSE,
                        hybridPars = c(expect = 5, percent = 80, Emin = 1),
                        control = list(), or = 1, alternative = "two.sided",
                        pval.only = FALSE, conf.int = !pval.only,
                        conf.level = 0.95,
                        simulate.p.value = FALSE, B = 2000, midp = FALSE,
                        log.p = FALSE, or.denom = 1, time.limit = 3600) {
  ## This closely follows parts of the GPL-2.0-or-later fisher.test.R from R
  ## 4.6.0, since it is designed to be a drop-in replacement.
  ##
  ## Start with check for conditions that currently require us to rely on the
  ## stats::fisher.test() fallback.  Specifically, if the table is larger than
  ## 2x3 and either simulate.p.value = TRUE or it has more than 8 rows and 8
  ## columns, we just forward to stats::fisher.test().  Tables with 4-8 rows
  ## or columns are also forwarded if the network algorithm would exceed its
  ## memory limit.

  expr.x <- substitute(x)
  expr.y <- substitute(y)
  caller.env <- parent.frame()
  ## preserve original x and y until we know we aren't falling back on
  ## stats::fisher.test()
  xmat <- x
  if (is.data.frame(xmat)) {
    xmat <- as.matrix(xmat)
  }
  was.matrix <- is.matrix(xmat)
  if (!was.matrix) {
    if (is.null(y)) {
      stop("if 'x' is not a matrix, 'y' must be given")
    }
    if (length(xmat) != length(y)) {
      stop("'x' and 'y' must have the same length")
    }
    OK <- complete.cases(xmat, y)
    ## use as.factor rather than factor here to be consistent with
    ## pre-tabulated data
    xf <- as.factor(xmat[OK])
    yf <- as.factor(y[OK])
    if ((nlevels(xf) < 2L) || (nlevels(yf) < 2L)) {
      stop("'x' and 'y' must have at least 2 levels")
    }
    xmat <- table(xf, yf)
  }

  nr <- nrow(xmat)
  nc <- ncol(xmat)
  if (!is.boolean(log.p)) {
    stop("'log.p' must be a single boolean value")
  }
  if (!is.boolean(pval.only)) {
    stop("'pval.only' must be a single boolean value")
  }
  if (!(is.numeric(time.limit) && (length(time.limit) == 1L) && !is.na(time.limit) && (time.limit > 0))) {
    stop("'time.limit' must be a single positive number (or Inf)")
  }
  use.2xk <- FALSE
  use.3xk <- FALSE
  use.rxc <- FALSE
  if ((nr + nc > 5) && !identical(simulate.p.value, TRUE) && is.numeric(xmat) && !anyNA(xmat)) {
    if (min(nr, nc) == 2) {
      use.2xk <- TRUE
    } else if (min(nr, nc) == 3) {
      use.3xk <- TRUE
    } else if (min(nr, nc) <= 8) {
      ## (Tables with more than 8 nonempty rows and columns are forwarded
      ## below; the network code also reports them as unsupported.)
      use.rxc <- TRUE
    }
  }
  ## Arguments for stats::fisher.test(), as unevaluated expressions (these
  ## substitute() calls must stay at this level, not inside the function
  ## below).
  fwd.args <- list(x = expr.x)
  if (!is.null(expr.y)) {
    fwd.args$y <- expr.y
  }
  ## ugh
  fwd.args$workspace <- substitute(workspace)
  fwd.args$hybrid <- substitute(hybrid)
  fwd.args$hybridPars <- substitute(hybridPars)
  fwd.args$control <- substitute(control)
  fwd.args$or <- substitute(or)
  fwd.args$alternative <- substitute(alternative)
  ## conf.int's default refers to pval.only, which doesn't exist in the
  ## caller's frame, so only forward it when supplied.  pval.only itself has
  ## no effect on the (non-2x2) forwarded tables, and stats::fisher.test()
  ## only accepts it as of R 4.7, so it isn't forwarded.
  if (!missing(conf.int)) {
    fwd.args$conf.int <- substitute(conf.int)
  }
  fwd.args$conf.level <- substitute(conf.level)
  fwd.args$simulate.p.value <- substitute(simulate.p.value)
  fwd.args$B <- substitute(B)
  forward.to.stats <- function() {
    if (midp) {
      stop("'midp = TRUE' not yet supported in this case")
    }
    RET <- do.call(stats::fisher.test, fwd.args, envir = caller.env)
    if (log.p) {
      if (RET$p.value <= 0.0) {
        warning("p.value underflowed to zero, and direct calculation of log.p.value not yet supported in this case; setting log.p.value to -Inf")
        RET$log.p.value <- -Inf
      } else {
        RET$log.p.value <- log(RET$p.value)
      }
    }
    RET
  }
  if ((nr + nc > 5) && !use.2xk && !use.3xk && !use.rxc) {
    return(forward.to.stats())
  }

  DNAME <- deparse1(expr.x)
  x <- xmat
  METHOD <- "Fisher's Exact Test for Count Data"
  if (was.matrix) {
    if (nr < 2L || nc < 2L) {
      stop("'x' must have at least 2 rows and columns")
    }
    if (!is.numeric(x) || any(x < 0) || anyNA(x)) {
      stop("all entries of 'x' must be nonnegative and finite")
    }
    if (!is.integer(x)) {
      xo <- x
      x <- round(x)
      if (!identical(TRUE, (ax <- all.equal(xo, x)))) {
        warning(gettextf("'x' has been rounded to integer: %s", ax), domain = NA)
      }
      ## R integers are 32-bit; we support "53-bit" integers in the 2x2 case.
      if (nr > 2L || nc > 2L) {
        if (any(x > .Machine$integer.max)) {
          stop("'x' has entries too large to be integer")
        }
        storage.mode(x) <- "integer"
      }
    }
  } else {
    DNAME <- paste(DNAME, "and", deparse1(expr.y))
  }

  have.2x2 <- (nr == 2) && (nc == 2)
  if (have.2x2) {
    alternative <- char.expand(alternative,
                               c("two.sided", "less", "greater"))
    if (length(alternative) > 1L || is.na(alternative)) {
      stop("alternative must be \"two.sided\", \"less\", or \"greater\"")
    }
    if (pval.only && conf.int) {
      stop("'pval.only' and 'conf.int' may not both be true")
    }
    if (!((length(conf.level) == 1L) && (conf.level >= 0.5**23) &&
          (!(conf.level > 1 - 1.1920928955078125e-07)))) {
      stop("'conf.level' must be a single number in [2^{-23}, 1 - 2^{-23}]")
    }
    if ((!missing(or) || !missing(or.denom)) && (length(or) > 1L || is.na(or) || length(or.denom) > 1L || is.na(or.denom) || sign(or) != sign(or.denom) || abs(or) >= abs(or.denom) * 2.5822498780869086e+120 || abs(or.denom) >= abs(or) * 2.5822498780869086e+120)) {
      stop("'or'/'or.denom' must be a single number in (2^{-400}, 2^400)")
    }
  }

  if (hybrid) {
    warning("'hybrid' is ignored except for tables forwarded to stats::fisher.test()")
  }
  if (midp) {
    METHOD <- paste(METHOD, "(midp)")
  }

  RVAL <- NULL
  if (!have.2x2) {
    ## 2x3, 2xk, 3xk, or rxc case, otherwise we would have forwarded to
    ## stats::fisher.test().
    if (use.rxc) {
      if (!(is.numeric(workspace) && (length(workspace) == 1L) && !is.na(workspace) && (workspace > 0))) {
        stop("'workspace' must be a single positive number")
      }
      RES <- fisher_rxc_test_pval(x, midp, log.p, as.double(time.limit), max(4 * as.double(workspace), 256 * 2^20))
      if ((RES[2] == 1) || (RES[2] == 2)) {
        ## memory limit, or more than 8 nonempty rows and columns
        return(forward.to.stats())
      }
      P_OR_LNPVAL <- RES[1]
    } else if (use.3xk) {
      if (!(is.numeric(workspace) && (length(workspace) == 1L) && !is.na(workspace) && (workspace > 0))) {
        stop("'workspace' must be a single positive number")
      }
      P_OR_LNPVAL <- fisher3xk_test_pval(x, midp, log.p, as.double(time.limit), max(4 * as.double(workspace), 256 * 2^20))
    } else if (use.2xk) {
      if (!(is.numeric(workspace) && (length(workspace) == 1L) && !is.na(workspace) && (workspace > 0))) {
        stop("'workspace' must be a single positive number")
      }
      P_OR_LNPVAL <- fisher2xk_test_pval(x, midp, log.p, as.double(time.limit), max(4 * as.double(workspace), 256 * 2^20))
    } else {
      P_OR_LNPVAL <- fisher23_test_pval(x, midp, log.p)
    }
    if (is.na(P_OR_LNPVAL)) {
      stop(gettextf("exact computation exceeded 'time.limit' (%g seconds); consider 'simulate.p.value = TRUE', or a larger 'time.limit'", time.limit))
    }
    if (log.p) {
      RVAL <- list(p.value = exp(P_OR_LNPVAL),
                   log.p.value = P_OR_LNPVAL)
    } else {
      RVAL <- list(p.value = P_OR_LNPVAL)
    }
  } else {
    x11 <- x[1, 1]
    x12 <- x[1, 2]
    x21 <- x[2, 1]
    x22 <- x[2, 2]
    NVAL <- c("odds ratio" = or)

    P_OR_LNPVAL <- NULL
    if (or == 1) {
      P_OR_LNPVAL <- switch(alternative,
                            less = phyper_cpp(x11, x11+x21, x12+x22, x11+x12, TRUE, log.p, midp, TRUE),
                            greater = phyper_cpp(x11-1, x11+x21, x12+x22, x11+x12, FALSE, log.p, midp, TRUE),
                            two.sided = fisher22_2sided_pval(x11, x12, x21, x22, midp, log.p))
    } else {
      P_OR_LNPVAL <- switch(alternative,
                            less = fisher22_1sided_pval_ex(x11, x12, x21, x22, or/or.denom, TRUE, midp, log.p),
                            greater = fisher22_1sided_pval_ex(x11, x12, x21, x22, or/or.denom, FALSE, midp, log.p),
                            two.sided = fisher22_2sided_pval_ex(x11, x12, x21, x22, or, midp, log.p, or.denom))
    }
    if (log.p) {
      RVAL <- list(p.value = exp(P_OR_LNPVAL),
                   log.p.value = P_OR_LNPVAL)
    } else {
      RVAL <- list(p.value = P_OR_LNPVAL)
    }
    if (pval.only) {
      return(structure(c(RVAL,
                         list(null.value = NVAL),
                         alternative = alternative,
                         method = METHOD,
                         data.name = DNAME),
                       class = "htest"))
    }
    ESTIMATE <- c("odds ratio" = odds_ratio_22(x11, x12, x21, x22))
    if (conf.int) {
      CINT <- switch(alternative,
                     less = odds_ratio_ci_22(x11, x12, x21, x22, 0, conf.level),
                     greater = odds_ratio_ci_22(x11, x12, x21, x22, 1 - conf.level, 1),
                     two.sided = odds_ratio_ci_22(x11, x12, x21, x22, (1 - conf.level) / 2, (1 + conf.level) / 2))
      attr(CINT, "conf.level") <- conf.level
    }
    RVAL <- c(RVAL,
              list(conf.int = if (conf.int) CINT,
                   estimate = ESTIMATE,
                   null.value = NVAL))
  }

  structure(c(RVAL,
              alternative = alternative,
              method = METHOD,
              data.name = DNAME),
            class = "htest")
}