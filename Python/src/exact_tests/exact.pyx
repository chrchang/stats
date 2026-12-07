# cython: language_level=3, boundscheck=False, wraparound=False
from libc.stdint cimport int64_t, uintptr_t, uint32_t, int32_t, uint64_t
from libc.math cimport INFINITY, isnan, rint, log, trunc
from libc.float cimport DBL_MAX, DBL_MIN
from libc.stdlib cimport malloc, free
from cpython.float cimport PyFloat_AS_DOUBLE, PyFloat_AsDouble, PyFloat_CheckExact
from cpython.long cimport PyLong_AsDouble, PyLong_AsLongLongAndOverflow, PyLong_CheckExact
import fractions
import numpy as np
cimport numpy as cnp

__version__ = "0.12.0"

cdef extern from "../include/plink2_highprec.h" namespace "plink2":
    cdef struct td_real_struct:
        double x[3]

    cdef struct dd_real_struct:
        double x[2]


    dd_real_struct ddr_negate(const dd_real_struct a) nogil

    dd_real_struct ddr_add2d(double a, double b) nogil

    dd_real_struct ddr_addd(const dd_real_struct a, double b) nogil

    dd_real_struct ddr_sub(const dd_real_struct a, const dd_real_struct b) nogil

    int32_t ddr_ltd(const dd_real_struct a, double b) nogil

    int32_t ddr_leqd(const dd_real_struct a, double b) nogil

    int32_t ddr_gtd(const dd_real_struct a, double b) nogil

    dd_real_struct ddr_maked(const double a) nogil

    dd_real_struct ddr_mul2d(double a, double b) nogil

    dd_real_struct ddr_exp(const dd_real_struct a) nogil

    td_real_struct tdr_make1(const double a) nogil

    int32_t tdr_ltd(const td_real_struct a, double b) nogil

    int32_t tdr_leqd(const td_real_struct a, double b) nogil


cdef extern from "../include/binom_detail.h" namespace "plink2":
    double LnBinomCoeff(double n, double k)

    void BinomMassMultiPPrecomp(double k, double n, dd_real_struct* stirlerr_ddr_ptr, dd_real_struct* half_lf_ddr_ptr)

    double BinomMassJustP(double k, double n, double p, dd_real_struct stirlerr_ddr, dd_real_struct half_lf_ddr, uint32_t logp)


cdef extern from "../include/binom.h" namespace "plink2":
    double BinomMass(double k, double n, double p, uint32_t logp) nogil

    double PbinomApprox(double obs_k, double n, td_real_struct p_tdr, int32_t complement, int32_t midp, uint32_t logp) nogil

    double Pbinom(double obs_k, double n, td_real_struct p_tdr, int32_t complement, uint32_t logp) nogil

    int64_t QbinomHalfUlp(dd_real_struct targetp_or_lnp_ddr, int64_t n, td_real_struct distp_tdr, uint32_t log_targetp, uint32_t upper_tail) nogil

    double BinomTwoSidedP(int32_t obs_succ, int32_t obs_tot, td_real_struct p_tdr, int32_t midp, uint32_t logp) nogil


cdef extern from "../include/pois.h" namespace "plink2":
    double PoisMass(double k, dd_real_struct lambda_ddr, uint32_t logp) nogil

    double PpoisApprox(double obs_k, dd_real_struct lambda_ddr, int32_t complement, int32_t midp, uint32_t logp) nogil

    double Ppois(double obs_k, dd_real_struct lambda_ddr, int32_t complement, uint32_t logp) nogil

    double PoisOneSidedP(double obs_k, dd_real_struct lambda_ddr, uint32_t greater_alt, int32_t midp, uint32_t logp) nogil

    double PoisTwoSidedP(int64_t obs_k, dd_real_struct lambda_ddr, int32_t midp, uint32_t logp) nogil


cdef extern from "../include/hypergeom.h" namespace "plink2":
    double HypergeomMassDdr(dd_real_struct m11_ddr, dd_real_struct m12_ddr, dd_real_struct m21_ddr, dd_real_struct m22_ddr, uint32_t logp)

    double PhyperApprox(int64_t obs_m11, int64_t obs_m12, int64_t obs_m21, int64_t obs_m22, uint32_t m11_is_greater_alt, int32_t midp, uint32_t logp) nogil

    double Phyper(int64_t obs_m11, int64_t obs_m12, int64_t obs_m21, int64_t obs_m22, uint32_t logp) nogil

    double PhyperHuge(double q, double m, dd_real_struct n_ddr, double k, uint32_t lower_tail, uint32_t midp, uint32_t logp) nogil

    int64_t QhyperHalfUlp(dd_real_struct p_or_lnp_ddr, int64_t ac, int64_t bd, int64_t ab, uint32_t logp, uint32_t upper_tail) nogil


cdef extern from "../include/fisher.h" namespace "plink2":
    double Fisher22TwoSidedP(int64_t obs_m11, int64_t obs_m12, int64_t obs_m21, int64_t obs_m22, int32_t midp, uint32_t logp) nogil

    double Fisher22OddsRatio(int64_t obs_m11, int64_t obs_m12, int64_t obs_m21, int64_t obs_m22) nogil

    void Fisher22OddsRatioCI(int64_t obs_m11, int64_t obs_m12, int64_t obs_m21, int64_t obs_m22, double low_p, double high_p, double* low_resultp, double* high_resultp) nogil

    double Fisher23P(int32_t obs_m11, int32_t obs_m12, int32_t obs_m13, int32_t obs_m21, int32_t obs_m22, int32_t obs_m23, uint32_t midp, uint32_t logp) nogil

    ctypedef uint32_t (*FisherCheckFn)(void* check_arg) noexcept nogil

    double Fisher2xkPEx(const int32_t* obs, uint32_t col_ct, uint32_t midp, uint32_t logp, double ln_p_cutoff, uint64_t mem_limit_bytes, FisherCheckFn check_fn, void* check_arg) nogil

    double Fisher3xkPEx(const int32_t* obs, uint32_t col_ct, uint32_t midp, uint32_t logp, double ln_p_cutoff, uint64_t mem_limit_bytes, FisherCheckFn check_fn, void* check_arg) nogil
    double FisherRxcPEx(const int32_t* obs, uint32_t row_ct, uint32_t col_ct, uint32_t midp, uint32_t logp, double ln_p_cutoff, uint64_t mem_limit_bytes, FisherCheckFn check_fn, void* check_arg, uint32_t* status_out) nogil
    enum:
        kFisherRxcMemLimit
        kFisherRxcUnsupported


cdef extern from "fisher_check.h":
    ctypedef struct FisherPyCheckState:
        int timed_out
        int signalled

    void FisherPyCheckInit(double time_limit, FisherPyCheckState* statep) nogil

    uint32_t FisherPyCheck(void* arg) noexcept nogil


# Python object -> double.  Same result (and errors) as Cython's implicit
# conversion, but Python ints don't go through int.__float__, which allocates a
# temporary float object; that costs ~8 ns per argument, a noticeable fraction
# of a small-n call.
cdef inline double as_double(object o) except? -1.0:
    if PyFloat_CheckExact(o):
        return PyFloat_AS_DOUBLE(o)
    if PyLong_CheckExact(o):
        return PyLong_AsDouble(o)
    return PyFloat_AsDouble(o)


cdef extern from "../include/plink2_float.h" namespace "plink2":
    cdef enum:
        k2p900
        kLn2

    double flush_if_denormal(double xx) nogil

    double exp_flush(double xx) nogil


cdef extern from "../include/plink2_hwe.h" namespace "plink2":
    double HweLnP(int32_t obs_hets, int32_t obs_hom1, int32_t obs_hom2, int32_t midp) nogil


cdef extern from "../include/special_func.h" namespace "plink2":
    dd_real_struct erfcx_ddr(dd_real_struct x_ddr)


# log(n choose k).
def lchoose(object n, object k):
    return lchoose_internal(as_double(n), as_double(k))

cdef lchoose_internal(double n, double k):
    if n < 0 or n != rint(n) or not n < INFINITY:
        raise RuntimeError("n must be a nonnegative integer.")
    if k < 0 or k != rint(k) or not k <= n:
        raise RuntimeError("k must be a nonnegative integer <= n.")
    return LnBinomCoeff(n, k)

# The pmf and cmf functions here default to delivering <1 ULP relative error;
# and similarly, the quantile functions are designed to correspond to cmf
# approximations with at least 53-bit accuracy everywhere.
#
# However, there can be additional error from imprecise representation of p,
# e.g. the user actually wants to perform the calculation for p=1/3, but the
# closest float64 is off by 1/3 ULP.  Because the underlying C-library
# functions already need high-precision arithmetic to handle log-factorials
# well, it doesn't take much of an additional stretch to support a
# high-precision representation of p.  So they actually accept p as a td_real
# ("triple-double") with ~159-bit precision instead of the usual 53; and this
# TdrMake() function converts a fractions.Fraction-compatible Python object to
# a td_real.
#
# For now, this capability is only exposed in the Python API by the binomtest()
# function.  It has extra value there because the usual alternative (for the
# default two-sided test) is to have a wide tie-detection epsilon, which makes
# it impossible to handle some large cases accurately.
cdef td_real_struct TdrMake(object p):
    if isinstance(p, (float, np.float64, np.float32)):
        return tdr_make1(p)
    if not isinstance(p, fractions.Fraction):
        p = fractions.Fraction(p)
    cdef td_real_struct p_tdr
    p_tdr.x[0] = float(p)
    rem1 = p - fractions.Fraction(p_tdr.x[0])
    p_tdr.x[1] = float(rem1)
    p_tdr.x[2] = float(rem1 - fractions.Fraction(p_tdr.x[1]))
    return p_tdr

cdef double zeroval(bint logp) nogil:
    if logp:
        return -INFINITY
    return 0.0

cdef double oneval(bint logp) nogil:
    return 1.0 - logp


cdef double dbinom_internal(double k, double n, double p, bint logp) nogil:
    if k != k:
        return k
    if k < 0 or k != rint(k) or not k <= n:
        if logp:
            return -INFINITY
        else:
            return 0.0
    if p == 0.0 or p == 1.0:
        if (p == 0.0 and k == 0) or (k == n and p == 1.0):
            return oneval(logp)
        return zeroval(logp)
    return flush_if_denormal(BinomMass(k, n, p, logp))

cdef dbinom_vectorize_k(object k_obj, double n, double p, bint logp):
    ka = np.asarray(k_obj, dtype=np.float64)
    cdef double [::1] kar = ka.ravel()
    cdef uintptr_t kar_size = kar.size
    cdef cnp.ndarray[double,mode="c",ndim=1] results = np.empty(kar_size, dtype=np.float64)
    cdef double out_of_support_result
    if logp:
        out_of_support_result = -INFINITY
    else:
        out_of_support_result = 0.0
    cdef uintptr_t idx
    cdef double kd
    cdef double result
    if p == 0.0 or p == 1.0:
        with nogil:
            for idx in range(kar_size):
                kd = kar[idx]
                if kd != kd:
                    result = kd
                elif kd < 0 or kd != rint(kd) or not kd <= n:
                    result = out_of_support_result
                elif (p == 0.0 and kd == 0) or (kd == n and p == 1.0):
                    result = oneval(logp)
                else:
                    result = zeroval(logp)
                results[idx] = result
        return np.reshape(results, ka.shape)
    with nogil:
        for idx in range(kar_size):
            kd = kar[idx]
            if kd != kd:
                result = kd
            elif kd < 0 or kd != rint(kd) or not kd <= n:
                result = out_of_support_result
            else:
                result = flush_if_denormal(BinomMass(kd, n, p, logp))
            results[idx] = result
    return np.reshape(results, ka.shape)

cdef dbinom_v_internal(object k_obj, double n, double p, bint logp):
    if n < 0 or n != rint(n) or not n < INFINITY:
        raise RuntimeError("n must be a nonnegative integer.")
    if p < 0.0 or not p <= 1.0:
        raise RuntimeError("p must be in [0, 1].")
    cdef double kd
    try:
        kd = as_double(k_obj)
    except TypeError:
        return dbinom_vectorize_k(k_obj, n, p, logp)
    return dbinom_internal(kd, n, p, logp)

cdef dbinom_vectorize_all(object k_obj, object n_obj, object p_obj, bint logp):
    ka = np.asarray(k_obj, dtype=np.float64)
    na = np.asarray(n_obj, dtype=np.float64)
    pa = np.asarray(p_obj, dtype=np.float64)
    it = np.nditer([ka, na, pa], flags=['c_index'])
    cdef cnp.ndarray[double,mode="c",ndim=1] results = np.empty(it.itersize, dtype=np.float64)
    # important to declare these types, otherwise loops are a lot slower
    cdef double kd
    cdef double nd
    cdef double pd
    for kd, nd, pd in it:
        if nd < 0 or nd != rint(nd) or not nd < INFINITY:
            raise RuntimeError("n must be a nonnegative integer.")
        if pd < 0.0 or not pd <= 1.0:
            raise RuntimeError("p must be in [0, 1].")
        results[it.index] = dbinom_internal(kd, nd, pd, logp)
    return np.reshape(results, np.broadcast_shapes(ka.shape, na.shape, pa.shape))

cdef dbinom_vectorize_p(double k, double n, object p_obj, bint logp):
    if n < 0 or n != rint(n) or not n < INFINITY:
        raise RuntimeError("n must be a nonnegative integer.")
    # This case isn't that uncommon, and is straightforward to optimize.
    pa = np.asarray(p_obj, dtype=np.float64)
    cdef double [::1] par = pa.ravel()
    cdef uintptr_t par_size = par.size
    cdef cnp.ndarray[double,mode="c",ndim=1] results = np.empty(par_size, dtype=np.float64)
    cdef double out_of_support_result
    if logp:
        out_of_support_result = -INFINITY
    else:
        out_of_support_result = 0.0
    cdef double pd
    if k != k:
        out_of_support_result = k
    if k != k or k < 0 or k != rint(k) or not k <= n:
        for idx in range(par_size):
            pd = par[idx]
            if pd < 0.0 or not pd <= 1.0:
                raise RuntimeError("p must be in [0, 1].")
            results[idx] = out_of_support_result
        return np.reshape(results, pa.shape)
    cdef dd_real_struct stirlerr_ddr
    cdef dd_real_struct half_lf_ddr
    BinomMassMultiPPrecomp(k, n, &stirlerr_ddr, &half_lf_ddr)
    cdef double result
    for idx in range(par_size):
        pd = par[idx]
        if pd < 0.0 or not pd <= 1.0:
            raise RuntimeError("p must be in [0, 1].")
        if pd == 0.0 or pd == 1.0:
            if (pd == 0.0 and k == 0) or (k == n and pd == 1.0):
                result = oneval(logp)
            else:
                result = zeroval(logp)
        else:
            result = flush_if_denormal(BinomMassJustP(k, n, pd, stirlerr_ddr, half_lf_ddr, logp))
        results[idx] = result
    return np.reshape(results, pa.shape)

cdef dbinom_vv_internal(object k_obj, object n_obj, object p_obj, bint logp):
    cdef double kd
    cdef double nd
    try:
        kd = as_double(k_obj)
        nd = as_double(n_obj)
    except TypeError:
        return dbinom_vectorize_all(k_obj, n_obj, p_obj, logp)
    cdef double pd
    try:
        pd = as_double(p_obj)
    except TypeError:
        return dbinom_vectorize_p(kd, nd, p_obj, logp)
    return dbinom_v_internal(k_obj, nd, pd, logp)

# Returns likelihood of exactly k successes.  Relative error should be <1 ULP.
# nan k returns nan (like pbinom() and R's dbinom()).
# To avoid confusion with R's 'recycling' behavior, this R-style entry point
# can only broadcast k, not n or p.
def dbinom(object k, object n, object p=0.5, bint logp=0):
    return dbinom_v_internal(k, as_double(n), as_double(p), logp)


cdef double pbinom_internal(double k, double n, td_real_struct p_tdr, bint complement, bint logp, bint approx) nogil:
    cdef double result
    if approx:
        result = PbinomApprox(k, n, p_tdr, complement, 0, logp)
    else:
        result = Pbinom(k, n, p_tdr, complement, logp)
    return flush_if_denormal(result)

cdef pbinom_vectorize_k(object k_obj, double n, double p, bint complement, bint logp, bint approx):
    ka = np.asarray(k_obj, dtype=np.float64)
    cdef double [::1] kar = ka.ravel()
    cdef uintptr_t kar_size = kar.size
    cdef cnp.ndarray[double,mode="c",ndim=1] results = np.empty(kar_size, dtype=np.float64)
    cdef td_real_struct p_tdr = tdr_make1(p)
    cdef uintptr_t idx
    cdef double kd
    with nogil:
        for idx in range(kar_size):
            kd = kar[idx]
            results[idx] = pbinom_internal(kd, n, p_tdr, complement, logp, approx)
    return np.reshape(results, ka.shape)

cdef pbinom_v_internal(object k_obj, double n, double p, bint complement, bint logp, bint approx):
    if n < 0 or n != rint(n) or not n <= k2p900:
        raise RuntimeError("n must be an integer in [0, 2^900].")
    if p < 0.0 or not p <= 1.0:
        raise RuntimeError("p must be in [0, 1].")
    cdef double kd
    try:
        kd = as_double(k_obj)
    except TypeError:
        return pbinom_vectorize_k(k_obj, n, p, complement, logp, approx)
    return pbinom_internal(kd, n, tdr_make1(p), complement, logp, approx)

cdef pbinom_vectorize_all(object k_obj, object n_obj, object p_obj, bint complement, bint logp, bint approx):
    ka = np.asarray(k_obj, dtype=np.float64)
    na = np.asarray(n_obj, dtype=np.float64)
    pa = np.asarray(p_obj, dtype=np.float64)
    it = np.nditer([ka, na, pa], flags=['c_index'])
    cdef cnp.ndarray[double,mode="c",ndim=1] results = np.empty(it.itersize, dtype=np.float64)
    cdef double kd
    cdef double nd
    cdef double pd
    for kd, nd, pd in it:
        if nd < 0 or nd != rint(nd) or not nd <= k2p900:
            raise RuntimeError("n must be an integer in [0, 2^900].")
        if pd < 0.0 or not pd <= 1.0:
            raise RuntimeError("p must be in [0, 1].")
        results[it.index] = pbinom_internal(kd, nd, tdr_make1(pd), complement, logp, approx)
    return np.reshape(results, np.broadcast_shapes(ka.shape, na.shape, pa.shape))

cdef pbinom_vv_internal(object k_obj, object n_obj, object p_obj, bint complement, bint logp, bint approx):
    cdef double nd
    cdef double pd
    try:
        nd = as_double(n_obj)
        pd = as_double(p_obj)
    except TypeError:
        return pbinom_vectorize_all(k_obj, n_obj, p_obj, complement, logp, approx)
    return pbinom_v_internal(k_obj, nd, pd, complement, logp, approx)

# Returns cumulative mass function, e.g. pbinom(n, n) is 1.
#
# If approx=True, this is essentially equivalent to a binom() call with
# alternative="less", which uses a faster algorithm that doesn't try to get the
# last few mantissa bits right.
# Otherwise, relative error should be <1 ULP, and <0.6 ULP unless n is huge.
def pbinom(object k, object n, object p=0.5, bint complement=0, bint logp=0, bint approx=0):
    return pbinom_v_internal(k, as_double(n), as_double(p), complement, logp, approx)


cdef int64_t qbinom_internal(double q, int64_t n, double succP, bint invert, bint logTarget) except? -1:
    # invert: return the smallest k with P(X > k) <= q.  Qbinom() handles the
    # upper tail directly, so tiny q isn't lost to a 1 - q computation.
    cdef dd_real_struct q_or_lnq_ddr = ddr_maked(q)
    if logTarget:
        if not ddr_leqd(q_or_lnq_ddr, 0.0):
            raise RuntimeError("targetP must be <= 0 when logTarget is True.")
    else:
        if ddr_ltd(q_or_lnq_ddr, 0.0) or not ddr_leqd(q_or_lnq_ddr, 1.0):
            raise RuntimeError("targetP must be in [0, 1] when logTarget is False.")
    return QbinomHalfUlp(q_or_lnq_ddr, n, tdr_make1(succP), logTarget, invert)

cdef qbinom_vectorize_targetp(object targetP_obj, int64_t n, double succP, bint invert, bint logTarget):
    qa = np.asarray(targetP_obj, dtype=np.float64)
    cdef double [::1] qar = qa.ravel()
    cdef uintptr_t qar_size = qar.size
    cdef cnp.ndarray[cnp.int64_t,mode="c",ndim=1] results = np.empty(qar_size, dtype=np.int64)
    cdef uintptr_t idx
    cdef double qd
    for idx in range(qar_size):
        qd = qar[idx]
        results[idx] = qbinom_internal(qd, n, succP, invert, logTarget)
    return np.reshape(results, qa.shape)

cdef qbinom_v_internal(object targetP_obj, int64_t n, double succP, bint invert, bint logTarget):
    if n < 0 or n >= (1LL << 52):
        raise RuntimeError("n must be in [0, 2^52).")
    if succP < 0.0 or not succP <= 1.0:
        raise RuntimeError("succP must be in [0, 1].")
    cdef double qd
    try:
        qd = as_double(targetP_obj)
    except TypeError:
        return qbinom_vectorize_targetp(targetP_obj, n, succP, invert, logTarget)
    return qbinom_internal(qd, n, succP, invert, logTarget)

cdef qbinom_vectorize_all(object targetP_obj, object n_obj, object succP_obj, bint invert, bint logTarget):
    qa = np.asarray(targetP_obj, dtype=np.float64)
    na = np.asarray(n_obj, dtype=np.int64)
    pa = np.asarray(succP_obj, dtype=np.float64)
    it = np.nditer([qa, na, pa], flags=['c_index'])
    cdef cnp.ndarray[cnp.int64_t,mode="c",ndim=1] results = np.empty(it.itersize, dtype=np.int64)
    cdef double qd
    cdef int64_t ni
    cdef double pd
    for qd, ni, pd in it:
        if ni < 0 or ni >= (1LL << 52):
            raise RuntimeError("n must be in [0, 2^52).")
        if pd < 0.0 or not pd <= 1.0:
            raise RuntimeError("succP must be in [0, 1].")
        results[it.index] = qbinom_internal(qd, ni, pd, invert, logTarget)
    return np.reshape(results, np.broadcast_shapes(qa.shape, na.shape, pa.shape))

cdef qbinom_vv_internal(object targetP_obj, object n_obj, object succP_obj, bint invert, bint logTarget):
    cdef int64_t ni
    cdef double pd
    try:
        ni = n_obj
        pd = as_double(succP_obj)
    except TypeError:
        return qbinom_vectorize_all(targetP_obj, n_obj, succP_obj, invert, logTarget)
    return qbinom_v_internal(targetP_obj, ni, pd, invert, logTarget)

# Returns smallest nonnegative k for which cdf(k) >= targetP if logTarget is
# is False, and cdf(k) >= exp(targetP) if logTarget is True.
#
# Implementation is *not* built on top of pbinom() in a way that e.g.
# guarantees qbinom(pbinom(k, n, succP), n, succP) == k or
# qbinom(pbinom(k, n, succP) * (1 + 0.5**52), n, succP) > k in non-degenerate
# cases.  However, it is designed to make these outcomes very likely:
# - Qbinom() is designed for <0.6 ULP relative error and achieves <0.5 ULP the
#   vast majority of the time.
# - The internal Qbinom() call is made with 0.5 ULP subtracted off of q.
def qbinom(object targetP, int64_t n, double succP=0.5, bint logTarget=0):
    return qbinom_v_internal(targetP, n, succP, False, logTarget)


# scipy-style interfaces.  Straightforward to fill in the missing methods (e.g.
# .stats()) if it matters.
class _BinomDist:
    @staticmethod
    def cdf(object k, object n, object p=0.5, bint approx=False):
        return pbinom_vv_internal(k, n, p, complement=False, logp=False, approx=approx)

    @staticmethod
    def isf(object q, object n, object p=0.5):
        return qbinom_vv_internal(q, n, p, invert=True, logTarget=False)

    @staticmethod
    def logcdf(object k, object n, object p=0.5, bint approx=False):
        return pbinom_vv_internal(k, n, p, complement=False, logp=True, approx=approx)

    @staticmethod
    def logpmf(object k, object n, object p=0.5):
        return dbinom_vv_internal(k, n, p, logp=True)

    @staticmethod
    def logsf(object k, object n, object p=0.5, bint approx=False):
        return pbinom_vv_internal(k, n, p, complement=True, logp=True, approx=approx)

    @staticmethod
    def median(object n, object p):
        # silly to have a p=0.5 default here
        return qbinom_vv_internal(0.5, n, p, invert=False, logTarget=False)

    @staticmethod
    def pmf(object k, object n, object p=0.5):
        return dbinom_vv_internal(k, n, p, logp=False)

    @staticmethod
    def ppf(object q, object n, object p=0.5, bint logQ=False):
        return qbinom_vv_internal(q, n, p, invert=False, logTarget=logQ)

    @staticmethod
    def sf(object k, object n, object p=0.5, bint approx=False):
        return pbinom_vv_internal(k, n, p, complement=True, logp=False, approx=approx)

binom = _BinomDist()

cdef class Binomial:
    cdef object n
    cdef object p
    cdef bint _approx
    # further optimizations possible: can special-case scalar n and p, cache
    # lfact_n_tdr / lnp_tdr / lnq_tdr, call n.ravel() and p.ravel() during
    # initialization and split them into cython memoryview + shape-tuple, etc.

    def __cinit__(self, n, p, **kwargs):
        # Straightforward (though a bit tedious) to improve 'tol' support by
        # adding parallel functions that opportunistically stop using
        # dd_real/td_real.
        # Validation seems cheap enough that 'validation_policy' probably isn't
        # worth implementing.
        # Could suppory 'cache_policy' by imitating scipy caching behavior for
        # the slower functions.
        if 'tol' in kwargs:
            # possible todo: prove an upper bound for PbinomApprox()'s relative
            # error and make that the threshold; 2^{-32} is just a guess based
            # on utils/pbinom_accuracy.py results I've seen
            self._approx = (kwargs['tol'] >= (0.5 ** 32))
        else:
            self._approx = False
        self.n = np.asarray(n, dtype=np.int64)
        self.p = np.asarray(p, dtype=np.float64)

    def ccdf(self, k):
        return pbinom_vv_internal(k, self.n, self.p, complement=True, logp=False, approx=self._approx)

    def cdf(self, k):
        return pbinom_vv_internal(k, self.n, self.p, complement=False, logp=False, approx=self._approx)

    def iccdf(self, q):
        return qbinom_vv_internal(q, self.n, self.p, invert=True, logTarget=False)

    def icdf(self, q):
        return qbinom_vv_internal(q, self.n, self.p, invert=False, logTarget=False)

    def ilogccdf(self, q):
        return qbinom_vv_internal(q, self.n, self.p, invert=True, logTarget=True)

    def ilogcdf(self, q):
        return qbinom_vv_internal(q, self.n, self.p, invert=False, logTarget=True)

    def logccdf(self, k):
        return pbinom_vv_internal(k, self.n, self.p, complement=True, logp=True, approx=self._approx)

    def logcdf(self, k):
        return pbinom_vv_internal(k, self.n, self.p, complement=False, logp=True, approx=self._approx)

    def logpmf(self, k):
        return dbinom_vv_internal(k, self.n, self.p, logp=True)

    def median(self):
        return qbinom_vv_internal(0.5, self.n, self.p, invert=False, logTarget=False)

    def pmf(self, k):
        return dbinom_vv_internal(k, self.n, self.p, logp=False)


# doesn't check whether p is in [0, 1]
cdef double binomtest_internal(int64_t k, int64_t n, td_real_struct p_tdr, bint twosided, bint complement, bint midp, bint logp) except? 2.0:
    if k < 0 or k > n:
        raise RuntimeError("k must be nonnegative and <= n.")
    if n >= (1LL << 52):
        raise RuntimeError("n must be less than 2^52.")
    if complement and (not midp):
        k -= 1
    cdef double result
    if twosided:
        result = BinomTwoSidedP(k, n, p_tdr, midp, logp)
    else:
        result = PbinomApprox(k, n, p_tdr, complement, midp, logp)
    return flush_if_denormal(result)

cdef binomtest_vectorize_all(object k_obj, object n_obj, object pa, bint twosided, bint complement, bint midp, bint logp):
    ka = np.asarray(k_obj, dtype=np.int64)
    na = np.asarray(n_obj, dtype=np.int64)
    it = np.nditer([ka, na, pa], flags=['c_index', 'refs_ok'])
    cdef cnp.ndarray[double,mode="c",ndim=1] results = np.empty(it.itersize, dtype=np.float64)
    cdef int64_t ki
    cdef int64_t ni
    cdef object poa
    cdef td_real_struct p_tdr
    for ki, ni, poa in it:
        p_tdr = TdrMake(poa.item(0))
        if tdr_ltd(p_tdr, 0) or not tdr_leqd(p_tdr, 1):
            raise RuntimeError("p must be in [0, 1].")
        results[it.index] = binomtest_internal(ki, ni, p_tdr, twosided, complement, midp, logp)
    return np.reshape(results, np.broadcast_shapes(ka.shape, na.shape, pa.shape))

cdef binomtest_vectorize_kn(object k_obj, object n_obj, td_real_struct p_tdr, bint twosided, bint complement, bint midp, bint logp):
    ka = np.asarray(k_obj, dtype=np.int64)
    na = np.asarray(n_obj, dtype=np.int64)
    it = np.nditer([ka, na], flags=['c_index'])
    cdef cnp.ndarray[double,mode="c",ndim=1] results = np.empty(it.itersize, dtype=np.float64)
    cdef int64_t ki
    cdef int64_t ni
    for ki, ni in it:
        results[it.index] = binomtest_internal(ki, ni, p_tdr, twosided, complement, midp, logp)
    return np.reshape(results, np.broadcast_shapes(ka.shape, na.shape))

# n must be in [0, 2^52), k must be in [0, n], p must be in [0, 1].
#
# If p is a fractions.Fraction(), it's expanded to a "triple-double" with ~159
# bit accuracy.  This option lets us justify use of a very small tie-detection
# epsilon: we aren't effectively forced to treat p=0.30000000000000004 as if
# the user may have intended p=3/10, because the user has a proper way to
# specify the latter when they care about the difference.  Which, in turn, is
# actually a hard prerequisite for handling some large cases accurately: see
# e.g. the n=21000000 test cases where it has been taken for granted for
# decades that R sometimes has relative error >1e-4.
cpdef binomtest(object k, object n, object p=0.5, str alternative="two-sided", bint midp=0, bint logp=0):
    cdef bint twosided = (alternative == "two-sided")
    cdef bint complement = (alternative == "greater")
    if alternative != "less" and not (twosided or complement):
        raise RuntimeError("alternative is not in {'two-sided', 'less', 'greater'}.")
    cdef td_real_struct p_tdr
    if isinstance(p, (float, np.float32, np.float64)):
        p_tdr = tdr_make1(p)
    else:
        pa = np.asarray(p)
        if pa.size != 1:
            return binomtest_vectorize_all(k, n, pa, twosided, complement, midp, logp)
        p_tdr = TdrMake(pa.item(0))
    if tdr_ltd(p_tdr, 0) or not tdr_leqd(p_tdr, 1):
        raise RuntimeError("p must be in [0, 1].")
    cdef int64_t ki
    cdef int64_t ni
    try:
        ki = k
        ni = n
    except TypeError:
        return binomtest_vectorize_kn(k, n, p_tdr, twosided, complement, midp, logp)
    return binomtest_internal(ki, ni, p_tdr, twosided, complement, midp, logp)



# Poisson distribution.  See ../include/pois.h .
cdef double kPoisMuMax = 2.0 ** 950
cdef double kPois2p50 = 2.0 ** 50
cdef double kPois2p51 = 2.0 ** 51
cdef double kPois2p52 = 2.0 ** 52
cdef double kPois2p53 = 2.0 ** 53

cdef int check_pois_mu(double mu) except -1:
    if not (mu >= 0.0 and mu < kPoisMuMax):
        raise RuntimeError("mu must be in [0, 2^950).")
    return 0

cdef double dpois_internal(double k, double mu, bint logp) except? 2.0:
    check_pois_mu(mu)
    if k != k:
        return k
    if k < 0 or k != rint(k) or k == INFINITY:
        return zeroval(logp)
    if mu == 0.0:
        if k == 0:
            return oneval(logp)
        return zeroval(logp)
    if k >= kPois2p53:
        raise RuntimeError("k must be less than 2^53.")
    return flush_if_denormal(PoisMass(k, ddr_maked(mu), logp))

cdef double ppois_internal(double k, double mu, bint complement, bint logp, bint approx) except? 2.0:
    check_pois_mu(mu)
    if k != k:
        return k
    if k == INFINITY:
        if complement:
            return zeroval(logp)
        return oneval(logp)
    if k >= kPois2p53 and mu >= kPois2p51:
        raise RuntimeError("k values >= 2^53 are not supported when mu >= 2^51.")
    if approx:
        return flush_if_denormal(PpoisApprox(k, ddr_maked(mu), complement, 0, logp))
    return flush_if_denormal(Ppois(k, ddr_maked(mu), complement, logp))

# mode: 0 = pmf, 1 = cdf/sf
cdef pois_vectorize_all(object k_obj, object mu_obj, int mode, bint complement, bint logp, bint approx):
    ka = np.asarray(k_obj, dtype=np.float64)
    mua = np.asarray(mu_obj, dtype=np.float64)
    it = np.nditer([ka, mua], flags=['c_index'])
    cdef cnp.ndarray[double,mode="c",ndim=1] results = np.empty(it.itersize, dtype=np.float64)
    cdef double kd
    cdef double mud
    for kd, mud in it:
        if mode == 0:
            results[it.index] = dpois_internal(kd, mud, logp)
        else:
            results[it.index] = ppois_internal(kd, mud, complement, logp, approx)
    return np.reshape(results, np.broadcast_shapes(ka.shape, mua.shape))

cdef pois_vv_internal(object k_obj, object mu_obj, int mode, bint complement, bint logp, bint approx=False):
    cdef double kd
    cdef double mud
    try:
        kd = as_double(k_obj)
        mud = as_double(mu_obj)
    except TypeError:
        return pois_vectorize_all(k_obj, mu_obj, mode, complement, logp, approx)
    if mode == 0:
        return dpois_internal(kd, mud, logp)
    return ppois_internal(kd, mud, complement, logp, approx)

# Returns likelihood of exactly k events (nan if k is nan).  To avoid
# confusion with R's 'recycling' behavior, this R-style entry point can only
# broadcast k, not mu.
def dpois(object k, object mu, bint logp=0):
    return pois_vv_internal(k, as_double(mu), 0, 0, logp)

# Returns cumulative mass function P[X <= k] (or P[X > k] if complement=True).
# Non-integer k is rounded down.  Only k can be broadcast.
#
# If approx=True, this uses the faster algorithm behind poissontest()'s
# one-sided p-values, which doesn't try to get the last few mantissa bits
# right.  Otherwise, relative error should be <1 ULP (and is usually <0.5
# ULP).
def ppois(object k, object mu, bint complement=0, bint logp=0, bint approx=0):
    return pois_vv_internal(k, as_double(mu), 1, complement, logp, approx)

# scipy-style interfaces.
class _PoissonDist:
    @staticmethod
    def cdf(object k, object mu, bint approx=False):
        return pois_vv_internal(k, mu, 1, False, False, approx)

    @staticmethod
    def logcdf(object k, object mu, bint approx=False):
        return pois_vv_internal(k, mu, 1, False, True, approx)

    @staticmethod
    def logpmf(object k, object mu):
        return pois_vv_internal(k, mu, 0, False, True)

    @staticmethod
    def logsf(object k, object mu, bint approx=False):
        return pois_vv_internal(k, mu, 1, True, True, approx)

    @staticmethod
    def pmf(object k, object mu):
        return pois_vv_internal(k, mu, 0, False, False)

    @staticmethod
    def sf(object k, object mu, bint approx=False):
        return pois_vv_internal(k, mu, 1, True, False, approx)

poisson = _PoissonDist()

cdef class Poisson:
    cdef object mu
    cdef bint _approx

    def __cinit__(self, mu, **kwargs):
        if 'tol' in kwargs:
            # see Binomial
            self._approx = (kwargs['tol'] >= (0.5 ** 32))
        else:
            self._approx = False
        self.mu = np.asarray(mu, dtype=np.float64)

    def ccdf(self, k):
        return pois_vv_internal(k, self.mu, 1, True, False, self._approx)

    def cdf(self, k):
        return pois_vv_internal(k, self.mu, 1, False, False, self._approx)

    def logccdf(self, k):
        return pois_vv_internal(k, self.mu, 1, True, True, self._approx)

    def logcdf(self, k):
        return pois_vv_internal(k, self.mu, 1, False, True, self._approx)

    def logpmf(self, k):
        return pois_vv_internal(k, self.mu, 0, False, True)

    def pmf(self, k):
        return pois_vv_internal(k, self.mu, 0, False, False)


# Returns the expected count t * r as a dd_real.  If t and r are both floats,
# the product is computed exactly.  Otherwise they're converted to
# fractions.Fraction, and the product is rounded to ~106-bit precision.
cdef dd_real_struct pois_mu_ddr(object t, object r) except *:
    cdef dd_real_struct mu_ddr
    if isinstance(t, (float, np.floating)) and isinstance(r, (float, np.floating)):
        if t < 0 or r < 0:
            raise RuntimeError("t and r must be nonnegative.")
        mu_ddr = ddr_mul2d(r, t)
    else:
        prod = fractions.Fraction(t) * fractions.Fraction(r)
        if fractions.Fraction(t) < 0 or fractions.Fraction(r) < 0:
            raise RuntimeError("t and r must be nonnegative.")
        mu_ddr.x[0] = float(prod)
        mu_ddr.x[1] = float(prod - fractions.Fraction(mu_ddr.x[0]))
    if not (mu_ddr.x[0] >= 0.0 and mu_ddr.x[0] < kPoisMuMax):
        raise RuntimeError("t * r must be in [0, 2^950).")
    return mu_ddr

cdef double poissontest_internal(int64_t k, dd_real_struct mu_ddr, bint twosided, bint greater, bint midp, bint logp) except? 2.0:
    if k < 0:
        raise RuntimeError("k must be nonnegative.")
    cdef double result
    if twosided:
        if k >= kPois2p52:
            raise RuntimeError("k must be less than 2^52.")
        if not (mu_ddr.x[0] < kPois2p50):
            raise RuntimeError("t * r must be less than 2^50 for the two-sided test.")
        result = PoisTwoSidedP(k, mu_ddr, midp, logp)
    else:
        if k >= kPois2p53 and mu_ddr.x[0] >= kPois2p51:
            raise RuntimeError("k values >= 2^53 are not supported when t * r >= 2^51.")
        result = PoisOneSidedP(k, mu_ddr, greater, midp, logp)
    return flush_if_denormal(result)

cdef poissontest_vectorize_k(object k_obj, dd_real_struct mu_ddr, bint twosided, bint greater, bint midp, bint logp):
    ka = np.asarray(k_obj, dtype=np.int64)
    it = np.nditer([ka], flags=['c_index'])
    cdef cnp.ndarray[double,mode="c",ndim=1] results = np.empty(it.itersize, dtype=np.float64)
    cdef int64_t ki
    for ki in it:
        results[it.index] = poissontest_internal(ki, mu_ddr, twosided, greater, midp, logp)
    return np.reshape(results, ka.shape)

cdef poissontest_vectorize_all(object k_obj, object t_obj, object r_obj, bint twosided, bint greater, bint midp, bint logp):
    ka = np.asarray(k_obj, dtype=np.int64)
    ta = np.asarray(t_obj, dtype=np.float64)
    ra = np.asarray(r_obj, dtype=np.float64)
    it = np.nditer([ka, ta, ra], flags=['c_index'])
    cdef cnp.ndarray[double,mode="c",ndim=1] results = np.empty(it.itersize, dtype=np.float64)
    cdef int64_t ki
    cdef double td
    cdef double rd
    for ki, td, rd in it:
        results[it.index] = poissontest_internal(ki, pois_mu_ddr(td, rd), twosided, greater, midp, logp)
    return np.reshape(results, np.broadcast_shapes(ka.shape, ta.shape, ra.shape))

def _parse_alternative(str alternative):
    if alternative not in ("two-sided", "less", "greater"):
        raise RuntimeError("alternative is not in {'two-sided', 'less', 'greater'}.")
    return (alternative == "two-sided", alternative == "greater")

# One-sample exact Poisson test (R poisson.test() with a length-1 x), with
# expected count t * r.  Returns the p-value.
#
# The two-sided p-value is the sum of probabilities of all counts no more
# likely than k ("minlike").  As with binomtest(), ties are only recognized
# when probabilities agree to ~40 significant digits, rather than within R's
# 1 + 1e-7 relative tolerance; and t * r is evaluated exactly when t and r are
# floats.  So, when t * r is intended to be an integer but t or r is subject
# to rounding error (e.g. t=3, r=1/3), ties won't be recognized; pass r as
# fractions.Fraction(1, 3) in that case.
#
# k must be in [0, 2^52) and t * r must be in [0, 2^50) for the two-sided
# test.  k, t, and r can be broadcast (but t and r must be floats when they
# are arrays).
cpdef poissontest(object k, object t=1.0, object r=1.0, str alternative="two-sided", bint midp=0, bint logp=0):
    twosided, greater = _parse_alternative(alternative)
    if np.ndim(t) != 0 or np.ndim(r) != 0:
        return poissontest_vectorize_all(k, t, r, twosided, greater, midp, logp)
    if isinstance(t, np.ndarray):
        t = t.item()
    if isinstance(r, np.ndarray):
        r = r.item()
    cdef dd_real_struct mu_ddr = pois_mu_ddr(t, r)
    cdef int64_t ki
    try:
        ki = k
    except TypeError:
        return poissontest_vectorize_k(k, mu_ddr, twosided, greater, midp, logp)
    return poissontest_internal(ki, mu_ddr, twosided, greater, midp, logp)

# Two-sample comparison of Poisson rates (R poisson.test() with length-2 x and
# T): tests whether the rate ratio (k1/t1) / (k2/t2) equals r.  As in R, this
# conditions on the total count, reducing to
#   binomtest(k1, k1 + k2, r*t1 / (r*t1 + t2))
# with the success probability computed exactly as a fractions.Fraction.
# k1 and k2 can be broadcast; t1, t2, and r must be scalars.
def poissontest2(object k1, object k2, object t1=1.0, object t2=1.0, object r=1.0, str alternative="two-sided", bint midp=0, bint logp=0):
    _parse_alternative(alternative)
    rt1 = fractions.Fraction(r) * fractions.Fraction(t1)
    t2f = fractions.Fraction(t2)
    if fractions.Fraction(r) < 0 or fractions.Fraction(t1) < 0 or t2f < 0:
        raise RuntimeError("t1, t2, and r must be nonnegative.")
    denom = rt1 + t2f
    if denom == 0:
        raise RuntimeError("r * t1 + t2 must be positive.")
    if np.ndim(k1) == 0 and np.ndim(k2) == 0:
        n = k1 + k2
    else:
        n = np.add(np.asarray(k1, dtype=np.int64), np.asarray(k2, dtype=np.int64))
    return binomtest(k1, n, rt1 / denom, alternative, midp, logp)

# scipy and R don't use the same parameters for the hypergeometric
# distribution:
#   R (m, n, k) = (a+c, b+d, a+b)
#   scipy (M, n, N) = (a+b+c+d, a+b, a+c)
#                   = (m+n, k, m) from R
# After trying a few possibilities, I think the least-bad internal
# parameterization is scipy's, since that naturally supports R-entry-point
# vectorization while the reverse isn't true.
cdef double hypergeom_pmf_internal(double k, dd_real_struct M_ddr, double n, double N, bint logp) except? 2.0:
    if not (k >= 0) or k == INFINITY:
        raise RuntimeError("Parameters, row/column sums, and population size must be in [0, inf).")
    cdef dd_real_struct b_ddr = ddr_add2d(n, -k)
    cdef dd_real_struct c_ddr = ddr_add2d(N, -k)
    cdef dd_real_struct d_ddr = ddr_addd(ddr_sub(M_ddr, ddr_add2d(n, N)), k)
    if b_ddr.x[0] < 0 or c_ddr.x[0] < 0 or d_ddr.x[0] < 0:
        raise RuntimeError("Observation is outside of distribution support.")
    return flush_if_denormal(HypergeomMassDdr(ddr_maked(k), b_ddr, c_ddr, d_ddr, logp))

cdef hypergeom_pmf_vectorize_k(object k_obj, dd_real_struct M_ddr, double n, double N, bint logp):
    ka = np.asarray(k_obj, dtype=np.float64)
    cdef double [::1] kar = ka.ravel()
    cdef uintptr_t kar_size = kar.size
    cdef cnp.ndarray[double,mode="c",ndim=1] results = np.empty(kar_size, dtype=np.float64)
    cdef uintptr_t idx
    cdef double kd
    for idx in range(kar_size):
        kd = kar[idx]
        results[idx] = hypergeom_pmf_internal(kd, M_ddr, n, N, logp)
    return np.reshape(results, ka.shape)

cdef hypergeom_pmf_v_internal(object k_obj, dd_real_struct M_ddr, double n, double N, bint logp):
###
    if (not (M_ddr.x[0] >= 0 and n >= 0 and N >= 0)) or ddr_gtd(M_ddr, 1.7976931348623157e+308) or ddr_ltd(M_ddr, n) or ddr_ltd(M_ddr, N):
        raise RuntimeError("Parameters, row/column sums, and population size must be in [0, inf).")
    cdef double kd
    try:
        kd = as_double(k_obj)
    except TypeError:
        return hypergeom_pmf_vectorize_k(k_obj, M_ddr, n, N, logp)
    return hypergeom_pmf_internal(kd, M_ddr, n, N, logp)

cdef hypergeom_pmf_vectorize_all(object k_obj, object M_obj, object n_obj, object N_obj, bint logp):
    ka = np.asarray(k_obj, dtype=np.float64)
    Ma = np.asarray(M_obj, dtype=np.float64)
    na = np.asarray(n_obj, dtype=np.float64)
    Na = np.asarray(N_obj, dtype=np.float64)
    it = np.nditer([ka, Ma, na, Na], flags=['c_index'])
    cdef cnp.ndarray[double,mode="c",ndim=1] results = np.empty(it.itersize, dtype=np.float64)
    cdef double kd
    cdef double Md
    cdef double nd
    cdef double Nd
    for kd, Md, nd, Nd in it:
        if not (Md >= 0 and nd >= 0 and Nd >= 0) or Md == INFINITY or Md < nd or Md < Nd:
            raise RuntimeError("Parameters, row/column sums, and population size must be in [0, inf).")
        results[it.index] = hypergeom_pmf_internal(kd, ddr_maked(Md), nd, Nd, logp)
    return np.reshape(results, np.broadcast_shapes(ka.shape, Ma.shape, na.shape, Na.shape))

cdef hypergeom_pmf_vv_internal(object k_obj, object M_obj, object n_obj, object N_obj, bint logp):
    cdef double Md
    cdef double nd
    cdef double Nd
    try:
        Md = as_double(M_obj)
        nd = as_double(n_obj)
        Nd = as_double(N_obj)
    except TypeError:
        return hypergeom_pmf_vectorize_all(k_obj, M_obj, n_obj, N_obj, logp)
    return hypergeom_pmf_v_internal(k_obj, ddr_maked(Md), nd, Nd, logp)

def dhyper(object x, object m, object n, object k, bint logp=0):
    return dhyper_internal(x, as_double(m), as_double(n), as_double(k), logp)

cdef dhyper_internal(object x, double m, double n, double k, bint logp):
    return hypergeom_pmf_v_internal(x, ddr_add2d(m, n), k, m, logp)


cdef double hypergeom_cdf_internal(int64_t k, int64_t M, int64_t n, int64_t N, bint lowertail, bint logp, bint approx) except? 2.0:
    if k < 0 or k >= (1LL << 52):
        # Unlike pbinom(), we don't bother with returning -INFINITY/0/1 in some
        # of these cases.
        raise RuntimeError("Parameters, row/column sums, and population size must be in [0, 2^52).")
    cdef int64_t b = n - k
    cdef int64_t c = N - k
    cdef int64_t d = M - n - N + k
    if b < 0 or c < 0 or d < 0:
        raise RuntimeError("Observation is outside of distribution support.")
    if not lowertail:
        k, b = b, k
        c, d = d, c
        if k == 0 or d == 0:
            if logp:
                return -INFINITY
            return 0
        k -= 1
        b += 1
        c += 1
        d -= 1
    cdef double result
    if approx:
        result = PhyperApprox(k, b, c, d, 0, 0, logp)
    else:
        result = Phyper(k, b, c, d, logp)
    return flush_if_denormal(result)

# Population sizes in [2^52, 2^900]: k white balls among N drawn from an urn
# with n white and black_ddr (exact) black balls.  There's no separate
# approximate algorithm at these sizes.
cdef double hypergeom_cdf_huge_internal(double k, double n, dd_real_struct black_ddr, double N, bint lowertail, bint logp) except? 2.0:
    if isnan(k):
        raise RuntimeError("Observation is outside of distribution support.")
    # Exact support check, with Python ints (all parameters are integers).
    cdef object ki = int(trunc(k))
    if ki < 0 or ki > int(n) or ki > int(N) or ki < int(N) - int(black_ddr.x[0]) - int(black_ddr.x[1]):
        raise RuntimeError("Observation is outside of distribution support.")
    return flush_if_denormal(PhyperHuge(trunc(k), n, black_ddr, N, lowertail, 0, logp))

# M, n, and N must already be truncated to integers.  (Non-integer values were
# historically truncated by int64 conversion.)
cdef int hypergeom_check_params(double M, double n, double N) except -1:
    if not (M >= 0 and n >= 0 and N >= 0 and M <= k2p900 and n <= M and N <= M):
        raise RuntimeError("Parameters, row/column sums, and population size must be in [0, 2^900].")
    return 0

# M, n, N must have been checked by hypergeom_check_params().
cdef double hypergeom_cdf_scalar(double k, double M, double n, double N, bint lowertail, bint logp, bint approx) except? 2.0:
    if M < (1LL << 52):
        k = trunc(k)
        if not (k >= 0 and k < (1LL << 52)):
            raise RuntimeError("Parameters, row/column sums, and population size must be in [0, 2^52).")
        return hypergeom_cdf_internal(<int64_t>k, <int64_t>M, <int64_t>n, <int64_t>N, lowertail, logp, approx)
    return hypergeom_cdf_huge_internal(k, n, ddr_add2d(M, -n), N, lowertail, logp)

cdef hypergeom_cdf_vectorize_k(object k_obj, double M, double n, double N, bint lowertail, bint logp, bint approx):
    ka = np.asarray(k_obj, dtype=np.float64)
    cdef double [::1] kar = np.ascontiguousarray(ka).ravel()
    cdef uintptr_t kar_size = kar.size
    cdef cnp.ndarray[double,mode="c",ndim=1] results = np.empty(kar_size, dtype=np.float64)
    cdef uintptr_t idx
    for idx in range(kar_size):
        results[idx] = hypergeom_cdf_scalar(kar[idx], M, n, N, lowertail, logp, approx)
    return np.reshape(results, ka.shape)

cdef hypergeom_cdf_v_internal(object k_obj, double M, double n, double N, bint lowertail, bint logp, bint approx):
    M = trunc(M)
    n = trunc(n)
    N = trunc(N)
    hypergeom_check_params(M, n, N)
    cdef double kd
    try:
        kd = as_double(k_obj)
    except TypeError:
        return hypergeom_cdf_vectorize_k(k_obj, M, n, N, lowertail, logp, approx)
    return hypergeom_cdf_scalar(kd, M, n, N, lowertail, logp, approx)

cdef hypergeom_cdf_vectorize_all(object k_obj, object M_obj, object n_obj, object N_obj, bint lowertail, bint logp, bint approx):
    ka = np.asarray(k_obj, dtype=np.float64)
    Ma = np.asarray(M_obj, dtype=np.float64)
    na = np.asarray(n_obj, dtype=np.float64)
    Na = np.asarray(N_obj, dtype=np.float64)
    it = np.nditer([ka, Ma, na, Na], flags=['c_index'])
    cdef cnp.ndarray[double,mode="c",ndim=1] results = np.empty(it.itersize, dtype=np.float64)
    cdef double kd
    cdef double Md
    cdef double nd
    cdef double Nd
    for kd, Md, nd, Nd in it:
        Md = trunc(Md)
        nd = trunc(nd)
        Nd = trunc(Nd)
        hypergeom_check_params(Md, nd, Nd)
        results[it.index] = hypergeom_cdf_scalar(kd, Md, nd, Nd, lowertail, logp, approx)
    return np.reshape(results, np.broadcast_shapes(ka.shape, Ma.shape, na.shape, Na.shape))

cdef hypergeom_cdf_vv_internal(object k_obj, object M_obj, object n_obj, object N_obj, bint lowertail, bint logp, bint approx):
    # Fast path for the common case (all Python ints, M < 2^52).
    cdef int ko, Mo, no, No
    cdef int64_t ki, Mi, ni, Ni
    if PyLong_CheckExact(k_obj) and PyLong_CheckExact(M_obj) and PyLong_CheckExact(n_obj) and PyLong_CheckExact(N_obj):
        ki = PyLong_AsLongLongAndOverflow(k_obj, &ko)
        Mi = PyLong_AsLongLongAndOverflow(M_obj, &Mo)
        ni = PyLong_AsLongLongAndOverflow(n_obj, &no)
        Ni = PyLong_AsLongLongAndOverflow(N_obj, &No)
        if (ko | Mo | no | No) == 0 and 0 <= Mi < (1LL << 52) and 0 <= ni <= Mi and 0 <= Ni <= Mi:
            return hypergeom_cdf_internal(ki, Mi, ni, Ni, lowertail, logp, approx)
    cdef double Md
    cdef double nd
    cdef double Nd
    try:
        Md = as_double(M_obj)
        nd = as_double(n_obj)
        Nd = as_double(N_obj)
    except TypeError:
        return hypergeom_cdf_vectorize_all(k_obj, M_obj, n_obj, N_obj, lowertail, logp, approx)
    return hypergeom_cdf_v_internal(k_obj, Md, nd, Nd, lowertail, logp, approx)

# R-style interface: x white balls among k drawn from an urn with m white and
# n black balls.  m + n can be as large as 2^900 (for m + n >= 2^52, approx
# has no effect).
def phyper(object x, object m, object n, object k, bint lowertail=1, bint logp=0, bint approx=0):
    # Fast path for the common case (all Python ints, m + n < 2^52).
    cdef int xo, mo, no, ko
    cdef int64_t xi, mi, ni, ki
    if PyLong_CheckExact(x) and PyLong_CheckExact(m) and PyLong_CheckExact(n) and PyLong_CheckExact(k):
        xi = PyLong_AsLongLongAndOverflow(x, &xo)
        mi = PyLong_AsLongLongAndOverflow(m, &mo)
        ni = PyLong_AsLongLongAndOverflow(n, &no)
        ki = PyLong_AsLongLongAndOverflow(k, &ko)
        if (xo | mo | no | ko) == 0 and 0 <= mi < (1LL << 52) and 0 <= ni < (1LL << 52) and ki >= 0 and mi + ni < (1LL << 52) and ki <= mi + ni:
            return hypergeom_cdf_internal(xi, mi + ni, ki, mi, lowertail, logp, approx)
    return phyper_internal(x, as_double(m), as_double(n), as_double(k), lowertail, logp, approx)

cdef phyper_internal(object x, double m, double n, double k, bint lowertail, bint logp, bint approx):
    m = trunc(m)
    n = trunc(n)
    k = trunc(k)
    if not (m >= 0 and n >= 0 and k >= 0):
        raise RuntimeError("m, n, and k must be nonnegative.")
    cdef dd_real_struct total_ddr = ddr_add2d(m, n)
    if total_ddr.x[0] < (1LL << 52):
        return hypergeom_cdf_v_internal(x, total_ddr.x[0], k, m, lowertail, logp, approx)
    if not (total_ddr.x[0] <= k2p900) or k > total_ddr.x[0] or (k == total_ddr.x[0] and total_ddr.x[1] < 0):
        raise RuntimeError("m+n must be at most 2^900, and k must be in [0, m+n].")
    cdef dd_real_struct black_ddr = ddr_maked(n)
    cdef double kd
    try:
        kd = as_double(x)
    except TypeError:
        xa = np.asarray(x, dtype=np.float64)
        xr = np.ascontiguousarray(xa).ravel()
        results = np.empty(xr.size, dtype=np.float64)
        for idx in range(xr.size):
            results[idx] = hypergeom_cdf_huge_internal(xr[idx], m, black_ddr, k, lowertail, logp)
        return np.reshape(results, xa.shape)
    return hypergeom_cdf_huge_internal(kd, m, black_ddr, k, lowertail, logp)


cdef int64_t hypergeom_ppf_internal(double p, int64_t M, int64_t n, int64_t N, bint invert, bint logp) except? -1:
    # invert: return the smallest k with P(X > k) <= p.  Qhyper() handles the
    # upper tail directly, so tiny p isn't lost to a 1 - p computation.
    cdef dd_real_struct p_ddr = ddr_maked(p)
    if logp:
        if not ddr_leqd(p_ddr, 0.0):
            raise RuntimeError("p must be <= 0 when logp is True.")
    else:
        if ddr_ltd(p_ddr, 0.0) or not ddr_leqd(p_ddr, 1.0):
            raise RuntimeError("p must be in [0, 1] when logp is False.")
    return QhyperHalfUlp(p_ddr, N, M-N, n, logp, invert)

cdef hypergeom_ppf_vectorize_p(object p_obj, int64_t M, int64_t n, int64_t N, bint invert, bint logp):
    pa = np.asarray(p_obj, dtype=np.float64)
    cdef double [::1] par = pa.ravel()
    cdef uintptr_t par_size = par.size
    cdef cnp.ndarray[cnp.int64_t,mode="c",ndim=1] results = np.empty(par_size, dtype=np.int64)
    cdef uintptr_t idx
    cdef double pd
    for idx in range(par_size):
        pd = par[idx]
        results[idx] = hypergeom_ppf_internal(pd, M, n, N, invert, logp)
    return np.reshape(results, pa.shape)

cdef hypergeom_ppf_v_internal(object p_obj, int64_t M, int64_t n, int64_t N, bint invert, bint logp):
    if M < 0 or n < 0 or N < 0 or M >= (1LL << 52) or n > M or N > M:
        raise RuntimeError("Parameters, row/column sums, and population size must be in [0, 2^52).")
    cdef double pd
    try:
        pd = as_double(p_obj)
    except TypeError:
        return hypergeom_ppf_vectorize_p(p_obj, M, n, N, invert, logp)
    return hypergeom_ppf_internal(pd, M, n, N, invert, logp)

cdef hypergeom_ppf_vectorize_all(object p_obj, object M_obj, object n_obj, object N_obj, bint invert, bint logp):
    pa = np.asarray(p_obj, dtype=np.float64)
    Ma = np.asarray(M_obj, dtype=np.int64)
    na = np.asarray(n_obj, dtype=np.int64)
    Na = np.asarray(N_obj, dtype=np.int64)
    it = np.nditer([pa, Ma, na, Na], flags=['c_index'])
    cdef cnp.ndarray[cnp.int64_t,mode="c",ndim=1] results = np.empty(it.itersize, dtype=np.int64)
    cdef double pd
    cdef int64_t Mi
    cdef int64_t ni
    cdef int64_t Ni
    for pd, Mi, ni, Ni in it:
        if Mi < 0 or ni < 0 or Ni < 0 or Mi >= (1LL << 52) or ni > Mi or Ni > Mi:
            raise RuntimeError("Parameters, row/column sums, and population size must be in [0, 2^52).")
        results[it.index] = hypergeom_ppf_internal(pd, Mi, ni, Ni, invert, logp)
    return np.reshape(results, np.broadcast_shapes(pa.shape, Ma.shape, na.shape, Na.shape))

cdef hypergeom_ppf_vv_internal(object p_obj, object M_obj, object n_obj, object N_obj, bint invert, bint logp):
    cdef int64_t Mi
    cdef int64_t ni
    cdef int64_t Ni
    try:
        Mi = M_obj
        ni = n_obj
        Ni = N_obj
    except TypeError:
        return hypergeom_ppf_vectorize_all(p_obj, M_obj, n_obj, N_obj, invert, logp)
    return hypergeom_ppf_v_internal(p_obj, Mi, ni, Ni, invert, logp)

# Returns smallest x in the distribution support for which cdf(x) >= p.
#
# Implementation is *not* built on top of phyper() in a way that e.g.
# guarantees qhyper(phyper(x, m, n, k), m, n, k) == x or
# qhyper(phyper(x, m, n, k) * (1 + 0.5**52), m, n, k) > a in non-degenerate
# cases.  However, it is designed to make these outcomes very likely:
# - Phyper() is designed for <1 ULP relative error everywhere, and <0.6 ULP
#   except when n is huge; it achieves <0.5 ULP the vast majority of the
#   time.  (Before a Nov 2026 fix, logp results near -2^{-1021} could have
#   up to 0.75 ULP error.)
# - The internal Qhyper() call is made with 0.5 ULP subtracted off of q.
def qhyper(object p, int64_t m, int64_t n, int64_t k, bint logp=0):
    return hypergeom_ppf_v_internal(p, m+n, k, m, False, logp)


# scipy-style interface.  Straightforward to fill in the missing methods (e.g.
# .stats()) if it matters.
class _HypergeomDist:
    @staticmethod
    def cdf(object k, object M, object n, object N, bint approx=False):
        return hypergeom_cdf_vv_internal(k, M, n, N, lowertail=True, logp=False, approx=approx)

    @staticmethod
    def isf(object q, object M, object n, object N):
        return hypergeom_ppf_vv_internal(q, M, n, N, invert=True, logp=False)

    @staticmethod
    def logcdf(object k, object M, object n, object N, bint approx=False):
        return hypergeom_cdf_vv_internal(k, M, n, N, lowertail=True, logp=True, approx=approx)

    @staticmethod
    def logpmf(object k, object M, object n, object N):
        return hypergeom_pmf_vv_internal(k, M, n, N, logp=True)

    @staticmethod
    def logsf(object k, object M, object n, object N, bint approx=False):
        return hypergeom_cdf_vv_internal(k, M, n, N, lowertail=False, logp=True, approx=approx)

    @staticmethod
    def median(object M, object n, object N):
        return hypergeom_ppf_vv_internal(0.5, M, n, N, invert=False, logp=False)

    @staticmethod
    def pmf(object k, object M, object n, object N):
        return hypergeom_pmf_vv_internal(k, M, n, N, logp=False)

    @staticmethod
    def ppf(object q, object M, object n, object N):
        return hypergeom_ppf_vv_internal(q, M, n, N, invert=False, logp=False)

    @staticmethod
    def sf(object k, object M, object n, object N, bint approx=False):
        return hypergeom_cdf_vv_internal(k, M, n, N, lowertail=False, logp=False, approx=approx)

hypergeom = _HypergeomDist()


# table must be a 2x2 or larger matrix, represented as a list of equal-length
# lists.  For 2x2 tests, values must be nonnegative integers which add up
# to <2^52.  For tests on larger tables, they must add up to <2^31.
# Currently supported table shapes are 2xk, kx2, 3xk, and kx3.  (Runtime
# grows quickly with k and the table total, especially when the p-value is
# extremely small; in the latter case, note that p-values which underflow to
# zero are detected much more quickly when logp isn't requested.  Memory use
# also grows with the difficulty of the problem: it's usually well under
# 50 MB, with internal caps bounding it to roughly 250 MB for tables with up
# to ~20 columns.)
#
# alternative must be one of the following:
#   "two-sided": default, must be this if table is larger than 2x2.
#   "less": alt hypothesis is that table[0][0] is smaller than expected.
#   "greater": alt hypothesis is that table[0][0] is larger than expected.
cdef int _raise_pending_exception() except -1:
    # Propagates an exception which was raised by a signal handler during a
    # nogil computation (see fisher_check.h).
    return -1


cdef int _fisher_check_failure(const FisherPyCheckState* statep, double time_limit) except -1:
    # Called when Fisher{2,3}xkPEx() returns NaN.
    if statep.signalled:
        return _raise_pending_exception()
    if statep.timed_out:
        raise TimeoutError(f"exact computation exceeded time_limit ({time_limit:g} seconds); consider a larger time_limit")
    raise MemoryError()


def fisher_exact(list table, str alternative="two-sided", bint midp=0, bint logp=0, object time_limit=3600.0, object mem_limit=256):
    # Supports 2xk, 3xk, and larger tables with at most 8 nonempty rows or at
    # most 8 nonempty columns (alternative must be "two-sided" unless 2x2).
    # time_limit: maximum running time in seconds for tables larger than 2x3
    # (None or math.inf for no limit).  Running time is hard
    # to predict in advance for these tables, so TimeoutError is raised once
    # the limit is reached.  These computations can also be interrupted with
    # Ctrl-C (KeyboardInterrupt).
    # mem_limit: memory limit in MiB (default 256; None or math.inf for no
    # limit) for the network algorithm, used first on most 3xk tables, on 2xk
    # tables with at least 8 nonempty columns and small counts (total at most
    # 288, and at most 25 times the number of columns), and on all tables with at least 4 rows
    # and 4 columns.  It covers the algorithm's main workspace; small
    # allocations aren't counted, so memory use can exceed it slightly (by up
    # to ~5% in tests).  With many columns and moderate counts, a larger limit
    # can help a lot (e.g. many 2x10-2x32 tables with totals ~200-300 need a
    # limit of 256-512 MiB, and then take under a second instead of many
    # seconds to minutes).  If the limit would be exceeded, 2xk/3xk
    # computations fall back to the outward search, whose
    # memory use is bounded separately (usually well under 50 MiB, at most
    # ~250 MiB with up to ~20 columns); for larger tables, MemoryError is
    # raised.  Removing the limit (or setting it above the free physical
    # memory) is dangerous: on a hard table the network algorithm can consume
    # several GiB within seconds (well before a typical time_limit, and often
    # before you would notice and press Ctrl-C) until the system runs out of
    # memory, which can make the machine unresponsive, crash it, or get Python
    # or other processes killed.
    cdef double time_limit_d = INFINITY
    if time_limit is not None:
        time_limit_d = as_double(time_limit)
        if isnan(time_limit_d) or time_limit_d <= 0:
            raise ValueError("time_limit must be a positive number, math.inf, or None")
    cdef double mem_limit_d = INFINITY
    if mem_limit is not None:
        mem_limit_d = as_double(mem_limit)
        if isnan(mem_limit_d) or mem_limit_d <= 0:
            raise ValueError("mem_limit must be a positive number (MiB), math.inf, or None")
    # 0 = no limit
    cdef uint64_t mem_limit_bytes = 0
    if mem_limit_d * 1048576.0 < 1.8e19:
        mem_limit_bytes = <uint64_t>(mem_limit_d * 1048576.0)
        if mem_limit_bytes == 0:
            mem_limit_bytes = 1
    cdef FisherPyCheckState check_state
    cdef uint32_t nrow = len(table)
    if nrow < 2:
        raise RuntimeError("table has less than 2 rows.")
    cdef uint32_t ncol = len(table[0])
    cdef uint32_t row_idx
    for row_idx in range(1, nrow):
        if len(table[row_idx]) != ncol:
            raise RuntimeError("table rows have unequal lengths.")
    if ncol < 2:
        raise RuntimeError("table has less than 2 columns.")
    cdef int64_t m11 = table[0][0]
    cdef int64_t m12 = table[0][1]
    cdef int64_t m21 = table[1][0]
    cdef int64_t m22 = table[1][1]
    cdef int64_t total = m11 + m12 + m21 + m22
    if m11 < 0 or m12 < 0 or m21 < 0 or m22 < 0:
        raise RuntimeError("table entries must be nonnegative")
    if m11 >= (1LL << 52) or m12 >= (1LL << 52) or m21 >= (1LL << 52) or m22 >= (1LL << 52):
        raise RuntimeError("table entries must be <2^52")
    cdef bint m11_is_greater_alt = 0
    cdef double result
    if alternative != "two-sided":
        if nrow > 2 or ncol > 2:
            raise RuntimeError("alternative must be 'two-sided' for tables larger than 2x2.")
        if total >= (1LL << 52):
            raise RuntimeError("2x2 table entries must sum to <2^52")
        m11_is_greater_alt = (alternative == "greater")
        if alternative != "less" and not m11_is_greater_alt:
            raise RuntimeError("alternative is not in {'two-sided', 'less', 'greater'}.")
        return flush_if_denormal(PhyperApprox(m11, m12, m21, m22, m11_is_greater_alt, midp, logp))
    if nrow == 2 and ncol == 2:
        if total >= (1LL << 52):
            raise RuntimeError("2x2 table entries must sum to <2^52")
        result = Fisher22TwoSidedP(m11, m12, m21, m22, midp, logp)
        return flush_if_denormal(result)
    cdef int32_t m13
    cdef int32_t m23
    cdef uint32_t k
    cdef uint32_t idx
    cdef int64_t a
    cdef int64_t b
    cdef int32_t* obs_buf
    cdef uint32_t rxc_status = 0
    # When logp isn't requested, the return value is flushed to zero whenever
    # it's < DBL_MIN.  So we can let the 2xk/3xk functions return early (with
    # an upper bound) when they can cheaply determine that the log-p-value is
    # below a cutoff slightly smaller than ln(DBL_MIN); the result is
    # unchanged.  (ln_p_cutoff is always a natural log.)
    cdef double ln_p_cutoff = -DBL_MAX if logp else (log(DBL_MIN) - 1e-9)
    if (nrow == 2 and ncol == 3) or (nrow == 3 and ncol == 2):
        if nrow == 2:
            m13 = table[0][2]
            m23 = table[1][2]
        else:
            m12, m21 = m21, m12
            m13 = table[2][0]
            m23 = table[2][1]
        total += <int64_t>(m13) + <int64_t>(m23)
        if m13 < 0 or m23 < 0 or total > 0x7fffffff:
            raise RuntimeError(f"{nrow}x{ncol} table entries must be nonnegative and sum to <2^31")
        with nogil:
            result = Fisher23P(m11, m12, m13, m21, m22, m23, midp, logp)
    elif nrow == 2 or ncol == 2:
        k = ncol if nrow == 2 else nrow
        obs_buf = <int32_t*>malloc(2 * k * sizeof(int32_t))
        if not obs_buf:
            raise MemoryError()
        try:
            total = 0
            for idx in range(k):
                if nrow == 2:
                    a = table[0][idx]
                    b = table[1][idx]
                else:
                    a = table[idx][0]
                    b = table[idx][1]
                if a < 0 or b < 0 or a > 0x7fffffff or b > 0x7fffffff:
                    raise RuntimeError(f"{nrow}x{ncol} table entries must be nonnegative and sum to <2^31")
                total += a + b
                obs_buf[idx] = <int32_t>a
                obs_buf[k + idx] = <int32_t>b
            if total > 0x7fffffff:
                raise RuntimeError(f"{nrow}x{ncol} table entries must be nonnegative and sum to <2^31")
            FisherPyCheckInit(time_limit_d, &check_state)
            with nogil:
                result = Fisher2xkPEx(obs_buf, k, midp, logp, ln_p_cutoff, mem_limit_bytes, FisherPyCheck, &check_state)
        finally:
            free(obs_buf)
        if result != result:
            _fisher_check_failure(&check_state, time_limit_d)
    elif nrow == 3 or ncol == 3:
        k = ncol if nrow == 3 else nrow
        obs_buf = <int32_t*>malloc(3 * k * sizeof(int32_t))
        if not obs_buf:
            raise MemoryError()
        try:
            total = 0
            for idx in range(k):
                for row_idx in range(3):
                    a = table[row_idx][idx] if nrow == 3 else table[idx][row_idx]
                    if a < 0 or a > 0x7fffffff:
                        raise RuntimeError(f"{nrow}x{ncol} table entries must be nonnegative and sum to <2^31")
                    total += a
                    obs_buf[row_idx * k + idx] = <int32_t>a
            if total > 0x7fffffff:
                raise RuntimeError(f"{nrow}x{ncol} table entries must be nonnegative and sum to <2^31")
            FisherPyCheckInit(time_limit_d, &check_state)
            with nogil:
                result = Fisher3xkPEx(obs_buf, k, midp, logp, ln_p_cutoff, mem_limit_bytes, FisherPyCheck, &check_state)
        finally:
            free(obs_buf)
        if result != result:
            _fisher_check_failure(&check_state, time_limit_d)
    else:
        # 4+ rows and columns: network algorithm (at most 8 nonempty rows or
        # columns).
        obs_buf = <int32_t*>malloc(nrow * ncol * sizeof(int32_t))
        if not obs_buf:
            raise MemoryError()
        try:
            total = 0
            for row_idx in range(nrow):
                for idx in range(ncol):
                    a = table[row_idx][idx]
                    if a < 0 or a > 0x7fffffff:
                        raise RuntimeError(f"{nrow}x{ncol} table entries must be nonnegative and sum to <2^31")
                    total += a
                    obs_buf[row_idx * ncol + idx] = <int32_t>a
            if total > 0x7fffffff:
                raise RuntimeError(f"{nrow}x{ncol} table entries must be nonnegative and sum to <2^31")
            FisherPyCheckInit(time_limit_d, &check_state)
            with nogil:
                result = FisherRxcPEx(obs_buf, nrow, ncol, midp, logp, ln_p_cutoff, mem_limit_bytes, FisherPyCheck, &check_state, &rxc_status)
        finally:
            free(obs_buf)
        if result != result:
            if rxc_status == kFisherRxcMemLimit:
                raise MemoryError(f"network algorithm workspace would exceed mem_limit ({mem_limit_d:g} MiB); consider a larger mem_limit")
            if rxc_status == kFisherRxcUnsupported:
                raise RuntimeError("tables with more than 8 nonempty rows and more than 8 nonempty columns are not currently supported")
            _fisher_check_failure(&check_state, time_limit_d)
    if logp:
        return result
    return flush_if_denormal(result)


# Point estimate provided by R fisher.test.
def cond_odds_ratio(int64_t m11, int64_t m12, int64_t m21, int64_t m22):
    if m11 < 0 or m12 < 0 or m21 < 0 or m22 < 0:
        raise RuntimeError("table entries must be nonnegative")
    if m11 >= (1LL << 52) or m12 >= (1LL << 52) or m21 >= (1LL << 52) or m22 >= (1LL << 52):
        raise RuntimeError("table entries must be <2^52")
    cdef int64_t total = m11 + m12 + m21 + m22
    if total >= (1LL << 52):
        raise RuntimeError("table entries must sum to <2^52")
    return Fisher22OddsRatio(m11, m12, m21, m22)


# CI provided by R fisher.test.
def cond_odds_ratio_ci(int64_t m11, int64_t m12, int64_t m21, int64_t m22, double low=0.025, double high=0.975):
    if m11 < 0 or m12 < 0 or m21 < 0 or m22 < 0:
        raise RuntimeError("table entries must be nonnegative")
    if m11 >= (1LL << 52) or m12 >= (1LL << 52) or m21 >= (1LL << 52) or m22 >= (1LL << 52):
        raise RuntimeError("table entries must be <2^52")
    cdef int64_t total = m11 + m12 + m21 + m22
    if total >= (1LL << 52):
        raise RuntimeError("table entries must sum to <2^52")
    if isnan(low) or isnan(high):
        raise RuntimeError("low and high must be 0, 1, or in [2^{-24}, 1 - 2^{-24}].")
    if low > high:
        raise RuntimeError("low can't be greater than high")
    if ((low < 0.5**24) and (low != 0.0)) or ((low > 1 - 0.5**24) and (low != 1.0)) or ((high < 0.5**24) and (high != 0.0)) or ((high > 1 - 0.5**24) and (high != 1.0)):
        raise RuntimeError("low and high must be 0, 1, or in [2^{-24}, 1 - 2^{-24}].")
    cdef double low_result
    cdef double high_result
    Fisher22OddsRatioCI(m11, m12, m21, m22, low, high, &low_result, &high_result)
    return (low_result, high_result)


cdef double HWE_exact_2sided_internal(int32_t hom1, int32_t hets, int32_t hom2, bint midp, bint logp) except? 2.0:
    cdef int64_t total = <int64_t>(hom1) + <int64_t>(hets) + <int64_t>(hom2)
    if hom1 < 0 or hets < 0 or hom2 < 0 or total > 0x7fffffff:
        raise RuntimeError("hom1, hets and hom2 must be nonnegative and sum to <2^31")
    cdef bint hets_is_greater_alt = 0
    cdef double ln_result = HweLnP(hets, hom1, hom2, midp)
    if logp:
        return ln_result
    return exp_flush(ln_result)

# "HWE" is short for Hardy-Weinberg Equilibrium.
#
# hom1, hets, and hom2 must be nonnegative, and add up to <2^31.
#
# alternative="less" and alternative="greater" refer to the heterozygote count.
# (alternative="greater" has more practical value in identifying
# variant-calling errors without throwing out variants affected by the Wahlund
# effect.)  These one-sided tests are not implemented yet.
#
# Variants with k>2 alleles can be evaluated with k one-vs.-rest tests.
def HWE_exact(int32_t hom1, int32_t hets, int32_t hom2, str alternative="two-sided", bint midp=0, bint logp=0):
    if alternative == "two-sided":
        return HWE_exact_2sided_internal(hom1, hets, hom2, midp, logp)
    cdef bint hets_is_greater_alt = (alternative == "greater")
    if alternative != "less" and not hets_is_greater_alt:
        raise RuntimeError("alternative is not in {'two-sided', 'less', 'greater'}.")
    raise RuntimeError("one-sided tests not implemented yet")

def snphwe(int32_t hets, int32_t hom1, int32_t hom2, bint midp=0, bint logp=0):
    return HWE_exact_2sided_internal(hom1, hets, hom2, midp, logp)


def erfcx(double x):
    return erfcx_ddr(ddr_maked(x)).x[0]
