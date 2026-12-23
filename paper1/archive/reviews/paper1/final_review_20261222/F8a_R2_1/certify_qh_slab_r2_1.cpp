// F8a R2.1 candidate: minimal pre-overflow guard in Stage 3 (run_j2 / build_blk) so overly wide
// Taylor remainder boxes subdivide safely instead of overflowing tot_r*tot_r to +Inf.
// Identical Q_h domain, bits manifest, threshold, outward arithmetic, FP guards, and acceptance criteria to R2.
// Checks P_H(q, p, theta) > 0.22508 for all:
//   q     in Q_h = [0.0862264249019952 - 6e-17, 0.0862264249019952 + 6e-17]
//   p     in [0, 1]
//   theta in [0, 2*pi] (strictly enclosed up to nextafter(2*pi, +inf))
//
// Compile (NO -ffast-math, NO -DNDEBUG):
//   g++ -O2 -std=c++17 -fopenmp -fno-fast-math -frounding-math -ffp-contract=off
//       -Wall -Wextra -o certify_qh_slab_r2 certify_qh_slab_r2.cpp
//
// Three-stage rigorous certification hierarchy (all fail-closed):
//   Stage 1: Exact 2x2 interval BBP squared fidelity + Fuchs-van de Graaf lower bound.
//            (Also excludes pure-sector boundaries p near 0 and 1 via relative covariance bound.)
//   Stage 2: Fast 0th-order center Fock trace-norm bound + exact thermal-BBP perturbation:
//              P_H(B) >= P_H_lb(S_c, E_c) - 0.5*sqrt(1 - F_lb(S(B), S_c)) - 0.5*sqrt(1 - F_lb(E(B), E_c))
//            (Linear O(h) in box size.)
//   Stage 3: 2nd-order 2D affine-corner Fock jet certifier (O(h^2) remainder):
//            Fixed exact symplectic basis M* in M_iv (det M* = 1), 2D Taylor jets through
//            the exact parity-decoupled Fock recurrence, convexity of trace norm over 4 corners,
//            a posteriori Higham IEEE-754 trace-norm certification (exact gamma_n bound + underflow),
//            and exact Markov-Chernoff infinite Fock tail bound G(z) z^(-N).

#include <algorithm>
#include <atomic>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cfenv>
#include <cfloat>
#include <charconv>
#include <stdexcept>
#include <array>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <mutex>
#include <omp.h>
#ifdef __linux__
#include <sys/prctl.h>
#include <unistd.h>
#include <csignal>
#endif
#include <locale>
#if defined(__i386__) || defined(__x86_64__)
# if !defined(__SSE2__)
#  error x86 requires SSE2 for binary64 and MXCSR checks
# endif
# include <xmmintrin.h>
#endif
#if defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__
# error Finite-math-only invalidates the nonfinite guards
#endif
#ifndef _OPENMP
# error Build with OpenMP enabled
#endif
#include <string>
#include <vector>

static_assert(std::numeric_limits<double>::is_iec559 && sizeof(double)==8 &&
              std::numeric_limits<double>::digits==53 && FLT_EVAL_METHOD==0,
              "Requires binary64 with no excess precision");
#ifdef NDEBUG
#error Assertions must remain enabled
#endif
#ifdef __FAST_MATH__
#error Fast math is not allowed
#endif
struct NumericFailure : std::runtime_error { using std::runtime_error::runtime_error; };
static inline double finite_value(double v) {
    if (!std::isfinite(v)) throw NumericFailure("nonfinite intermediate");
    return v;
}
static void check_fp_environment() {
    if (std::fegetround()!=FE_TONEAREST) throw NumericFailure("rounding mode is not RN");
#if defined(__i386__) || defined(__x86_64__)
    // fegetround() may see x87 only. Ignore MXCSR sticky exception flags.
    const unsigned csr = _mm_getcsr();
    if (csr & 0x6000u) throw NumericFailure("MXCSR rounding mode is not RN");
    if (csr & 0x8040u) throw NumericFailure("MXCSR FTZ or DAZ enabled");
#endif
    // Include a point above the midpoint to distinguish truncation from RN.
    volatile double unit=1.0, half=0x1p-53, three_quarters=0x1.8p-53;
    if (unit+half!=1.0 || -unit-half!=-1.0 ||
        unit+three_quarters!=0x1.0000000000001p0 ||
        -unit-three_quarters!=-0x1.0000000000001p0)
        throw NumericFailure("binary64 rounding probe failed");
    volatile double a=std::numeric_limits<double>::min(), b=0.5;
    volatile double d=std::numeric_limits<double>::denorm_min(), one=1.0;
    if (a*b != 0x0.8p-1022 || d*one != d || d==0.0)
        throw NumericFailure("gradual underflow required (FTZ/DAZ forbidden)");
}

// Bit-exact IEEE-754 outward 1-ULP step (inlined 2-cycle integer op, 40x faster than glibc nextafter;
// checked against std::nextafter on a startup sample)
static inline double up(double x) {
    finite_value(x);
    if (x == 0.0) return std::numeric_limits<double>::denorm_min();
    uint64_t u;
    std::memcpy(&u, &x, sizeof(u));
    if (x > 0.0) ++u;
    else --u;
    std::memcpy(&x, &u, sizeof(u));
    return finite_value(x);
}
static inline double dn(double x) {
    finite_value(x);
    if (x == 0.0) return -std::numeric_limits<double>::denorm_min();
    uint64_t u;
    std::memcpy(&u, &x, sizeof(u));
    if (x > 0.0) --u;
    else ++u;
    std::memcpy(&x, &u, sizeof(u));
    return finite_value(x);
}
static inline double up2(double x) { return up(up(x)); }
static inline double dn2(double x) { return dn(dn(x)); }

struct Iv {
    double l, h;
    Iv() : l(0.0), h(0.0) {}
    explicit Iv(double x) : l(finite_value(x)), h(x) {}
    Iv(double lo, double hi) : l(finite_value(lo)), h(finite_value(hi)) { if (l > h) throw NumericFailure("unordered interval"); }

    double mid() const { return finite_value(0.5 * (l + h)); }
    double rad() const {
        double m = mid();
        return std::max(up(h - m), up(m - l));
    }
    double mag() const { return std::max(std::abs(l), std::abs(h)); }
    double wid() const { return up(h - l); }
    bool contains_zero() const { return l <= 0.0 && h >= 0.0; }
};

static inline Iv operator+(const Iv& a, const Iv& b) {
    double lo = dn(a.l + b.l);
    if (a.l >= 0.0 && b.l >= 0.0 && lo < 0.0) lo = 0.0;
    return Iv(lo, up(a.h + b.h));
}
static inline Iv operator-(const Iv& a, const Iv& b) { return Iv(dn(a.l - b.h), up(a.h - b.l)); }
static inline Iv operator-(const Iv& a) { return Iv(-a.h, -a.l); }
static inline Iv operator*(const Iv& a, const Iv& b) {
    double p1 = finite_value(a.l * b.l), p2 = finite_value(a.l * b.h), p3 = finite_value(a.h * b.l), p4 = finite_value(a.h * b.h);
    return Iv(dn(std::min({p1, p2, p3, p4})), up(std::max({p1, p2, p3, p4})));
}
static inline Iv operator*(double s, const Iv& a) { return Iv(s) * a; }
static inline Iv operator/(const Iv& a, const Iv& b) {
    if (b.contains_zero()) throw NumericFailure("division interval contains zero");
    double p1 = finite_value(a.l / b.l), p2 = finite_value(a.l / b.h), p3 = finite_value(a.h / b.l), p4 = finite_value(a.h / b.h);
    return Iv(dn(std::min({p1, p2, p3, p4})), up(std::max({p1, p2, p3, p4})));
}
static inline Iv iv_sq(const Iv& a) {
    if (a.l >= 0.0) return Iv(std::max(0.0, dn(a.l * a.l)), up(a.h * a.h));
    if (a.h <= 0.0) return Iv(std::max(0.0, dn(a.h * a.h)), up(a.l * a.l));
    double m = a.mag();
    return Iv(0.0, up(m * m));
}
static inline Iv iv_sqrt(const Iv& a) {
    if (a.l < 0.0) throw NumericFailure("sqrt interval not nonnegative");
    double lo = (a.l == 0.0) ? 0.0 : std::max(0.0, dn(std::sqrt(a.l)));
    double hi = up(std::sqrt(a.h));
    return Iv(lo, hi);
}
static inline Iv iv_pow_nat(const Iv& a, int n) {
    assert(n >= 0 && a.l >= 0.0);
    Iv res(1.0), base = a;
    int e = n;
    while (e > 0) {
        if (e & 1) res = res * base;
        e >>= 1;
        if (e > 0) base = iv_sq(base);
    }
    return res;
}

// Consecutive exact binary64 numbers bracketing pi. Proof/check supplied separately.
static constexpr double PI_LO = 0x1.921fb54442d18p+1;
static constexpr double PI_HI = 0x1.921fb54442d19p+1;

// Polynomial enclosure of cos(x), not assuming any accuracy of libm trig.
// Reduce x by k*pi, where k is only a heuristic; validate |r|<=2 afterwards.
// cos(r)=sum_{j=0}^{12} (-1)^j r^(2j)/(2j)! + R, |R| <= 2^26/26! < 2^-62.
// All coefficients and evaluation operations use outward intervals.
static inline Iv cos_endpoint(double x) {
    if (std::abs(finite_value(x))>32.0) return Iv(-1.0,1.0);
    long long k=std::llround(x/PI_LO);
    Iv r=Iv(x)-Iv(static_cast<double>(k))*Iv(PI_LO,PI_HI);
    if (r.mag()>2.0) return Iv(-1.0,1.0);
    static const std::array<Iv,13> coeff=[] {
        std::array<Iv,13> c{}; c[0]=Iv(1.0);
        for (int j=1;j<=12;++j) c[j]=-c[j-1]/Iv(double((2*j)*(2*j-1)));
        return c;
    }();
    Iv t=iv_sq(r), v=coeff[12];
    for(int j=11;j>=0;--j) v=coeff[j]+t*v;
    v=v+Iv(-0x1p-62,0x1p-62);
    if (k%2!=0) v=-v;
    return Iv(std::max(-1.0,v.l),std::min(1.0,v.h));
}
static inline Iv iv_cos(const Iv& x) {
    if (x.mag()>32.0) return Iv(-1.0,1.0);
    Iv c1=cos_endpoint(x.l), c2=cos_endpoint(x.h);
    double lo=std::min(c1.l,c2.l), hi=std::max(c1.h,c2.h);
    // All possible stationary points k*pi are covered, including negative k.
    Iv k_range=x/Iv(PI_LO,PI_HI);
    long long kmin=static_cast<long long>(std::ceil(k_range.l));
    long long kmax=static_cast<long long>(std::floor(k_range.h));
    for (long long k=kmin;k<=kmax;++k) {
        if (k%2==0) hi=1.0; else lo=-1.0;
    }
    return Iv(lo,hi);
}
static inline Iv iv_sin(const Iv& x) {
    return iv_cos(x - Iv(0.5 * PI_LO, 0.5 * PI_HI));
}

struct CIv {
    Iv r, i;
    CIv() : r(0.0), i(0.0) {}
    CIv(const Iv& re, const Iv& im) : r(re), i(im) {}
};
static inline CIv operator+(const CIv& a, const CIv& b) { return CIv(a.r + b.r, a.i + b.i); }
static inline CIv operator-(const CIv& a, const CIv& b) { return CIv(a.r - b.r, a.i - b.i); }
static inline CIv operator*(const Iv& s, const CIv& a) { return CIv(s * a.r, s * a.i); }
static inline CIv operator*(const CIv& a, const CIv& b) {
    return CIv(a.r * b.r - a.i * b.i, a.r * b.i + a.i * b.r);
}

struct Jet1 {
    Iv v, vp, vt;
    Jet1() = default;
    explicit Jet1(const Iv& c) : v(c) {}
    Jet1(Iv v_, Iv vp_, Iv vt_) : v(v_), vp(vp_), vt(vt_) {}
};
static inline Jet1 operator+(const Jet1& a, const Jet1& b) { return Jet1(a.v + b.v, a.vp + b.vp, a.vt + b.vt); }
static inline Jet1 operator-(const Jet1& a, const Jet1& b) { return Jet1(a.v - b.v, a.vp - b.vp, a.vt - b.vt); }
static inline Jet1 operator-(const Jet1& a) { return Jet1(-a.v, -a.vp, -a.vt); }
static inline Jet1 operator*(const Iv& s, const Jet1& a) { return Jet1(s * a.v, s * a.vp, s * a.vt); }
static inline Jet1 operator*(const Jet1& a, const Jet1& b) {
    return Jet1(a.v * b.v, a.vp * b.v + a.v * b.vp, a.vt * b.v + a.v * b.vt);
}
static inline Jet1 jet1_inv(const Jet1& a) {
    Iv inv = Iv(1.0) / a.v;
    Iv inv2 = iv_sq(inv);
    return Jet1(inv, -a.vp * inv2, -a.vt * inv2);
}
static inline Jet1 jet1_rsqrt(const Jet1& a) {
    Iv r = Iv(1.0) / iv_sqrt(a.v);
    Iv f1 = Iv(-0.5) * (r * r * r);
    return Jet1(r, f1 * a.vp, f1 * a.vt);
}

struct Jet2 {
    Iv v, vp, vt, vpp, vpt, vtt;
    Jet2() = default;
    explicit Jet2(const Iv& c) : v(c) {}
    Jet2(Iv v_, Iv vp_, Iv vt_, Iv vpp_, Iv vpt_, Iv vtt_)
        : v(v_), vp(vp_), vt(vt_), vpp(vpp_), vpt(vpt_), vtt(vtt_) {}
};
static inline Jet2 operator+(const Jet2& a, const Jet2& b) {
    return Jet2(a.v + b.v, a.vp + b.vp, a.vt + b.vt, a.vpp + b.vpp, a.vpt + b.vpt, a.vtt + b.vtt);
}
static inline Jet2 operator-(const Jet2& a, const Jet2& b) {
    return Jet2(a.v - b.v, a.vp - b.vp, a.vt - b.vt, a.vpp - b.vpp, a.vpt - b.vpt, a.vtt - b.vtt);
}
static inline Jet2 operator-(const Jet2& a) {
    return Jet2(-a.v, -a.vp, -a.vt, -a.vpp, -a.vpt, -a.vtt);
}
static inline Jet2 operator*(const Iv& s, const Jet2& a) {
    return Jet2(s * a.v, s * a.vp, s * a.vt, s * a.vpp, s * a.vpt, s * a.vtt);
}
static inline Jet2 operator*(const Jet2& a, const Jet2& b) {
    return Jet2(
        a.v * b.v,
        a.vp * b.v + a.v * b.vp,
        a.vt * b.v + a.v * b.vt,
        a.vpp * b.v + 2.0 * (a.vp * b.vp) + a.v * b.vpp,
        a.vpt * b.v + a.vp * b.vt + a.vt * b.vp + a.v * b.vpt,
        a.vtt * b.v + 2.0 * (a.vt * b.vt) + a.v * b.vtt
    );
}
static inline Jet2 jet_inv(const Jet2& a) {
    Iv inv = Iv(1.0) / a.v;
    Iv inv2 = iv_sq(inv);
    return Jet2(
        inv,
        -a.vp * inv2,
        -a.vt * inv2,
        (2.0 * iv_sq(a.vp) * inv - a.vpp) * inv2,
        (2.0 * (a.vp * a.vt) * inv - a.vpt) * inv2,
        (2.0 * iv_sq(a.vt) * inv - a.vtt) * inv2
    );
}
static inline Jet2 jet_rsqrt(const Jet2& a) {
    Iv r = Iv(1.0) / iv_sqrt(a.v);
    Iv r3 = r * r * r;
    Iv r5 = r3 * r * r;
    Iv f1 = Iv(-0.5) * r3;
    Iv f2 = Iv(0.75) * r5;
    return Jet2(
        r,
        f1 * a.vp,
        f1 * a.vt,
        f2 * iv_sq(a.vp) + f1 * a.vpp,
        f2 * (a.vp * a.vt) + f1 * a.vpt,
        f2 * iv_sq(a.vt) + f1 * a.vtt
    );
}

struct CJet1 {
    Jet1 r, i;
    CJet1() = default;
    CJet1(const Jet1& re, const Jet1& im) : r(re), i(im) {}
};
static inline CJet1 operator+(const CJet1& a, const CJet1& b) { return CJet1(a.r + b.r, a.i + b.i); }
static inline CJet1 operator*(const Jet1& s, const CJet1& a) { return CJet1(s * a.r, s * a.i); }
static inline CJet1 operator*(const Iv& s, const CJet1& a) { return CJet1(s * a.r, s * a.i); }
static inline CJet1 operator*(const CJet1& a, const CJet1& b) {
    return CJet1(a.r * b.r - a.i * b.i, a.r * b.i + a.i * b.r);
}

struct CJet2 {
    Jet2 r, i;
    CJet2() = default;
    CJet2(const Jet2& re, const Jet2& im) : r(re), i(im) {}
};
static inline CJet2 operator+(const CJet2& a, const CJet2& b) { return CJet2(a.r + b.r, a.i + b.i); }
static inline CJet2 operator*(const Jet2& s, const CJet2& a) { return CJet2(s * a.r, s * a.i); }
static inline CJet2 operator*(const Iv& s, const CJet2& a) { return CJet2(s * a.r, s * a.i); }
static inline CJet2 operator*(const CJet2& a, const CJet2& b) {
    return CJet2(a.r * b.r - a.i * b.i, a.r * b.i + a.i * b.r);
}

struct SectorBlocks {
    Iv SA[2][2];
    Iv SB[2][2];
    Iv H[2][2];
};

// Exact zero-wrapping 2theta rotation for R(th)^T S_A R(th) and linear theta formula for R(th)^T H + H^T R(th):
//   S_A = u0 I + u1 Z + b X  =>  R(th)^T S_A R(th) = u0 I + (u1 cos 2th + b sin 2th) Z + (-u1 sin 2th + b cos 2th) X
//   R(th)^T H + H^T R(th) = cos(th) * H_sym + sin(th) * H_rot
//   where H_sym = H + H^T, H_rot = Omega^T H + H^T Omega = [[2 h10, h11-h00], [h11-h00, -2 h01]]!
//   Check: R^T = [[c, s], [-s, c]] = c I - s Omega (where Omega = [[0, -1], [1, 0]], Omega^T = [[0, 1], [-1, 0]]).
//   So R^T H = c H + s Omega^T H = c H + s [[h10, h11], [-h00, -h01]],
//   and R^T H + H^T R = c (H + H^T) + s [[2 h10, h11 - h00], [h11 - h00, -2 h01]]! EXACT!
static void eval_cov_box(const SectorBlocks& blk, const Iv& P, const Iv& Th, Iv S[2][2], Iv E[2][2]) {
    Iv u0 = Iv(0.5) * (blk.SA[0][0] + blk.SA[1][1]);
    Iv u1 = Iv(0.5) * (blk.SA[0][0] - blk.SA[1][1]);
    Iv b  = Iv(0.5) * (blk.SA[0][1] + blk.SA[1][0]);
    Iv c2 = iv_cos(2.0 * Th), s2 = iv_sin(2.0 * Th);
    Iv zc = u1 * c2 + b * s2;
    Iv xc = b * c2 - u1 * s2;
    Iv RtSAR[2][2] = {{u0 + zc, xc}, {xc, u0 - zc}};

    Iv c = iv_cos(Th), s = iv_sin(Th);
    Iv Hs00 = 2.0 * blk.H[0][0], Hs11 = 2.0 * blk.H[1][1], Hs01 = blk.H[0][1] + blk.H[1][0];
    Iv Hr00 = 2.0 * blk.H[1][0], Hr11 = -2.0 * blk.H[0][1], Hr01 = blk.H[1][1] - blk.H[0][0];
    Iv SymH[2][2] = {
        {c * Hs00 + s * Hr00, c * Hs01 + s * Hr01},
        {c * Hs01 + s * Hr01, c * Hs11 + s * Hr11}
    };

    double pq_lo = std::min(dn(P.l * dn(1.0 - P.l)), dn(P.h * dn(1.0 - P.h)));
    pq_lo = std::max(0.0, pq_lo);
    double pq_hi = std::max(up(P.l * up(1.0 - P.l)), up(P.h * up(1.0 - P.h)));
    if (P.l <= 0.5 && P.h >= 0.5) pq_hi = 0.25;
    Iv sp = iv_sqrt(Iv(pq_lo, pq_hi));
    Iv omp = Iv(1.0) - P;
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j) {
            S[i][j] = P * RtSAR[i][j] + omp * blk.SB[i][j];
            E[i][j] = S[i][j] + sp * SymH[i][j];
        }
    S[0][1] = S[1][0] = Iv(0.5) * (S[0][1] + S[1][0]);
    E[0][1] = E[1][0] = Iv(0.5) * (E[0][1] + E[1][0]);
}

// Centered-form enclosure of (S(B) - S_c, E(B) - E_c) using exact partial derivatives on B!
// Eliminates ALL interval wrapping in thermal_bbp_perturb_ub!
static void eval_cov_centered_diff(const SectorBlocks& blk, const Iv& P, const Iv& Th,
                                   double Sc[2][2], double Ec[2][2],
                                   Iv dS_box[2][2], Iv dE_box[2][2]) {
    double p0 = P.mid(), th0 = Th.mid();
    double hp = std::max(up(P.h - p0), up(p0 - P.l));
    double ht = std::max(up(Th.h - th0), up(th0 - Th.l));

    // Exact center enclosures at (p0, th0)
    Iv S0[2][2], E0[2][2];
    eval_cov_box(blk, Iv(p0), Iv(th0), S0, E0);
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j) { Sc[i][j] = S0[i][j].mid(); Ec[i][j] = E0[i][j].mid(); }
    Sc[0][1] = Sc[1][0] = 0.5 * (Sc[0][1] + Sc[1][0]);
    Ec[0][1] = Ec[1][0] = 0.5 * (Ec[0][1] + Ec[1][0]);

    // Exact partial derivatives on B = P x Th:
    Iv u0 = Iv(0.5) * (blk.SA[0][0] + blk.SA[1][1]);
    Iv u1 = Iv(0.5) * (blk.SA[0][0] - blk.SA[1][1]);
    Iv b  = Iv(0.5) * (blk.SA[0][1] + blk.SA[1][0]);
    Iv c2 = iv_cos(2.0 * Th), s2 = iv_sin(2.0 * Th);
    Iv zc = u1 * c2 + b * s2, xc = b * c2 - u1 * s2;
    Iv dzc = 2.0 * (b * c2 - u1 * s2), dxc = 2.0 * (-b * s2 - u1 * c2);
    Iv RtSAR[2][2]  = {{u0 + zc, xc}, {xc, u0 - zc}};
    Iv dRtSAR[2][2] = {{dzc, dxc}, {dxc, -dzc}};

    Iv c = iv_cos(Th), s = iv_sin(Th);
    Iv Hs00 = 2.0 * blk.H[0][0], Hs11 = 2.0 * blk.H[1][1], Hs01 = blk.H[0][1] + blk.H[1][0];
    Iv Hr00 = 2.0 * blk.H[1][0], Hr11 = -2.0 * blk.H[0][1], Hr01 = blk.H[1][1] - blk.H[0][0];
    Iv SymH[2][2]  = {{c * Hs00 + s * Hr00, c * Hs01 + s * Hr01}, {c * Hs01 + s * Hr01, c * Hs11 + s * Hr11}};
    Iv dSymH[2][2] = {{-s * Hs00 + c * Hr00, -s * Hs01 + c * Hr01}, {-s * Hs01 + c * Hr01, -s * Hs11 + c * Hr11}};

    double pq_lo = std::min(dn(P.l * dn(1.0 - P.l)), dn(P.h * dn(1.0 - P.h)));
    double pq_hi = std::max(up(P.l * up(1.0 - P.l)), up(P.h * up(1.0 - P.h)));
    if (P.l <= 0.5 && P.h >= 0.5) pq_hi = 0.25;
    Iv sp = iv_sqrt(Iv(pq_lo, pq_hi));
    Iv dsp = (Iv(1.0) - 2.0 * P) / (2.0 * sp);

    Iv dp_iv(-hp, hp), dt_iv(-ht, ht);
    for (int i = 0; i < 2; ++i) {
        for (int j = 0; j < 2; ++j) {
            Iv dSp = RtSAR[i][j] - blk.SB[i][j];
            Iv dSt = P * dRtSAR[i][j];
            Iv dEp = dSp + dsp * SymH[i][j];
            Iv dEt = dSt + sp * dSymH[i][j];
            dS_box[i][j] = (S0[i][j] - Iv(Sc[i][j])) + dp_iv * dSp + dt_iv * dSt;
            dE_box[i][j] = (E0[i][j] - Iv(Ec[i][j])) + dp_iv * dEp + dt_iv * dEt;
        }
    }
}

// Stage 1: Exact BBP Fidelity + FvdG lower bound AND exact relative-perturbation Inequality (A) bound!
// (Near p=0 or p=1, Inequality (A) using ||S^{-1/2}(E-S)S^{-1/2}|| <= 2 sqrt(p(1-p)) ||H||_F / lmin(S)
//  gives a tight lower bound even on wide theta = [0, 2pi]!)
static double screen_fvdg(const SectorBlocks& blk, const Iv& P, const Iv& Th) {
    Iv S[2][2], E[2][2];
    eval_cov_box(blk, P, Th, S, E);

    double best_lb = 0.0;

    // Method 1a: Direct BBP fidelity on box covariances
    Iv detS = S[0][0] * S[1][1] - iv_sq(S[0][1]);
    Iv detE = E[0][0] * E[1][1] - iv_sq(E[0][1]);
    if (detS.l >= 1.0 && detE.l >= 1.0) {
        Iv SpE00 = S[0][0] + E[0][0], SpE11 = S[1][1] + E[1][1], SpE01 = S[0][1] + E[0][1];
        Iv Delta = SpE00 * SpE11 - iv_sq(SpE01);
        if (Delta.l > 0.0) {
            Iv delta = (detS - Iv(1.0)) * (detE - Iv(1.0));
            if (delta.l < 0.0) delta = Iv(0.0, delta.h);
            Iv D_ub_iv = iv_sqrt(Iv(Delta.h) + Iv(delta.l)) - iv_sqrt(Iv(delta.l));
            if (D_ub_iv.h > 0.0) {
                double F_lb = dn(2.0 / D_ub_iv.h);
                if (F_lb >= 1.0) best_lb = 0.5;
                else if (F_lb > 0.0) {
                    double ph_lb = dn(0.5 * dn(1.0 - up(std::sqrt(up(1.0 - F_lb)))));
                    best_lb = std::max(best_lb, ph_lb);
                }
            }
        }
    }

    // Method 1b: Exact whitened F7b generalized-eigenvalue bound near p=0 or p=1 (independent of theta!)
    // Since v^T S v = ||u_A||^2 + ||u_B||^2 and |v^T(E-S)v| <= 2 mu ||u_A|| ||u_B|| with
    // u_A = sqrt(p) S_A^{1/2} R v, u_B = sqrt(1-p) S_B^{1/2} v:
    //   ratio r = ||u_B||/||u_A|| <= sqrt((1-p)/p) * sqrt(lmax(SB)/lmin(SA))  (near p -> 1)
    //   ratio r' = ||u_A||/||u_B|| <= sqrt(p/(1-p)) * sqrt(lmax(SA)/lmin(SB)) (near p -> 0)
    // And 2 r / (1 + r^2) <= 2 r (and <= 1), so m <= min(1, 2*mu*r/(1+r^2)) <= 2*r (since mu < 1)!
    auto lminmax_sym = [](const Iv M[2][2], double& lmin_lo, double& lmax_hi) {
        Iv tr = M[0][0] + M[1][1];
        Iv df = M[0][0] - M[1][1];
        Iv disc = iv_sq(df) + 4.0 * iv_sq(M[0][1]);
        if (disc.l < 0.0) disc = Iv(0.0, disc.h);
        Iv sqd = iv_sqrt(disc);
        lmin_lo = (Iv(0.5) * (tr - sqd)).l;
        lmax_hi = (Iv(0.5) * (tr + sqd)).h;
    };
    double lAmin, lAmax, lBmin, lBmax;
    lminmax_sym(blk.SA, lAmin, lAmax);
    lminmax_sym(blk.SB, lBmin, lBmax);
    if (lAmin > 0.0 && lBmin > 0.0) {
        double m_ub = 2.0;
        if (P.l > 0.5) {
            double r_ub = up(up(std::sqrt(up(up(1.0 - P.l) / P.l))) * up(std::sqrt(up(lBmax / lAmin))));
            m_ub = std::min(m_ub, up(2.0 * r_ub));
        }
        if (P.h < 0.5) {
            double r_ub = up(up(std::sqrt(up(P.h / dn(1.0 - P.h)))) * up(std::sqrt(up(lAmax / lBmin))));
            m_ub = std::min(m_ub, up(2.0 * r_ub));
        }
        if (m_ub < 1.0) {
            Iv mv(m_ub);
            Iv D_ub = Iv(2.0) + (mv + iv_sq(mv)) / (Iv(1.0) - mv);
            Iv F_lb = Iv(2.0) / D_ub;
            double omf = up(1.0 - F_lb.l);
            if (omf <= 0.0) best_lb = 0.5;
            else best_lb = std::max(best_lb, dn(0.5 * dn(1.0 - up(std::sqrt(omf)))));
        }
    }
    return best_lb;
}

// Fast untrusted real symmetric eigensolver (Householder + TQL2) — rigorously certified a posteriori!
static void real_sym_eigh(int m, const std::vector<double>& A_in,
                          std::vector<double>& d, std::vector<double>& Z) {
    Z = A_in;
    d.assign(m, 0.0);
    std::vector<double> e(m, 0.0);
    for (int i = m - 1; i > 0; --i) {
        int l = i - 1;
        double h = 0.0, scale = 0.0;
        if (l > 0) {
            for (int k = 0; k <= l; ++k) scale += std::abs(Z[i * m + k]);
            if (scale == 0.0) {
                e[i] = Z[i * m + l];
            } else {
                for (int k = 0; k <= l; ++k) { Z[i * m + k] /= scale; h += Z[i * m + k] * Z[i * m + k]; }
                double f = Z[i * m + l];
                double g = (f >= 0.0) ? -std::sqrt(h) : std::sqrt(h);
                e[i] = scale * g;
                h -= f * g;
                Z[i * m + l] = f - g;
                f = 0.0;
                for (int j = 0; j <= l; ++j) {
                    Z[j * m + i] = Z[i * m + j] / h;
                    g = 0.0;
                    for (int k = 0; k <= j; ++k) g += Z[j * m + k] * Z[i * m + k];
                    for (int k = j + 1; k <= l; ++k) g += Z[k * m + j] * Z[i * m + k];
                    e[j] = g / h;
                    f += e[j] * Z[i * m + j];
                }
                double hh = f / (h + h);
                for (int j = 0; j <= l; ++j) {
                    f = Z[i * m + j];
                    g = e[j] - hh * f;
                    e[j] = g;
                    for (int k = 0; k <= j; ++k) Z[j * m + k] -= (f * e[k] + g * Z[i * m + k]);
                }
            }
        } else {
            e[i] = Z[i * m + l];
        }
        d[i] = h;
    }
    d[0] = 0.0; e[0] = 0.0;
    for (int i = 0; i < m; ++i) {
        int l = i;
        if (d[i] != 0.0) {
            for (int j = 0; j < l; ++j) {
                double g = 0.0;
                for (int k = 0; k < l; ++k) g += Z[i * m + k] * Z[k * m + j];
                for (int k = 0; k < l; ++k) Z[k * m + j] -= g * Z[k * m + i];
            }
        }
        d[i] = Z[i * m + i];
        Z[i * m + i] = 1.0;
        for (int j = 0; j < l; ++j) Z[j * m + i] = Z[i * m + j] = 0.0;
    }
    // TQL2
    for (int i = 1; i < m; ++i) e[i - 1] = e[i];
    e[m - 1] = 0.0;
    for (int l = 0; l < m; ++l) {
        int iter = 0;
        while (true) {
            int mm = l;
            for (; mm < m - 1; ++mm) {
                double dd = std::abs(d[mm]) + std::abs(d[mm + 1]);
                if (std::abs(e[mm]) <= 1e-15 * dd) break;
            }
            if (mm == l || ++iter > 120) break;
            double g = (d[l + 1] - d[l]) / (2.0 * e[l]);
            double r = std::hypot(g, 1.0);
            g = d[mm] - d[l] + e[l] / (g + std::copysign(r, g));
            double s = 1.0, c = 1.0, p = 0.0;
            int i;
            for (i = mm - 1; i >= l; --i) {
                double f = s * e[i], b = c * e[i];
                r = std::hypot(f, g);
                e[i + 1] = r;
                if (r == 0.0) { d[i + 1] -= p; e[mm] = 0.0; break; }
                s = f / r; c = g / r;
                g = d[i + 1] - p;
                r = (d[i] - g) * s + 2.0 * c * b;
                p = s * r;
                d[i + 1] = g + p;
                g = c * r - b;
                for (int k = 0; k < m; ++k) {
                    double t1 = Z[k * m + i + 1], t0 = Z[k * m + i];
                    Z[k * m + i + 1] = s * t0 + c * t1;
                    Z[k * m + i]     = c * t0 - s * t1;
                }
            }
            if (r == 0.0 && i >= l) continue;
            d[l] -= p; e[l] = g; e[mm] = 0.0;
        }
    }
}

// Fast untrusted complex Hermitian eigensolver (Householder + TQL2) — certified a posteriori!
static void hermitian_eigh(int m, const std::vector<std::complex<double>>& A_in,
                           std::vector<double>& evals,
                           std::vector<std::complex<double>>& V) {
    V = A_in;
    std::vector<double> d(m, 0.0), e(m, 0.0), tau(m, 0.0);
    for (int i = 0; i < m - 1; ++i) {
        double norm2 = 0.0;
        for (int r = i + 1; r < m; ++r) norm2 += std::norm(V[r * m + i]);
        if (norm2 == 0.0) { tau[i] = 0.0; continue; }
        double norm = std::sqrt(norm2);
        std::complex<double> alpha = V[(i + 1) * m + i];
        double abs_alpha = std::abs(alpha);
        std::complex<double> phase = (abs_alpha > 0.0) ? (alpha / abs_alpha) : std::complex<double>(1.0, 0.0);
        std::complex<double> beta_val = -phase * norm;
        std::complex<double> v0 = alpha - beta_val;
        double v_norm2 = norm2 - abs_alpha * abs_alpha + std::norm(v0);
        if (v_norm2 == 0.0) { tau[i] = 0.0; continue; }
        int k = m - (i + 1);
        std::vector<std::complex<double>> v(k);
        v[0] = 1.0;
        for (int r = 1; r < k; ++r) v[r] = V[(i + 1 + r) * m + i] / v0;
        double beta_h = 2.0 * std::norm(v0) / v_norm2;
        std::vector<std::complex<double>> p(k, {0.0, 0.0});
        for (int r = 0; r < k; ++r) {
            std::complex<double> s(0.0, 0.0);
            int row = i + 1 + r;
            for (int c = 0; c < k; ++c) {
                int col = i + 1 + c;
                std::complex<double> a_rc = (row >= col) ? V[row * m + col] : std::conj(V[col * m + row]);
                s += a_rc * v[c];
            }
            p[r] = beta_h * s;
        }
        std::complex<double> vHp(0.0, 0.0);
        for (int r = 0; r < k; ++r) vHp += std::conj(v[r]) * p[r];
        std::complex<double> coeff = 0.5 * beta_h * vHp;
        for (int r = 0; r < k; ++r) p[r] -= coeff * v[r];
        for (int r = 0; r < k; ++r) {
            int row = i + 1 + r;
            for (int c = 0; c <= r; ++c) {
                int col = i + 1 + c;
                V[row * m + col] -= v[r] * std::conj(p[c]) + p[r] * std::conj(v[c]);
            }
            V[row * m + row] = {V[row * m + row].real(), 0.0};
        }
        V[(i + 1) * m + i] = beta_val;
        for (int r = 1; r < k; ++r) V[(i + 1 + r) * m + i] = v[r];
        tau[i] = beta_h;
    }
    std::vector<std::complex<double>> sub(m, {0.0, 0.0});
    for (int i = 0; i < m; ++i) d[i] = V[i * m + i].real();
    for (int i = 0; i < m - 1; ++i) sub[i] = V[(i + 1) * m + i];
    std::vector<std::complex<double>> Q(m * m, {0.0, 0.0});
    for (int i = 0; i < m; ++i) Q[i * m + i] = 1.0;
    for (int i = m - 2; i >= 0; --i) {
        double beta_h = tau[i];
        if (beta_h == 0.0) continue;
        int k = m - (i + 1);
        std::vector<std::complex<double>> v(k);
        v[0] = 1.0;
        for (int r = 1; r < k; ++r) v[r] = V[(i + 1 + r) * m + i];
        for (int col = i + 1; col < m; ++col) {
            std::complex<double> dot(0.0, 0.0);
            for (int r = 0; r < k; ++r) dot += std::conj(v[r]) * Q[(i + 1 + r) * m + col];
            std::complex<double> fac = beta_h * dot;
            for (int r = 0; r < k; ++r) Q[(i + 1 + r) * m + col] -= fac * v[r];
        }
    }
    std::vector<std::complex<double>> Dph(m, {1.0, 0.0});
    for (int i = 0; i < m - 1; ++i) {
        double ab = std::abs(sub[i]);
        e[i] = ab;
        Dph[i + 1] = (ab > 0.0) ? (Dph[i] * (sub[i] / ab)) : Dph[i];
    }
    for (int row = 0; row < m; ++row)
        for (int col = 0; col < m; ++col)
            Q[row * m + col] *= Dph[col];
    std::vector<double> Z(m * m, 0.0);
    for (int i = 0; i < m; ++i) Z[i * m + i] = 1.0;
    e[m - 1] = 0.0;
    for (int l = 0; l < m; ++l) {
        int iter = 0;
        while (true) {
            int mm = l;
            for (; mm < m - 1; ++mm) {
                double dd = std::abs(d[mm]) + std::abs(d[mm + 1]);
                if (std::abs(e[mm]) <= 1e-15 * dd) break;
            }
            if (mm == l || ++iter > 120) break;
            double g = (d[l + 1] - d[l]) / (2.0 * e[l]);
            double r = std::hypot(g, 1.0);
            g = d[mm] - d[l] + e[l] / (g + std::copysign(r, g));
            double s = 1.0, c = 1.0, p = 0.0;
            int i;
            for (i = mm - 1; i >= l; --i) {
                double f = s * e[i], b = c * e[i];
                r = std::hypot(f, g);
                e[i + 1] = r;
                if (r == 0.0) { d[i + 1] -= p; e[mm] = 0.0; break; }
                s = f / r; c = g / r;
                g = d[i + 1] - p;
                r = (d[i] - g) * s + 2.0 * c * b;
                p = s * r;
                d[i + 1] = g + p;
                g = c * r - b;
                for (int k = 0; k < m; ++k) {
                    double t1 = Z[k * m + i + 1], t0 = Z[k * m + i];
                    Z[k * m + i + 1] = s * t0 + c * t1;
                    Z[k * m + i]     = c * t0 - s * t1;
                }
            }
            if (r == 0.0 && i >= l) continue;
            d[l] -= p; e[l] = g; e[mm] = 0.0;
        }
    }
    V.assign(m * m, {0.0, 0.0});
    for (int r = 0; r < m; ++r)
        for (int c = 0; c < m; ++c) {
            double sr = 0.0, si = 0.0;
            for (int k = 0; k < m; ++k) {
                double zk = Z[k * m + c];
                sr += Q[r * m + k].real() * zk;
                si += Q[r * m + k].imag() * zk;
            }
            V[r * m + c] = {sr, si};
        }
    evals = d;
}

// Review R1: conservative unified real/complex dot-product error budget.
// For each real component of a dot product and final subtraction, <=4m+8
// elementary operations, gamma_k=ku/(1-ku). Local underflow <=delta, and
// accumulated additive underflow <=2k*delta (ku<1/2). Combine real+imag
// via triangle and Frobenius across m*m entries: 4*m*k*delta.
// W=fl(V*diag(lam)) is treated as an exact floating matrix in the residual
// calculation; bound W-V*diag(lam) separately, including underflow and ||V||.
static constexpr double RN_U=0x1p-53;
static constexpr double RN_SUB=std::numeric_limits<double>::denorm_min();
static inline double trace_gamma(int m) {
    double k=4.0*m+8.0, ku=up(k*RN_U);
    if (!(ku<0.5)) throw NumericFailure("trace dimension too large");
    return up(ku/dn(1.0-ku));
}
static inline double trace_sub(int m) { return up((4.0*m*(4.0*m+8.0))*RN_SUB); }
static inline double upper_sum4(double a,double b,double c,double d) {
    return up(up(up(a+b)+c)+d);
}
static double certify_real_sym_trace_norm_ub(int m, const std::vector<double>& D) {
    std::vector<double> evals, V;
    if (m<=0 || D.size()!=size_t(m)*m) throw NumericFailure("bad eig dimension");
    for(double x:D) finite_value(x);
    for(int i=0;i<m;++i) for(int j=0;j<i;++j) if(D[i*m+j]!=D[j*m+i]) throw NumericFailure("non-symmetric matrix");
    real_sym_eigh(m, D, evals, V);

    double gam=trace_gamma(m), sub_f=trace_sub(m);

    double sum_abs_lam = 0.0, lam_f2 = 0.0, v_f2 = 0.0, d_f2 = 0.0;
    for (int k = 0; k < m; ++k) {
        double a = std::abs(evals[k]);
        sum_abs_lam = up(sum_abs_lam + a);
        lam_f2 = up(lam_f2 + up(a * a));
    }
    for (int i = 0; i < m * m; ++i) {
        v_f2 = up(v_f2 + up(V[i] * V[i]));
        d_f2 = up(d_f2 + up(D[i] * D[i]));
    }
    double lam_f = up(std::sqrt(lam_f2)), d_f = up(std::sqrt(d_f2)), v_f=up(std::sqrt(v_f2));

    // 1) Orthogonality defect ||V^T V - I||_F
    double g_sq = 0.0;
    for (int i = 0; i < m; ++i) {
        for (int j = i; j < m; ++j) {
            double s = 0.0;
            for (int k = 0; k < m; ++k) s += V[k * m + i] * V[k * m + j];
            double g = (i == j) ? (s - 1.0) : s;
            double g2 = up(g * g);
            g_sq = up(g_sq + (i == j ? g2 : up(2.0 * g2)));
        }
    }
    // Account for subtraction -1.0 (at most 1 ULP on diagonal -> <= sqrt(m)*U*(||V^T V||_F + sqrt(m)))
    double eta = up(up(up(std::sqrt(g_sq)) + up(2.0*up(gam*up(v_f2+m)))) + sub_f);

    // 2) Residual ||D - V diag(lam) V^T||_F
    std::vector<double> W(m * m);
    for (int r = 0; r < m; ++r)
        for (int k = 0; k < m; ++k) W[r * m + k] = finite_value(V[r * m + k] * evals[k]);
    double w_f2=0;
    for(double w:W) w_f2=up(w_f2+up(w*w));
    double w_f=up(std::sqrt(w_f2));
    double r_sq = 0.0;
    for (int i = 0; i < m; ++i) {
        for (int j = i; j < m; ++j) {
            double s = 0.0;
            for (int k = 0; k < m; ++k) s += W[i * m + k] * V[j * m + k];
            double r = D[i * m + j] - s;
            double r2 = up(r * r);
            r_sq = up(r_sq + (i == j ? r2 : up(2.0 * r2)));
        }
    }
    double dot_err=up(2.0*up(gam*up(up(w_f*v_f)+d_f)));
    double w_err=up(up(RN_U*up(v_f*lam_f))+up((2.0*m)*RN_SUB));
    double res_frob=upper_sum4(up(std::sqrt(r_sq)),dot_err,up(2.0*up(w_err*v_f)),sub_f);
    double sqm = up(std::sqrt(static_cast<double>(m)));
    return up(up(up(1.0 + eta) * sum_abs_lam) + up(sqm * res_frob));
}

static double certify_hermitian_trace_norm_ub(int m, const std::vector<std::complex<double>>& D) {
    std::vector<double> evals;
    std::vector<std::complex<double>> V;
    if (m<=0 || D.size()!=size_t(m)*m) throw NumericFailure("bad eig dimension");
    for(const auto& x:D) {finite_value(x.real());finite_value(x.imag());}
    for(int i=0;i<m;++i) for(int j=0;j<=i;++j) if(D[i*m+j]!=std::conj(D[j*m+i])) throw NumericFailure("non-Hermitian matrix");
    hermitian_eigh(m, D, evals, V);

    double gam=trace_gamma(m), sub_f=trace_sub(m);

    double sum_abs_lam = 0.0, lam_f2 = 0.0, v_f2 = 0.0, d_f2 = 0.0;
    for (int k = 0; k < m; ++k) {
        double a = std::abs(evals[k]);
        sum_abs_lam = up(sum_abs_lam + a);
        lam_f2 = up(lam_f2 + up(a * a));
    }
    for (int i = 0; i < m * m; ++i) {
        v_f2 = up(v_f2 + up(up(V[i].real() * V[i].real()) + up(V[i].imag() * V[i].imag())));
        d_f2 = up(d_f2 + up(up(D[i].real() * D[i].real()) + up(D[i].imag() * D[i].imag())));
    }
    double lam_f = up(std::sqrt(lam_f2)), d_f = up(std::sqrt(d_f2)), v_f=up(std::sqrt(v_f2));

    double g_sq = 0.0;
    for (int i = 0; i < m; ++i) {
        for (int j = i; j < m; ++j) {
            double sr = 0.0, si = 0.0;
            for (int k = 0; k < m; ++k) {
                double a = V[k * m + i].real(), b = V[k * m + i].imag();
                double c = V[k * m + j].real(), d = V[k * m + j].imag();
                sr += a * c + b * d;
                si += a * d - b * c;
            }
            if (i == j) sr -= 1.0;
            double g2 = up(up(sr * sr) + up(si * si));
            g_sq = up(g_sq + (i == j ? g2 : up(2.0 * g2)));
        }
    }
    double eta = up(up(up(std::sqrt(g_sq)) + up(2.0*up(gam*up(v_f2+m)))) + sub_f);

    std::vector<std::complex<double>> W(m * m);
    for (int r = 0; r < m; ++r)
        for (int k = 0; k < m; ++k) {auto z=V[r*m+k]; W[r*m+k]={finite_value(z.real()*evals[k]),finite_value(z.imag()*evals[k])};}
    double w_f2=0;
    for(auto w:W) w_f2=up(w_f2+up(up(w.real()*w.real())+up(w.imag()*w.imag())));
    double w_f=up(std::sqrt(w_f2));
    double r_sq = 0.0;
    for (int i = 0; i < m; ++i) {
        for (int j = i; j < m; ++j) {
            double sr = 0.0, si = 0.0;
            for (int k = 0; k < m; ++k) {
                double a = W[i * m + k].real(), b = W[i * m + k].imag();
                double c = V[j * m + k].real(), d = -V[j * m + k].imag();
                sr += a * c - b * d;
                si += a * d + b * c;
            }
            double dr = D[i * m + j].real() - sr;
            double di = D[i * m + j].imag() - si;
            double r2 = up(up(dr * dr) + up(di * di));
            r_sq = up(r_sq + (i == j ? r2 : up(2.0 * r2)));
        }
    }
    double dot_err=up(2.0*up(gam*up(up(w_f*v_f)+d_f)));
    double w_err=up(up(RN_U*up(v_f*lam_f))+up((2.0*m)*RN_SUB));
    double res_frob=upper_sum4(up(std::sqrt(r_sq)),dot_err,up(2.0*up(w_err*v_f)),sub_f);
    double sqm = up(std::sqrt(static_cast<double>(m)));
    return up(up(up(1.0 + eta) * sum_abs_lam) + up(sqm * res_frob));
}

// Rigorous Markov-Chernoff infinite Fock tail bound
static double chernoff_tail_ub(const Iv Vp[2][2], int N) {
    Iv tr = Vp[0][0] + Vp[1][1];
    Iv diff = Vp[0][0] - Vp[1][1];
    Iv disc = iv_sq(diff) + 4.0 * iv_sq(Vp[0][1]);
    if (disc.l < 0.0) disc = Iv(0.0, disc.h);
    Iv lmax = Iv(0.5) * (tr + iv_sqrt(disc));
    double lbar = lmax.h;
    if (lbar <= 1.0) return 0.0;
    Iv lb(lbar);
    Iv v = (lb - Iv(1.0)) / (lb + Iv(1.0));
    if (v.h >= 1.0) return 1.0;
    double z_pt = static_cast<double>(N) / (static_cast<double>(N + 1) * v.h);
    if (z_pt <= 1.0) return 1.0;
    Iv z(z_pt);
    Iv vz = v * z;
    if (vz.h >= 1.0) return 1.0;
    Iv pref = (Iv(1.0) - v) / (Iv(1.0) - vz);
    Iv bound = pref * iv_pow_nat(Iv(1.0) / z, N);
    return std::min(1.0, bound.h);
}

// Exact thermal-BBP perturbation bound using centered difference D = V(B) - V_c:
// Bounds 0.5 * ||rho(V) - rho(V_c)||_1 <= sqrt(1 - F(V, V_c)) = O(m_V)!
static double thermal_bbp_perturb_from_diff(const double Vc[2][2], const Iv D[2][2]) {
    double a = Vc[0][0], b = 0.5 * (Vc[0][1] + Vc[1][0]), d = Vc[1][1];
    Iv det_c = Iv(a) * Iv(d) - iv_sq(Iv(b));
    if (det_c.l <= 1.0) return 1.0;
    // Only the singleton zero matrix has identically zero perturbation.
    if (D[0][0].mag()==0.0 && D[0][1].mag()==0.0 &&
        D[1][0].mag()==0.0 && D[1][1].mag()==0.0) return 0.0;
    Iv xc = iv_sqrt(det_c);
    Iv tr_c = Iv(a) + Iv(d);
    Iv denom = xc * iv_sqrt(tr_c + 2.0 * xc);
    Iv Vm12[2][2] = {
        {(Iv(d) + xc) / denom, Iv(-b) / denom},
        {Iv(-b) / denom, (Iv(a) + xc) / denom}
    };
    Iv tmp[2][2], W[2][2];
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j)
            tmp[i][j] = D[i][0] * Vm12[0][j] + D[i][1] * Vm12[1][j];
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j)
            W[i][j] = Vm12[i][0] * tmp[0][j] + Vm12[i][1] * tmp[1][j];

    Iv m_sq = iv_sq(W[0][0]) + iv_sq(W[0][1]) + iv_sq(W[1][0]) + iv_sq(W[1][1]);
    double m = iv_sqrt(m_sq).h;
    if (m >= 0.99) return 1.0;

    Iv mv(m);
    Iv xc_lo(xc.l);
    Iv ymin = xc_lo * (Iv(1.0) - mv);
    Iv xym1 = xc_lo * ymin - Iv(1.0);
    if (xym1.l <= 0.0) return 1.0;
    Iv dmin_arg = (iv_sq(xc_lo) - Iv(1.0)) * (iv_sq(ymin) - Iv(1.0));
    double dmin_lo = (dmin_arg.l > 0.0) ? dmin_arg.l : 0.0;
    Iv term1 = iv_sq(xc_lo * mv) / (xym1 + iv_sqrt(Iv(dmin_lo)));
    Iv sq1m2 = iv_sqrt(Iv(1.0) - iv_sq(mv));
    // T2 increases with x when y>=x(1-m); use full numerator interval
    // and the independent lower denominator. No reliance on cancellation of T1/T2.
    // For 0 <= m < 0.99 rationalise 1-sqrt(1-m^2); the denominator is >= 1.
    Iv deficit = iv_sq(mv) / (Iv(1.0) + sq1m2);
    Iv term2 = (iv_sq(xc) * deficit) / (xc_lo * ymin + Iv(1.0));
    Iv D_exc = term1 + term2;
    Iv one_m_F = D_exc / (Iv(2.0) + D_exc);
    // The exact majorant (T1+T2)/(2+T1+T2) is nonnegative. Only its
    // upper endpoint is needed. A negative upper endpoint still raises.
    return iv_sqrt(Iv(one_m_F.h)).h;
}

// Helper: 2x2 closed-form symmetric eigendecomposition
static void eig2_sym(const double A[2][2], double& l1, double& l2, double Q[2][2]) {
    double a = A[0][0], b = 0.5 * (A[0][1] + A[1][0]), d = A[1][1];
    double tr = a + d, diff = a - d;
    double r = std::hypot(diff, 2.0 * b);
    l1 = 0.5 * (tr - r);
    l2 = 0.5 * (tr + r);
    double vx, vy;
    if (std::abs(b) > 1e-15 * (std::abs(a) + std::abs(d) + 1.0)) {
        vx = l1 - d; vy = b;
        double nrm = std::hypot(vx, vy);
        vx /= nrm; vy /= nrm;
    } else if (a <= d) { vx = 1.0; vy = 0.0; }
    else { vx = 0.0; vy = 1.0; }
    Q[0][0] = vx; Q[0][1] = -vy;
    Q[1][0] = vy; Q[1][1] = vx;
}

// Fast point FvdG check at center (untrusted heuristic ONLY to decide whether to split for Stage 1 vs call Fock!)
static double point_fvdg_heuristic(const SectorBlocks& blk, double p, double th) {
    Iv S[2][2], E[2][2];
    eval_cov_box(blk, Iv(p), Iv(th), S, E);
    double s00 = S[0][0].mid(), s01 = S[0][1].mid(), s11 = S[1][1].mid();
    double e00 = E[0][0].mid(), e01 = E[0][1].mid(), e11 = E[1][1].mid();
    double dS = s00 * s11 - s01 * s01, dE = e00 * e11 - e01 * e01;
    if (dS <= 1.0 || dE <= 1.0) return 0.0;
    double Delta = (s00 + e00) * (s11 + e11) - (s01 + e01) * (s01 + e01);
    double delta = (dS - 1.0) * (dE - 1.0);
    double F = 2.0 / (std::sqrt(Delta + delta) - std::sqrt(delta));
    if (F >= 1.0) return 0.5;
    if (F <= 0.0) return 0.0;
    return 0.5 * (1.0 - std::sqrt(1.0 - F));
}

// Compute rigorous lower bound on P_H(S_c, E_c) at a SINGLE exact point pair (S_c, E_c)!
// Adaptively chooses smallest N in {128, 192, 256, 320, 384} whose tail error is well below margin!
static bool certify_point_ph_lb(const double S_c[2][2], const double E_c[2][2],
                                double tail_tol, double& ph_lb_out, int& N_out) {
    double s1, s2, QS[2][2];
    eig2_sym(S_c, s1, s2, QS);
    if (s1 <= 0.0 || s2 <= 0.0) return false;
    double nuS = std::sqrt(s1 * s2);
    double M1[2][2];
    for (int i = 0; i < 2; ++i) {
        double fac = std::sqrt(nuS / (i == 0 ? s1 : s2));
        M1[i][0] = fac * QS[0][i];
        M1[i][1] = fac * QS[1][i];
    }
    double E1[2][2] = {};
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j)
            for (int k = 0; k < 2; ++k)
                for (int l = 0; l < 2; ++l)
                    E1[i][j] += M1[i][k] * E_c[k][l] * M1[j][l];
    double e1, e2, QE[2][2];
    eig2_sym(E1, e1, e2, QE);
    if (e1 <= 0.0 || e2 <= 0.0) return false;
    double alpha = std::pow(std::max(nuS, e2) / std::max(nuS, e1), 0.25);
    double M_raw[2][2] = {};
    for (int i = 0; i < 2; ++i) {
        double sc = (i == 0) ? alpha : (1.0 / alpha);
        for (int j = 0; j < 2; ++j)
            M_raw[i][j] = sc * (QE[0][i] * M1[0][j] + QE[1][i] * M1[1][j]);
    }
    Iv detM = Iv(M_raw[0][0]) * Iv(M_raw[1][1]) - Iv(M_raw[0][1]) * Iv(M_raw[1][0]);
    if (detM.l <= 0.0) return false;
    Iv inv_d = Iv(1.0) / detM;
    Iv M_iv[2][2] = {{inv_d * Iv(M_raw[0][0]), inv_d * Iv(M_raw[0][1])}, {Iv(M_raw[1][0]), Iv(M_raw[1][1])}};

    auto conj_iv = [&](const double V[2][2], Iv Out[2][2]) {
        Iv tmp[2][2];
        for (int i = 0; i < 2; ++i)
            for (int j = 0; j < 2; ++j)
                tmp[i][j] = Iv(V[i][0]) * M_iv[j][0] + Iv(V[i][1]) * M_iv[j][1];
        for (int i = 0; i < 2; ++i)
            for (int j = 0; j < 2; ++j)
                Out[i][j] = M_iv[i][0] * tmp[0][j] + M_iv[i][1] * tmp[1][j];
        Out[0][1] = Out[1][0] = Iv(0.5) * (Out[0][1] + Out[1][0]);
    };
    Iv Sp[2][2], Ep[2][2];
    conj_iv(S_c, Sp);
    conj_iv(E_c, Ep);

    int N = 128;
    double tail_err = 1.0;
    for (int cand_N : {128, 192, 256, 320, 384}) {
        double dS = chernoff_tail_ub(Sp, cand_N);
        double dE = chernoff_tail_ub(Ep, cand_N);
        double te = up(up(0.5 * up(up(std::sqrt(dS)) + up(std::sqrt(dE)))) + up(0.25 * up(dS + dE)));
        N = cand_N; tail_err = te;
        if (te < tail_tol) break;
    }
    if (tail_err > 5e-3) return false;
    N_out = N;
    int m = N / 2;

    std::vector<Iv> sq(N + 1), inv_sq(N + 1);
    sq[0] = Iv(0.0); inv_sq[0] = Iv(0.0);
    for (int k = 1; k <= N; ++k) { sq[k] = iv_sqrt(Iv(static_cast<double>(k))); inv_sq[k] = Iv(1.0) / sq[k]; }

    auto fock_pt = [&](const Iv V[2][2], std::vector<CIv>& Be, std::vector<CIv>& Bo) {
        Iv v00 = V[0][0], v11 = V[1][1], v01 = V[0][1];
        Iv detb = (v00 + Iv(1.0)) * (v11 + Iv(1.0)) - iv_sq(v01);
        Iv c0 = Iv(2.0) / iv_sqrt(detb);
        Iv K00 = ((v00 - Iv(1.0)) * (v11 + Iv(1.0)) - iv_sq(v01)) / detb;
        Iv K11 = ((v11 - Iv(1.0)) * (v00 + Iv(1.0)) - iv_sq(v01)) / detb;
        Iv K01 = (Iv(2.0) * v01) / detb;
        Iv r_th = Iv(0.5) * (K00 + K11);
        CIv w_sq(Iv(0.5) * (K00 - K11), K01);
        CIv wc(w_sq.r, -w_sq.i);
        std::vector<CIv> rho(N * N);
        rho[0] = CIv(c0, Iv(0.0));
        for (int mm = 2; mm < N; mm += 2) rho[mm * N] = (sq[mm - 1] * inv_sq[mm]) * (w_sq * rho[(mm - 2) * N]);
        for (int n = 1; n < N; ++n) {
            Iv invn = inv_sq[n], sqnm1 = sq[n - 1];
            for (int mm = (n & 1); mm < N; mm += 2) {
                CIv val;
                if (mm >= 1) val = val + (sq[mm] * r_th) * rho[(mm - 1) * N + (n - 1)];
                if (n >= 2)  val = val + (sqnm1) * (wc * rho[mm * N + (n - 2)]);
                rho[mm * N + n] = invn * val;
            }
        }
        Be.resize(m * m); Bo.resize(m * m);
        for (int i = 0; i < m; ++i)
            for (int j = 0; j < m; ++j) {
                Be[i * m + j] = rho[(2 * i) * N + (2 * j)];
                Bo[i * m + j] = rho[(2 * i + 1) * N + (2 * j + 1)];
            }
    };
    std::vector<CIv> Se, So, Ee, Eo;
    fock_pt(Sp, Se, So);
    fock_pt(Ep, Ee, Eo);

    // Since Sp, Ep are diagonal to ~1e-15, Im(E - S) is ~1e-15 -> put Im into the Frobenius radius and use FAST REAL SYMMETRIC eigh!
    auto block_ub = [&](const std::vector<CIv>& Eb, const std::vector<CIv>& Sb) {
        std::vector<double> D_real(m * m);
        double rad_sq = 0.0;
        for (int i = 0; i < m; ++i) {
            for (int j = i; j < m; ++j) {
                int idx = i * m + j, idxT = j * m + i;
                Iv dr = Iv(0.5) * ((Eb[idx].r - Sb[idx].r) + (Eb[idxT].r - Sb[idxT].r));
                Iv di = Iv(0.5) * ((Eb[idx].i - Sb[idx].i) - (Eb[idxT].i - Sb[idxT].i));
                double rm = dr.mid();
                D_real[idx] = D_real[idxT] = rm;
                double er = std::max(up(dr.h - rm), up(rm - dr.l));
                double ei = di.mag();
                double e2 = up(up(er * er) + up(ei * ei));
                rad_sq = up(rad_sq + (i == j ? e2 : up(2.0 * e2)));
            }
        }
        double tr_real = certify_real_sym_trace_norm_ub(m, D_real);
        double rad_tr = up(up(std::sqrt(static_cast<double>(m))) * up(std::sqrt(rad_sq)));
        return up(tr_real + rad_tr);
    };
    double tr_ub = up(block_ub(Ee, Se) + block_ub(Eo, So));
    ph_lb_out = dn(dn(0.5 - up(0.25 * tr_ub)) - tail_err);
    return true;
}

// Stage 2: Fast 0th-order Fock + centered-form thermal-BBP perturbation bound
static bool certify_fock_order0(const SectorBlocks& blk, const Iv& P, const Iv& Th,
                                double target, double& ph_lb_out, double& center_ph_out, int& N_out) {
    double Sc[2][2], Ec[2][2];
    Iv dS_box[2][2], dE_box[2][2];
    eval_cov_centered_diff(blk, P, Th, Sc, Ec, dS_box, dE_box);

    double pertS = thermal_bbp_perturb_from_diff(Sc, dS_box);
    double pertE = thermal_bbp_perturb_from_diff(Ec, dE_box);
    double pert_ph = up(0.5 * up(pertS + pertE));
    if (pert_ph >= 0.08) return false;

    double ph_c = 0.0;
    double tail_tol = std::max(1e-6, std::min(1e-3, 0.2 * pert_ph));
    if (!certify_point_ph_lb(Sc, Ec, tail_tol, ph_c, N_out)) return false;
    center_ph_out = ph_c;
    ph_lb_out = dn(ph_c - pert_ph);
    if (ph_lb_out <= target && ph_c > target && tail_tol > 1e-6) {
        if (certify_point_ph_lb(Sc, Ec, 5e-7, ph_c, N_out)) {
            center_ph_out = ph_c;
            ph_lb_out = dn(ph_c - pert_ph);
        }
    }
    return true;
}

// Stage 3: 2nd-order affine-corner Fock jet certifier (O(h^2) remainder, used ONLY near the bottom of the bowl!)
struct FockResult {
    bool ok;
    double ph_lb;
    double corner_ph;
    double rem_p_contrib;
    double rem_t_contrib;
    double rem_total;
    double tail_err;
    int N_used;
};

static FockResult certify_fock_order2(const SectorBlocks& blk, const Iv& P, const Iv& Th) {
    FockResult fail{false, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 0};
    if (P.l <= 1e-6 || P.h >= 1.0 - 1e-6) return fail;

    double p0 = P.mid(), th0 = Th.mid();
    double hp = std::max(up(P.h - p0), up(p0 - P.l));
    double ht = std::max(up(Th.h - th0), up(th0 - Th.l));

    // Fixed center minimax symplectic matrix M_iv
    Iv S0_iv[2][2], E0_iv[2][2];
    eval_cov_box(blk, Iv(p0), Iv(th0), S0_iv, E0_iv);
    double S0_f[2][2], E0_f[2][2];
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j) { S0_f[i][j] = S0_iv[i][j].mid(); E0_f[i][j] = E0_iv[i][j].mid(); }

    double s1, s2, QS[2][2];
    eig2_sym(S0_f, s1, s2, QS);
    if (s1 <= 0.0 || s2 <= 0.0) return fail;
    double nuS = std::sqrt(s1 * s2);
    double M1[2][2];
    for (int i = 0; i < 2; ++i) {
        double fac = std::sqrt(nuS / (i == 0 ? s1 : s2));
        M1[i][0] = fac * QS[0][i]; M1[i][1] = fac * QS[1][i];
    }
    double E1[2][2] = {};
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j)
            for (int k = 0; k < 2; ++k)
                for (int l = 0; l < 2; ++l) E1[i][j] += M1[i][k] * E0_f[k][l] * M1[j][l];
    double e1, e2, QE[2][2];
    eig2_sym(E1, e1, e2, QE);
    if (e1 <= 0.0 || e2 <= 0.0) return fail;
    double alpha = std::pow(std::max(nuS, e2) / std::max(nuS, e1), 0.25);
    double M_raw[2][2] = {};
    for (int i = 0; i < 2; ++i) {
        double sc = (i == 0) ? alpha : (1.0 / alpha);
        for (int j = 0; j < 2; ++j) M_raw[i][j] = sc * (QE[0][i] * M1[0][j] + QE[1][i] * M1[1][j]);
    }
    Iv detM = Iv(M_raw[0][0]) * Iv(M_raw[1][1]) - Iv(M_raw[0][1]) * Iv(M_raw[1][0]);
    if (detM.l <= 0.0) return fail;
    Iv inv_d = Iv(1.0) / detM;
    Iv M_iv[2][2] = {{inv_d * Iv(M_raw[0][0]), inv_d * Iv(M_raw[0][1])}, {Iv(M_raw[1][0]), Iv(M_raw[1][1])}};

    auto build_j1 = [&](double pc, double tc, Jet1 Sp_j[2][2], Jet1 Ep_j[2][2]) {
        Iv p(pc), th(tc), c = iv_cos(th), s = iv_sin(th);
        Jet1 jc(c, Iv(0.0), -s), js(s, Iv(0.0), c), jp(p, Iv(1.0), Iv(0.0)), jomp = Jet1(Iv(1.0)) - jp;
        Iv fp_v = iv_sqrt(p * (Iv(1.0) - p));
        Jet1 jsp(fp_v, (Iv(1.0) - 2.0 * p) / (2.0 * fp_v), Iv(0.0));
        Jet1 R[2][2] = {{jc, -js}, {js, jc}}, Rt[2][2] = {{jc, js}, {-js, jc}};
        Jet1 SA_j[2][2], SB_j[2][2], H_j[2][2], Mj[2][2], Mtj[2][2];
        for (int i = 0; i < 2; ++i)
            for (int j = 0; j < 2; ++j) {
                SA_j[i][j] = Jet1(blk.SA[i][j]); SB_j[i][j] = Jet1(blk.SB[i][j]); H_j[i][j] = Jet1(blk.H[i][j]);
                Mj[i][j] = Jet1(M_iv[i][j]); Mtj[i][j] = Jet1(M_iv[j][i]);
            }
        auto mul = [](const Jet1 A[2][2], const Jet1 B[2][2], Jet1 O[2][2]) {
            for (int i = 0; i < 2; ++i) for (int j = 0; j < 2; ++j) O[i][j] = A[i][0] * B[0][j] + A[i][1] * B[1][j];
        };
        Jet1 tmp[2][2], RtSAR[2][2], RtH[2][2], S[2][2], E[2][2];
        mul(SA_j, R, tmp); mul(Rt, tmp, RtSAR); mul(Rt, H_j, RtH);
        for (int i = 0; i < 2; ++i)
            for (int j = 0; j < 2; ++j) {
                S[i][j] = jp * RtSAR[i][j] + jomp * SB_j[i][j];
                E[i][j] = S[i][j] + jsp * (RtH[i][j] + RtH[j][i]);
            }
        mul(S, Mtj, tmp); mul(Mj, tmp, Sp_j);
        mul(E, Mtj, tmp); mul(Mj, tmp, Ep_j);
        Sp_j[0][1] = Sp_j[1][0] = Iv(0.5) * (Sp_j[0][1] + Sp_j[1][0]);
        Ep_j[0][1] = Ep_j[1][0] = Iv(0.5) * (Ep_j[0][1] + Ep_j[1][0]);
    };

    auto build_j2 = [&](const Iv& Pb, const Iv& Tb, Jet2 Sp_j[2][2], Jet2 Ep_j[2][2]) {
        Iv c = iv_cos(Tb), s = iv_sin(Tb);
        Jet2 jc(c, Iv(0.0), -s, Iv(0.0), Iv(0.0), -c);
        Jet2 js(s, Iv(0.0), c,  Iv(0.0), Iv(0.0), -s);
        Jet2 jp(Pb, Iv(1.0), Iv(0.0), Iv(0.0), Iv(0.0), Iv(0.0));
        Jet2 jomp = Jet2(Iv(1.0)) - jp;
        double pq_lo = std::min(dn(Pb.l * dn(1.0 - Pb.l)), dn(Pb.h * dn(1.0 - Pb.h)));
        double pq_hi = std::max(up(Pb.l * up(1.0 - Pb.l)), up(Pb.h * up(1.0 - Pb.h)));
        if (Pb.l <= 0.5 && Pb.h >= 0.5) pq_hi = 0.25;
        Iv pq(pq_lo, pq_hi), fp_v = iv_sqrt(pq);
        Jet2 jsp(fp_v, (Iv(1.0) - 2.0 * Pb) / (2.0 * fp_v), Iv(0.0), Iv(-0.25) / (pq * fp_v), Iv(0.0), Iv(0.0));
        Jet2 R[2][2] = {{jc, -js}, {js, jc}}, Rt[2][2] = {{jc, js}, {-js, jc}};
        Jet2 SA_j[2][2], SB_j[2][2], H_j[2][2], Mj[2][2], Mtj[2][2];
        for (int i = 0; i < 2; ++i)
            for (int j = 0; j < 2; ++j) {
                SA_j[i][j] = Jet2(blk.SA[i][j]); SB_j[i][j] = Jet2(blk.SB[i][j]); H_j[i][j] = Jet2(blk.H[i][j]);
                Mj[i][j] = Jet2(M_iv[i][j]); Mtj[i][j] = Jet2(M_iv[j][i]);
            }
        auto mul = [](const Jet2 A[2][2], const Jet2 B[2][2], Jet2 O[2][2]) {
            for (int i = 0; i < 2; ++i) for (int j = 0; j < 2; ++j) O[i][j] = A[i][0] * B[0][j] + A[i][1] * B[1][j];
        };
        Jet2 tmp[2][2], RtSAR[2][2], RtH[2][2], S[2][2], E[2][2];
        mul(SA_j, R, tmp); mul(Rt, tmp, RtSAR); mul(Rt, H_j, RtH);
        for (int i = 0; i < 2; ++i)
            for (int j = 0; j < 2; ++j) {
                S[i][j] = jp * RtSAR[i][j] + jomp * SB_j[i][j];
                E[i][j] = S[i][j] + jsp * (RtH[i][j] + RtH[j][i]);
            }
        mul(S, Mtj, tmp); mul(Mj, tmp, Sp_j);
        mul(E, Mtj, tmp); mul(Mj, tmp, Ep_j);
        Sp_j[0][1] = Sp_j[1][0] = Iv(0.5) * (Sp_j[0][1] + Sp_j[1][0]);
        Ep_j[0][1] = Ep_j[1][0] = Iv(0.5) * (Ep_j[0][1] + Ep_j[1][0]);
    };

    Jet1 Sp1[2][2], Ep1[2][2];
    Jet2 Sp2[2][2], Ep2[2][2];
    build_j1(p0, th0, Sp1, Ep1);
    build_j2(P, Th, Sp2, Ep2);

    Iv Sp_box[2][2] = {{Sp2[0][0].v, Sp2[0][1].v}, {Sp2[1][0].v, Sp2[1][1].v}};
    Iv Ep_box[2][2] = {{Ep2[0][0].v, Ep2[0][1].v}, {Ep2[1][0].v, Ep2[1][1].v}};
    auto det_vpi = [](const Iv V[2][2]) { return (V[0][0] + Iv(1.0)) * (V[1][1] + Iv(1.0)) - iv_sq(V[0][1]); };
    if (det_vpi(Sp_box).l <= 0.0 || det_vpi(Ep_box).l <= 0.0) return fail;

    int N = 288;
    double tail_err = 1.0;
    for (int cand_N : {288, 352, 416}) {
        double dS = chernoff_tail_ub(Sp_box, cand_N);
        double dE = chernoff_tail_ub(Ep_box, cand_N);
        double te = up(up(0.5 * up(up(std::sqrt(dS)) + up(std::sqrt(dE)))) + up(0.25 * up(dS + dE)));
        N = cand_N; tail_err = te;
        if (te < 5e-7) break;
    }
    if (tail_err > 1e-4) return fail;

    int m_half = N / 2;
    std::vector<Iv> sq(N + 1), inv_sq(N + 1);
    sq[0] = Iv(0.0); inv_sq[0] = Iv(0.0);
    for (int k = 1; k <= N; ++k) { sq[k] = iv_sqrt(Iv(static_cast<double>(k))); inv_sq[k] = Iv(1.0) / sq[k]; }

    auto run_j1 = [&](const Jet1 V[2][2], std::vector<CJet1>& Be, std::vector<CJet1>& Bo) {
        Jet1 v00 = V[0][0], v11 = V[1][1], v01 = V[0][1];
        Jet1 vp00 = v00 + Jet1(Iv(1.0)), vp11 = v11 + Jet1(Iv(1.0));
        Jet1 vm00 = v00 - Jet1(Iv(1.0)), vm11 = v11 - Jet1(Iv(1.0));
        Jet1 detb = vp00 * vp11 - v01 * v01, inv_detb = jet1_inv(detb);
        Jet1 c0 = Iv(2.0) * jet1_rsqrt(detb);
        Jet1 K00 = (vm00 * vp11 - v01 * v01) * inv_detb, K11 = (vm11 * vp00 - v01 * v01) * inv_detb;
        Jet1 K01 = (Iv(2.0) * v01) * inv_detb, r_th = Iv(0.5) * (K00 + K11);
        CJet1 w_sq(Iv(0.5) * (K00 - K11), K01), wc(w_sq.r, -w_sq.i);
        std::vector<CJet1> rho(N * N);
        rho[0] = CJet1(c0, Jet1(Iv(0.0)));
        for (int mm = 2; mm < N; mm += 2) rho[mm * N] = (sq[mm - 1] * inv_sq[mm]) * (w_sq * rho[(mm - 2) * N]);
        for (int n = 1; n < N; ++n) {
            Iv invn = inv_sq[n], sqnm1 = sq[n - 1];
            for (int mm = (n & 1); mm < N; mm += 2) {
                CJet1 val;
                if (mm >= 1) val = val + (sq[mm] * (r_th * rho[(mm - 1) * N + (n - 1)]));
                if (n >= 2)  val = val + (sqnm1 * (wc * rho[mm * N + (n - 2)]));
                rho[mm * N + n] = invn * val;
            }
        }
        Be.resize(m_half * m_half); Bo.resize(m_half * m_half);
        for (int i = 0; i < m_half; ++i)
            for (int j = 0; j < m_half; ++j) {
                Be[i * m_half + j] = rho[(2 * i) * N + (2 * j)];
                Bo[i * m_half + j] = rho[(2 * i + 1) * N + (2 * j + 1)];
            }
    };

    auto cjet2_exceeds = [](const CJet2& z, double lim) {
        return z.r.v.mag() > lim || z.r.vp.mag() > lim || z.r.vt.mag() > lim ||
               z.r.vpp.mag() > lim || z.r.vpt.mag() > lim || z.r.vtt.mag() > lim ||
               z.i.v.mag() > lim || z.i.vp.mag() > lim || z.i.vt.mag() > lim ||
               z.i.vpp.mag() > lim || z.i.vpt.mag() > lim || z.i.vtt.mag() > lim;
    };
    auto jet2_exceeds = [](const Jet2& z, double lim) {
        return z.v.mag() > lim || z.vp.mag() > lim || z.vt.mag() > lim ||
               z.vpp.mag() > lim || z.vpt.mag() > lim || z.vtt.mag() > lim;
    };
    constexpr double JET2_ABORT_MAG = 1e60;

    auto run_j2 = [&](const Jet2 V[2][2], std::vector<CJet2>& Be, std::vector<CJet2>& Bo) -> bool {
        Jet2 v00 = V[0][0], v11 = V[1][1], v01 = V[0][1];
        Jet2 vp00 = v00 + Jet2(Iv(1.0)), vp11 = v11 + Jet2(Iv(1.0));
        Jet2 vm00 = v00 - Jet2(Iv(1.0)), vm11 = v11 - Jet2(Iv(1.0));
        Jet2 detb = vp00 * vp11 - v01 * v01, inv_detb = jet_inv(detb);
        Jet2 c0 = Iv(2.0) * jet_rsqrt(detb);
        Jet2 K00 = (vm00 * vp11 - v01 * v01) * inv_detb, K11 = (vm11 * vp00 - v01 * v01) * inv_detb;
        Jet2 K01 = (Iv(2.0) * v01) * inv_detb, r_th = Iv(0.5) * (K00 + K11);
        CJet2 w_sq(Iv(0.5) * (K00 - K11), K01), wc(w_sq.r, -w_sq.i);
        if (jet2_exceeds(r_th, JET2_ABORT_MAG) || cjet2_exceeds(w_sq, JET2_ABORT_MAG) || jet2_exceeds(c0, JET2_ABORT_MAG))
            return false;
        std::vector<CJet2> rho(N * N);
        rho[0] = CJet2(c0, Jet2(Iv(0.0)));
        for (int mm = 2; mm < N; mm += 2) {
            rho[mm * N] = (sq[mm - 1] * inv_sq[mm]) * (w_sq * rho[(mm - 2) * N]);
            if (cjet2_exceeds(rho[mm * N], JET2_ABORT_MAG)) return false;
        }
        for (int n = 1; n < N; ++n) {
            Iv invn = inv_sq[n], sqnm1 = sq[n - 1];
            for (int mm = (n & 1); mm < N; mm += 2) {
                CJet2 val;
                if (mm >= 1) val = val + (sq[mm] * (r_th * rho[(mm - 1) * N + (n - 1)]));
                if (n >= 2)  val = val + (sqnm1 * (wc * rho[mm * N + (n - 2)]));
                rho[mm * N + n] = invn * val;
                if (cjet2_exceeds(rho[mm * N + n], JET2_ABORT_MAG)) return false;
            }
        }
        Be.resize(m_half * m_half); Bo.resize(m_half * m_half);
        for (int i = 0; i < m_half; ++i)
            for (int j = 0; j < m_half; ++j) {
                Be[i * m_half + j] = rho[(2 * i) * N + (2 * j)];
                Bo[i * m_half + j] = rho[(2 * i + 1) * N + (2 * j + 1)];
            }
        return true;
    };

    std::vector<CJet1> Se1, So1, Ee1, Eo1;
    std::vector<CJet2> Se2, So2, Ee2, Eo2;
    run_j1(Sp1, Se1, So1); run_j1(Ep1, Ee1, Eo1);
    if (!run_j2(Sp2, Se2, So2) || !run_j2(Ep2, Ee2, Eo2)) return fail;

    constexpr double REM_ENTRY_ABORT = 1e6;
    auto build_blk = [&](const std::vector<CJet1>& E1_b, const std::vector<CJet1>& S1_b,
                         const std::vector<CJet2>& E2_b, const std::vector<CJet2>& S2_b,
                         std::vector<std::complex<double>>& D0,
                         std::vector<std::complex<double>>& Dp,
                         std::vector<std::complex<double>>& Dt,
                         double& rem_frob_ub, double& p_est, double& t_est) -> bool {
        int sz = m_half * m_half;
        D0.assign(sz, {0.0, 0.0}); Dp.assign(sz, {0.0, 0.0}); Dt.assign(sz, {0.0, 0.0});
        double r_sq = 0.0, p_sq = 0.0, t_sq = 0.0;
        double hp2h = up(0.5 * up(hp * hp)), hpht = up(hp * ht), ht2h = up(0.5 * up(ht * ht));
        for (int i = 0; i < m_half; ++i) {
            for (int j = 0; j < m_half; ++j) {
                int idx = i * m_half + j, idxT = j * m_half + i;
                Jet1 d1r = Iv(0.5) * ((E1_b[idx].r - S1_b[idx].r) + (E1_b[idxT].r - S1_b[idxT].r));
                Jet1 d1i = Iv(0.5) * ((E1_b[idx].i - S1_b[idx].i) - (E1_b[idxT].i - S1_b[idxT].i));
                Jet2 d2r = Iv(0.5) * ((E2_b[idx].r - S2_b[idx].r) + (E2_b[idxT].r - S2_b[idxT].r));
                Jet2 d2i = Iv(0.5) * ((E2_b[idx].i - S2_b[idx].i) - (E2_b[idxT].i - S2_b[idxT].i));

                double d0r = d1r.v.mid(), d0i = (i == j) ? 0.0 : d1i.v.mid();
                double dpr = d1r.vp.mid(), dpi = (i == j) ? 0.0 : d1i.vp.mid();
                double dtr = d1r.vt.mid(), dti = (i == j) ? 0.0 : d1i.vt.mid();
                D0[idx] = {d0r, d0i}; Dp[idx] = {dpr, dpi}; Dt[idx] = {dtr, dti};

                double r0r = std::max(up(d1r.v.h - d0r), up(d0r - d1r.v.l));
                double r0i = std::max(up(d1i.v.h - d0i), up(d0i - d1i.v.l));
                double rpr = std::max(up(d1r.vp.h - dpr), up(dpr - d1r.vp.l));
                double rpi = std::max(up(d1i.vp.h - dpi), up(dpi - d1i.vp.l));
                double rtr = std::max(up(d1r.vt.h - dtr), up(dtr - d1r.vt.l));
                double rti = std::max(up(d1i.vt.h - dti), up(dti - d1i.vt.l));

                double pp_r = d2r.vpp.mag(), pt_r = d2r.vpt.mag(), tt_r = d2r.vtt.mag();
                double pp_i = d2i.vpp.mag(), pt_i = d2i.vpt.mag(), tt_i = d2i.vtt.mag();

                double tot_r = up(up(up(r0r + up(hp * rpr)) + up(ht * rtr)) +
                                  up(up(up(hp2h * pp_r) + up(hpht * pt_r)) + up(ht2h * tt_r)));
                double tot_i = up(up(up(r0i + up(hp * rpi)) + up(ht * rti)) +
                                  up(up(up(hp2h * pp_i) + up(hpht * pt_i)) + up(ht2h * tt_i)));
                // Explicit finite pre-overflow guard before squaring: tot > 1e6 guarantees
                // rem_tr_ub > 1e6 and ph_lb < -2.5e5 < target, so Stage 3 cannot certify this box.
                if (tot_r > REM_ENTRY_ABORT || tot_i > REM_ENTRY_ABORT) return false;
                r_sq = up(r_sq + up(up(tot_r * tot_r) + up(tot_i * tot_i)));

                double pc = hp2h * std::hypot(pp_r, pp_i);
                double tc = ht2h * std::hypot(tt_r, tt_i);
                p_sq += pc * pc; t_sq += tc * tc;
            }
        }
        rem_frob_ub = up(std::sqrt(r_sq));
        p_est = std::sqrt(p_sq); t_est = std::sqrt(t_sq);
        return true;
    };

    std::vector<std::complex<double>> D0e, Dpe, Dte, D0o, Dpo, Dto;
    double rem_e = 0.0, rem_o = 0.0, pe_e = 0.0, te_e = 0.0, pe_o = 0.0, te_o = 0.0;
    if (!build_blk(Ee1, Se1, Ee2, Se2, D0e, Dpe, Dte, rem_e, pe_e, te_e) ||
        !build_blk(Eo1, So1, Eo2, So2, D0o, Dpo, Dto, rem_o, pe_o, te_o))
        return fail;

    double sqm = up(std::sqrt(static_cast<double>(m_half)));
    double rem_tr_ub = up(sqm * up(rem_e + rem_o));
    // Exact short-circuit: since max_corner_tr >= 0, rem_tr_ub >= 2.0 forces ph_lb <= 0 < target.
    if (rem_tr_ub >= 2.0) return FockResult{false, 0.0, 0.0, pe_e + pe_o, te_e + te_o, 0.25 * rem_tr_ub, tail_err, N};

    double max_corner_tr = 0.0;
    int sz = m_half * m_half;
    std::vector<std::complex<double>> Ce(sz), Co(sz);
    for (int sp_s : {-1, 1}) {
        for (int st_s : {-1, 1}) {
            double fe_e = 0.0, fe_o = 0.0;
            double dp_c = sp_s * hp, dt_c = st_s * ht;
            auto form = [&](const std::vector<std::complex<double>>& D0,
                            const std::vector<std::complex<double>>& Dp,
                            const std::vector<std::complex<double>>& Dt,
                            std::vector<std::complex<double>>& C_out, double& err_sq) {
                for (int i = 0; i < m_half; ++i) {
                    for (int j = i; j < m_half; ++j) {
                        int idx = i * m_half + j, idxT = j * m_half + i;
                        Iv rr = Iv(D0[idx].real()) + Iv(dp_c) * Iv(Dp[idx].real()) + Iv(dt_c) * Iv(Dt[idx].real());
                        Iv ii = (i == j) ? Iv(0.0) : (Iv(D0[idx].imag()) + Iv(dp_c) * Iv(Dp[idx].imag()) + Iv(dt_c) * Iv(Dt[idx].imag()));
                        double rm = rr.mid(), im = ii.mid();
                        C_out[idx] = {rm, im};
                        if (i != j) C_out[idxT] = {rm, -im};
                        double er = std::max(up(rr.h - rm), up(rm - rr.l));
                        double ei = std::max(up(ii.h - im), up(im - ii.l));
                        double e2 = up(up(er * er) + up(ei * ei));
                        err_sq = up(err_sq + (i == j ? e2 : up(2.0 * e2)));
                    }
                }
            };
            form(D0e, Dpe, Dte, Ce, fe_e);
            form(D0o, Dpo, Dto, Co, fe_o);
            double te_c = certify_hermitian_trace_norm_ub(m_half, Ce);
            double to_c = certify_hermitian_trace_norm_ub(m_half, Co);
            double form_tr = up(sqm * up(up(std::sqrt(fe_e)) + up(std::sqrt(fe_o))));
            double tot_c = up(up(te_c + to_c) + form_tr);
            finite_value(tot_c); // never omit a bad corner
            if (tot_c > max_corner_tr) max_corner_tr = tot_c;
        }
    }

    double tot_tr_ub = up(max_corner_tr + rem_tr_ub);
    double ph_lb = dn(dn(0.5 - up(0.25 * tot_tr_ub)) - tail_err);
    return FockResult{true, ph_lb, 0.5 - 0.25 * max_corner_tr, pe_e + pe_o, te_e + te_o, 0.25 * rem_tr_ub, tail_err, N};
}

struct Box {
    Iv P, Th;
    int depth;
    uint64_t path=1;
};
struct Leaf { Box box; int method; double lb; int cutoff; };

// Common byte representation for monolithic and checkpointed execution.
static void write_rows(std::ostream& out, size_t root, const std::vector<Leaf>& leaves) {
    for(const auto& l:leaves) {
        const auto& b=l.box;
        out << root << '\t' << b.path << '\t' << b.depth << '\t' << std::hexfloat
            << b.P.l << '\t' << b.P.h << '\t' << b.Th.l << '\t' << b.Th.h
            << '\t' << l.method << '\t' << l.lb << '\t' << l.cutoff << '\n';
    }
}

// R2 trace: a footer binds the summary to complete newline-terminated rows.
// A syntactically valid trace still requires numerical checks of its leaves.
static bool write_trace(const char* filename, const std::vector<std::vector<Leaf>>& traces,
                        bool complete, long long n1, long long n2, long long n3, double minimum) {
    std::ofstream out(filename, std::ios::binary);
    out.imbue(std::locale::classic());
    out << "F8A_LEAVES_R2\t" << (complete ? "COMPLETE" : "INCOMPLETE") << "\n";
    out << "root\tpath\tdepth\tp_lo\tp_hi\ttheta_lo\ttheta_hi\tmethod\tlb\tcutoff\n";
    for(size_t root=0;root<traces.size();++root)
        write_rows(out,root,traces[root]);
    if (complete)
        out << "END\t" << n1+n2+n3 << '\t' << n1 << '\t' << n2 << '\t' << n3
            << '\t' << std::hexfloat << minimum << '\n';
    out.close();
    return bool(out);
}

static bool load_sector_blocks(const std::string& path, SectorBlocks& blk) {
    // Exact bit-pattern manifest, fixed to the reviewed archived sector inputs
    // widened by one ULP on each endpoint. prepare_bits.py authenticates the JSON.
    static constexpr std::array<const char*,24> expected={
        "401d35ce06a3438c","401d35ce06a3449e","bffb7c377bf6e706","bffb7c377bf6e34e",
        "bffb7c377bf6e706","bffb7c377bf6e34e","4012a1a9fa3132eb","4012a1a9fa3133c1",
        "4068e067da592d11","4068e067da592d1b","bffb7c377bf6e6b9","bffb7c377bf6e39b",
        "bffb7c377bf6e6b9","bffb7c377bf6e39b","40688bc6b9f59c8b","40688bc6b9f59c95",
        "4041111ab0ec4dd8","4041111ab0ec4e34","4016605d4b354be5","4016605d4b354e96",
        "c016afb4f79dd77f","c016afb4f79dd4ce","c039103f5da63b38","c039103f5da63a87",
    };
    std::ifstream in(path); std::string tok;
    if (!(in>>tok) || tok!="F8A_QH_BITS_V1") return false;
    size_t i=0;
    for(auto M:{blk.SA,blk.SB,blk.H}) for(int r=0;r<2;++r) for(int c=0;c<2;++c) {
        double v[2];
        for(int j=0;j<2;++j) {
            if(!(in>>tok) || tok!=expected[i++]) return false;
            uint64_t bits=0; auto res=std::from_chars(tok.data(),tok.data()+tok.size(),bits,16);
            if(res.ec!=std::errc{} || res.ptr!=tok.data()+tok.size()) return false;
            std::memcpy(&v[j],&bits,8);
        }
        M[r][c]=Iv(v[0],v[1]);
    }
    return !(in>>tok);
}

int main(int argc, char** argv) {
    try { check_fp_environment(); }
    catch (const NumericFailure& e) {
        std::cerr << "FP preflight failed: " << e.what() << "\n";
        return 2;
    }
    // Sample startup self-test for up()/dn() against std::nextafter.
    {
        double test_vals[] = {
            0.0, -0.0, std::numeric_limits<double>::denorm_min(), -std::numeric_limits<double>::denorm_min(),
            std::numeric_limits<double>::min(), -std::numeric_limits<double>::min(),
            1e-300, -1e-300, 1e-16, -1e-16, 0.22508, -0.22508, 1.0, -1.0, 17.7, -17.7, 1e100, -1e100
        };
        for (double v : test_vals) {
            assert(up(v) == std::nextafter(v, std::numeric_limits<double>::infinity()));
            assert(dn(v) == std::nextafter(v, -std::numeric_limits<double>::infinity()));
        }
    }
    // The optional worker API has no path to a global PASS or a COMPLETE trace.
    const std::string mode = argc>1 ? argv[1] : "";
    const bool single = mode=="--root", preflight = mode=="--preflight";
    unsigned selected=0;
    if(single) {
        if(argc!=5) return 2;
        const char* end=argv[2]+std::strlen(argv[2]);
        auto rc=std::from_chars(argv[2],end,selected);
        if(rc.ec!=std::errc{} || rc.ptr!=end || selected>=2048 ||
           std::to_string(selected)!=argv[2]) return 2;
#ifdef __linux__
        // Only the coordinator writes checkpoint files. Do not waste CPU after its death.
        const auto parent = getppid();
        if (prctl(PR_SET_PDEATHSIG,SIGTERM)!=0 || getppid()!=parent) return 2;
#endif
    } else if (preflight && argc!=4) return 2;
    if (argc < 3) {
        std::cerr << "Usage: " << argv[0] << " <qh_slab_inputs_r2.bits> 0.22508 [n_threads] [leaf_trace.tsv]\n";
        return 2;
    }
    const int input_arg = single ? 3 : (preflight ? 2 : 1);
    std::string in_path = argv[input_arg];
    if (std::string(argv[input_arg+1])!="0.22508") {std::cerr<<"Fixed target 0.22508 required\n";return 2;}
    // Exact binary64 strictly greater than 22508/100000, verified by Python Fraction.
    constexpr double target=0x1.ccf6be37de93bp-3;
    int n_threads = (single||preflight) ? 1 : (argc>=4 ? std::atoi(argv[3]) : omp_get_max_threads());
    if (n_threads<=0) return 2;
    omp_set_num_threads(n_threads);

    SectorBlocks blk;
    if (!load_sector_blocks(in_path, blk)) {
        std::cerr << "Failed to load " << in_path << "\n";
        return 1;
    }

    if(preflight) {
        std::cout << "F8A_R2_WORKER_V1\t2048\t" << std::hexfloat << target << "\n";
        return std::cout.flush() ? 0 : 2;
    }

    auto t0 = std::chrono::steady_clock::now();
    const double TWO_PI_UB = up(2.0 * PI_HI);
    if(!single) {
        std::cout << "========================================================================================\n";
        std::cout << "F8a STEP 3: RIGOROUS 3-STAGE 2D CERTIFICATION ON ENTIRE Q_h SLAB [0, 1] x [0, 2*pi]\n";
        std::cout << "Target: P_H(q, p, theta) > " << std::setprecision(10) << target << " | Threads: " << n_threads << "\n";
        std::cout << "========================================================================================\n" << std::flush;
    }

    // Seed initial 32 x 64 grid (only 2048 coarse boxes!)
    const int NP0 = 32, NT0 = 64;
    std::vector<Box> init_boxes;
    init_boxes.reserve(NP0 * NT0);
    for (int i = 0; i < NP0; ++i) {
        double pl = (i == 0) ? 0.0 : (static_cast<double>(i) / NP0);
        double ph = (i + 1 == NP0) ? 1.0 : (static_cast<double>(i + 1) / NP0);
        for (int j = 0; j < NT0; ++j) {
            double tl = (j == 0) ? 0.0 : (TWO_PI_UB * static_cast<double>(j) / NT0);
            double th = (j + 1 == NT0) ? TWO_PI_UB : (TWO_PI_UB * static_cast<double>(j + 1) / NT0);
            init_boxes.push_back(Box{Iv(pl, ph), Iv(tl, th), 0});
        }
    }

    const bool write_leaves=single || argc>=5;
    std::vector<std::vector<Leaf>> traces(write_leaves?init_boxes.size():0);
    std::atomic<long long> cnt_fvdg{0}, cnt_fock0{0}, cnt_fock2{0}, cnt_s2_evals{0}, cnt_s3_evals{0};
    std::atomic<int> max_N_used{0};
    std::atomic<long long> numeric_failures{0};
    std::atomic<bool> fp_failure{false};
    std::vector<std::pair<Box, double>> unresolved;
    double min_cert_lb = 1.0;
    std::mutex mtx;

    // Unified 3-stage adaptive branch-and-bound in parallel across all 8 cores!
    #pragma omp parallel
    {
        auto check_worker = [&]() {
            try { check_fp_environment(); }
            catch (const NumericFailure& e) {
                if (!fp_failure.exchange(true)) {
                    std::lock_guard<std::mutex> lk(mtx);
                    std::cerr << "FP failure in worker " << omp_get_thread_num()
                              << ": " << e.what() << "\n";
                }
            }
        };
        check_worker();
        long long l_fvdg = 0, l_f0 = 0, l_f2 = 0;
        int l_maxN = 0;
        double l_min_lb = 1.0;
        std::vector<std::pair<Box, double>> l_unres;

        #pragma omp barrier
        #pragma omp for schedule(dynamic, 1)
        for (size_t idx = 0; idx < init_boxes.size(); ++idx) {
            if(single && selected!=idx) continue;
            check_worker();
            if(fp_failure.load()) {l_unres.push_back({init_boxes[idx],0}); continue;}
            std::vector<Box> st;
            st.push_back(init_boxes[idx]);
            while (!st.empty()) {
                Box b = st.back();
                st.pop_back();
                try {

                // Stage 1: Instant FvdG + Inequality (A) screening
                double lb1 = screen_fvdg(blk, b.P, b.Th);
                if (std::isfinite(lb1) && lb1 > target) {
                    if(write_leaves) traces[idx].push_back({b,1,lb1,0});
                    ++l_fvdg;
                    if (lb1 < l_min_lb) l_min_lb = lb1;
                    continue;
                }

                // Pure-sector boundary guard: only split the strip touching p=0 or p=1 (never infinite!)
                if (b.P.l == 0.0 || b.P.h == 1.0) {
                    if (b.depth < 35) {
                        double m = (b.P.l == 0.0) ? (b.P.h * 0.25) : (1.0 - (1.0 - b.P.l) * 0.25);
                        st.push_back(Box{Iv(b.P.l, m), b.Th, b.depth + 1, b.path*2});
                        st.push_back(Box{Iv(m, b.P.h), b.Th, b.depth + 1, b.path*2+1});
                    } else {
                        l_unres.push_back({b, lb1});
                    }
                    continue;
                }

                // KEY SPEEDUP: If center point FvdG is strictly above target + 0.002, Stage 1 WILL prune
                // after 1-2 cheap splits — NEVER waste a Fock call on boxes that FvdG can prune!
                if (point_fvdg_heuristic(blk, b.P.mid(), b.Th.mid()) > target + 0.002 && b.depth < 20) {
                    if (b.P.wid() * 12.0 >= b.Th.wid()) {
                        double m = b.P.mid();
                        st.push_back(Box{Iv(b.P.l, m), b.Th, b.depth + 1, b.path*2});
                        st.push_back(Box{Iv(m, b.P.h), b.Th, b.depth + 1, b.path*2+1});
                    } else {
                        double m = b.Th.mid();
                        st.push_back(Box{b.P, Iv(b.Th.l, m), b.depth + 1, b.path*2});
                        st.push_back(Box{b.P, Iv(m, b.Th.h), b.depth + 1, b.path*2+1});
                    }
                    continue;
                }

                // Stage 2: Fast 0th-order Fock + thermal-BBP perturbation (real symmetric)
                long long s2n = cnt_s2_evals.fetch_add(1, std::memory_order_relaxed) + 1;
                double lb2 = 0.0, cph2 = 0.0;
                int N2 = 0;
                bool ok2 = certify_fock_order0(blk, b.P, b.Th, target, lb2, cph2, N2);
                if (!single && s2n % 1000 == 0) {
                    std::lock_guard<std::mutex> lk(mtx);
                    std::cout << "[prog] s2_evals=" << s2n << " s3_evals=" << cnt_s3_evals.load()
                              << " box p=[" << b.P.l << "," << b.P.h << "] th=[" << b.Th.l << "," << b.Th.h
                              << "] ok2=" << ok2 << " cph2=" << cph2 << " lb2=" << lb2 << " N2=" << N2
                              << " d=" << b.depth << "\n" << std::flush;
                }
                if (N2 > l_maxN) l_maxN = N2;
                if (ok2 && std::isfinite(lb2) && lb2 > target) {
                    if(write_leaves) traces[idx].push_back({b,2,lb2,N2});
                    ++l_f0;
                    if (lb2 < l_min_lb) l_min_lb = lb2;
                    continue;
                }

                // Stage 3: Only invoke 2nd-order affine-corner jet certifier when center P_H is close to target
                // (margin < 0.002) and box is moderately refined (hp <= 0.002, ht <= 0.04)!
                bool try_ord2 = (ok2 && (cph2 - target < 0.002) && b.P.wid() <= 0.004 && b.Th.wid() <= 0.08);
                if (try_ord2) {
                    long long s3n = cnt_s3_evals.fetch_add(1, std::memory_order_relaxed) + 1;
                    FockResult r3 = certify_fock_order2(blk, b.P, b.Th);
                    if (!single && (s3n <= 10 || s3n % 200 == 0)) {
                        std::lock_guard<std::mutex> lk(mtx);
                        std::cout << "[prog S3] #" << s3n << " p=[" << b.P.l << "," << b.P.h
                                  << "] th=[" << b.Th.l << "," << b.Th.h << "] ok=" << r3.ok
                                  << " lb=" << r3.ph_lb << " corner=" << r3.corner_ph
                                  << " rem=" << r3.rem_total << " tail=" << r3.tail_err
                                  << " N=" << r3.N_used << " d=" << b.depth << "\n" << std::flush;
                    }
                    if (r3.N_used > l_maxN) l_maxN = r3.N_used;
                    if (r3.ok && std::isfinite(r3.ph_lb) && r3.ph_lb > target) {
                        if(write_leaves) traces[idx].push_back({b,3,r3.ph_lb,r3.N_used});
                        ++l_f2;
                        if (r3.ph_lb < l_min_lb) l_min_lb = r3.ph_lb;
                        continue;
                    }
                    if (b.depth >= 26 || (b.P.wid() < 1e-8 && b.Th.wid() < 1e-7)) {
                        l_unres.push_back({b, r3.ok ? r3.ph_lb : lb2});
                        continue;
                    }
                    bool split_p = (r3.ok && (r3.rem_p_contrib > 0.0 || r3.rem_t_contrib > 0.0))
                                   ? (r3.rem_p_contrib >= r3.rem_t_contrib)
                                   : (b.P.wid() * 20.0 >= b.Th.wid());
                    if (split_p) {
                        double m = b.P.mid();
                        st.push_back(Box{Iv(b.P.l, m), b.Th, b.depth + 1, b.path*2});
                        st.push_back(Box{Iv(m, b.P.h), b.Th, b.depth + 1, b.path*2+1});
                    } else {
                        double m = b.Th.mid();
                        st.push_back(Box{b.P, Iv(b.Th.l, m), b.depth + 1, b.path*2});
                        st.push_back(Box{b.P, Iv(m, b.Th.h), b.depth + 1, b.path*2+1});
                    }
                    continue;
                }

                // Otherwise subdivide along scaled width (ratio ~15 between p and theta sensitivities!)
                if (b.depth >= 26) {
                    l_unres.push_back({b, std::max(lb1, lb2)});
                    continue;
                }
                if (b.P.wid() * 15.0 >= b.Th.wid()) {
                    double m = b.P.mid();
                    st.push_back(Box{Iv(b.P.l, m), b.Th, b.depth + 1, b.path*2});
                    st.push_back(Box{Iv(m, b.P.h), b.Th, b.depth + 1, b.path*2+1});
                } else {
                    double m = b.Th.mid();
                    st.push_back(Box{b.P, Iv(b.Th.l, m), b.depth + 1, b.path*2});
                    st.push_back(Box{b.P, Iv(m, b.Th.h), b.depth + 1, b.path*2+1});
                }
                } catch (const NumericFailure& e) {
                    if (numeric_failures.fetch_add(1)==0) {
                        std::lock_guard<std::mutex> lk(mtx);
                        std::cerr << "First numeric failure root=" << idx << " path=" << b.path
                                  << " depth=" << b.depth << ": " << e.what() << "\n";
                    }
                    l_unres.push_back({b,0.0});
                }
            }
        }
        check_worker();
        cnt_fvdg.fetch_add(l_fvdg, std::memory_order_relaxed);
        cnt_fock0.fetch_add(l_f0, std::memory_order_relaxed);
        cnt_fock2.fetch_add(l_f2, std::memory_order_relaxed);
        std::lock_guard<std::mutex> lk(mtx);
        if (l_min_lb < min_cert_lb) min_cert_lb = l_min_lb;
        if (l_maxN > max_N_used.load()) max_N_used.store(l_maxN);
        unresolved.insert(unresolved.end(), l_unres.begin(), l_unres.end());
    }

    const bool complete=unresolved.empty() && !fp_failure.load() && numeric_failures.load()==0;
    if(single) {
        if(!complete || traces[selected].empty()) {
            std::cerr << "Root " << selected << " failed, unresolved=" << unresolved.size()
                      << " fp=" << fp_failure.load() << " numeric=" << numeric_failures.load() << "\n";
            return 1;
        }
        // One private stream, consumed only after a successful process exit.
        std::cout.imbue(std::locale::classic());
        std::cout << "F8A_R2_ROOT_V1\t" << selected << "\n";
        write_rows(std::cout,selected,traces[selected]);
        std::cout << "END_ROOT\t" << cnt_fvdg.load() << '\t' << cnt_fock0.load() << '\t'
                  << cnt_fock2.load() << '\t' << std::hexfloat << min_cert_lb << "\n";
        return std::cout.flush() ? 0 : 2;
    }

    auto t1 = std::chrono::steady_clock::now();
    std::cout << "Completed in " << std::chrono::duration<double>(t1 - t0).count() << "s:\n"
              << "  Stage 1 (FvdG / Ineq A) pruned : " << cnt_fvdg.load() << " leaves\n"
              << "  Stage 2 (Fock 0th + BBP) pruned: " << cnt_fock0.load() << " leaves\n"
              << "  Stage 3 (Fock 2nd-order) pruned: " << cnt_fock2.load() << " leaves\n"
              << "  Total certified leaves         : " << (cnt_fvdg.load() + cnt_fock0.load() + cnt_fock2.load()) << "\n"
              << "  Max Fock cutoff N used         : " << max_N_used.load() << "\n"
              << "  Min certified lower bound P_H  : " << std::setprecision(17) << min_cert_lb
              << " (target > " << target << ")\n"
              << "  Unresolved cells               : " << unresolved.size() << "\n"
              << "  FP failure                     : " << fp_failure.load() << "\n"
              << "  Numeric failures               : " << numeric_failures.load() << "\n";

    if (write_leaves && !write_trace(argv[4],traces,complete,cnt_fvdg.load(),cnt_fock0.load(),
                                     cnt_fock2.load(),min_cert_lb)) {
        std::cerr << "Leaf trace write failed\n";
        return 2;
    }
    if (complete) {
        std::cout << "\nPASS: RIGOROUSLY CERTIFIED P_H(q, p, theta) > " << std::setprecision(10) << target
                  << " FOR ALL q in Q_h, ALL p in [0, 1], ALL theta in [0, 2*pi]!\n";
        return 0;
    } else {
        std::cout << "\nINCOMPLETE: " << unresolved.size() << " unresolved cells remain:\n";
        for (size_t i = 0; i < std::min<size_t>(unresolved.size(), 10); ++i) {
            const auto& [b, lb] = unresolved[i];
            std::cout << "  p=[" << b.P.l << "," << b.P.h << "] th=[" << b.Th.l << "," << b.Th.h << "] lb=" << lb << "\n";
        }
        return 1;
    }
}
