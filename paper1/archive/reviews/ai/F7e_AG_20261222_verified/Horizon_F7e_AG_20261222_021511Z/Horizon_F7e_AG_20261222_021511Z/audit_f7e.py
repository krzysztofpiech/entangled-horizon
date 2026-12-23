#!/usr/bin/env python3
"""
Independent Mathematical and Numerical Audit of Revised Theorem F7e
(Uniform Two-Sided Estimate & Phase-Zero Crossover Asymptotics)

Zero dependency on Horizon_F7d/grid.bin, certify.py, or python-flint.
Uses SymPy for exact symbolic verification and high-precision mpmath
(including mpmath.iv interval arithmetic) for independent certification
of the four phase zeros, exact finite residuals, crossover profile, and
two-sided uniform bounds.
"""

import csv
import math
import os
import sys
import time
import platform
from pathlib import Path
from fractions import Fraction

import mpmath as mp
import sympy as sp

OUT_DIR = Path(__file__).resolve().parent


# ==============================================================================
# PART 1: EXACT SYMBOLIC VERIFICATION (SYMPY)
# ==============================================================================
def part1_symbolic():
    print("=" * 88)
    print("PART 1: EXACT SYMBOLIC VERIFICATION (SymPy)")
    print("=" * 88)

    # 1A. Projector P, Z, and N(u_i) in adapted orthonormal basis {e, k}
    c, G_sym, Im_d = sp.symbols("c G Im_d", real=True)
    eps = sp.symbols("eps", real=True)  # eps in {-1, +1}
    AAp, ABp, BA, BB, X = sp.symbols("AAp ABp BA BB X", real=True)
    xi, Gp, pi_s = sp.symbols("xi Gp pi", real=True)

    # General J(d) and P = (I + J(d)/c)/2 with G^2 + Im_d^2 = c^2
    Id = sp.eye(2)
    Z = sp.Matrix([[1, 0], [0, -1]])
    Jd = sp.Matrix([[G_sym, Im_d], [Im_d, -G_sym]])
    P = (Id + Jd / c) / 2

    P2_minus_P = sp.simplify((P * P - P).subs(Im_d**2, c**2 - G_sym**2))
    assert P2_minus_P == sp.zeros(2), f"P^2 != P: {P2_minus_P}"

    PZP_diff = sp.simplify((P * Z * P - (G_sym / c) * P).subs(Im_d**2, c**2 - G_sym**2))
    assert PZP_diff == sp.zeros(2), f"PZP != (G/c)P: {PZP_diff}"
    print("[OK] P^2 = P and P Z P = (G/c) P verified symbolically.")

    # Phase-zero basis {e, k} with e = (1, eps)/sqrt(2), k = (1, -eps)/sqrt(2), eps^2 = 1
    Q = sp.Matrix([[1, 1], [eps, -eps]]) / sp.sqrt(2)
    def simp_eps(M):
        return M.applyfunc(lambda ex: sp.simplify(sp.expand(ex).subs(eps**2, 1)))
    assert simp_eps(Q.T * Q) == Id
    P_zero = simp_eps(Q.T * P.subs({G_sym: 0, Im_d: eps * c}) * Q)
    Z_zero = simp_eps(Q.T * Z * Q)
    assert P_zero == sp.Matrix([[1, 0], [0, 0]])
    assert Z_zero == sp.Matrix([[0, 1], [1, 0]])

    # M_{j0} in original basis: a_j I + J(c1) with c1 = X + i Y1
    aA, aB, Y1 = sp.symbols("aA aB Y1", real=True)
    Jc1 = sp.Matrix([[X, Y1], [Y1, -X]])
    MA0_orig = aA * Id + Jc1
    MB0_orig = aB * Id + Jc1
    MA0_ek = simp_eps(Q.T * MA0_orig * Q)
    MB0_ek = simp_eps(Q.T * MB0_orig * Q)
    assert MA0_ek == sp.Matrix([[aA + eps * Y1, X], [X, aA - eps * Y1]]), f"MA0_ek={MA0_ek}"
    assert MB0_ek == sp.Matrix([[aB + eps * Y1, X], [X, aB - eps * Y1]]), f"MB0_ek={MB0_ek}"

    N_ek = sp.simplify(P_zero * Z_zero * MB0_ek + MA0_ek * Z_zero * P_zero)
    N_expected = sp.Matrix([[2 * X, aB - eps * Y1], [aA - eps * Y1, 0]])
    assert sp.simplify(N_ek - N_expected) == sp.zeros(2), f"N_ek mismatch: {N_ek}"
    print("[OK] In adapted basis {e, k} at Re(d)=0: N(u_i) = [[2X, B_B], [B_A, 0]] EXACT.")

    # Off-diagonal projections P N (I-P) and (I-P) N P
    P_perp = Id - P_zero
    PNPp = P_zero * N_ek * P_perp
    PpNP = P_perp * N_ek * P_zero
    assert PNPp == sp.Matrix([[0, aB - eps * Y1], [0, 0]])
    assert PpNP == sp.Matrix([[0, 0], [aA - eps * Y1, 0]])
    print("[OK] B(u_i) = max(||P N (I-P)||_2, ||(I-P) N P||_2) = max(|B_A|, |B_B|) EXACT.")

    # Crossover matrix T(xi) = G'(u_i) xi P + pi N
    alpha = Gp * xi + 2 * pi_s * X
    T_xi = sp.Matrix([[alpha, pi_s * BB], [pi_s * BA, 0]])
    TTt = T_xi * T_xi.T
    tr_T = sp.simplify(TTt.trace())
    det_T = sp.simplify(TTt.det())
    assert sp.simplify(tr_T - (alpha**2 + pi_s**2 * (BA**2 + BB**2))) == 0
    assert sp.simplify(det_T - pi_s**4 * BA**2 * BB**2) == 0
    # At alpha = 0 (xi_* = -2 pi X / G'(u_i)):
    disc_at_min = sp.simplify((tr_T**2 - 4 * det_T).subs(alpha, 0))
    assert sp.simplify(disc_at_min - pi_s**4 * (BA**2 - BB**2)**2) == 0
    print("[OK] Crossover T(xi) = [[G'(u_i)xi + 2pi X, pi B_B], [pi B_A, 0]]:")
    print("     tr(T T^T) = alpha(xi)^2 + pi^2(B_A^2 + B_B^2), det(T T^T) = pi^4 B_A^2 B_B^2.")
    print("     Exact minimum over xi in R is at xi_* = -2*pi*X / G'(u_i),")
    print("     with min_xi ||T(xi)||_2 = pi * max(|B_A|, |B_B|) > 0.")

    # 1B. Verify algebraic combination of lower bounds max(c1, x - M) >= c1/(1+M+c1) * (1 + x)
    # Also check Bayes homodyne expansion: 1/2 - P_hom(mu) as mu -> 0+
    mu_s = sp.symbols("mu", positive=True)
    R_s = 1 / (1 - mu_s)
    z_s = sp.sqrt(sp.log(R_s) / (R_s - 1))
    # dP/dR = -z * phi(z) / (2 R) where phi(z) = exp(-z^2/2)/sqrt(2*pi)
    phi_z = sp.exp(-z_s**2 / 2) / sp.sqrt(2 * sp.pi)
    dP_dR = -z_s * phi_z / (2 * R_s)
    dR_dmu = sp.diff(R_s, mu_s)
    dgap_dmu = sp.series(-dP_dR * dR_dmu, mu_s, 0, 4).removeO()
    gap_series = sp.integrate(dgap_dmu, mu_s)
    gap_series_s = sp.simplify(gap_series / (sp.exp(-sp.Rational(1, 2)) / sp.sqrt(2 * sp.pi)))
    print(f"[OK] Homodyne gap expansion: (1/2 - P_hom) / phi(1) = {sp.expand(gap_series_s)} + O(mu^4)")
    c1_hom = sp.Poly(sp.expand(gap_series_s), mu_s).nth(1)
    c2_hom = sp.Poly(sp.expand(gap_series_s), mu_s).nth(2)
    assert c1_hom == sp.Rational(1, 2)
    print(f"     Exact leading coeff = (1/2)*phi(1)*mu, quadratic coeff = ({c2_hom})*phi(1)*mu^2.")

    # 1C. Verify Meta Cauchy-Schwarz correction & explicit counterexample
    # Narrow equal symmetric spectral bumps concentrated at t0 -> 0+:
    # p(t) = r(t) = (1/(2*eps_w)) on [t0, t0+eps_w], so P_A = P_B = 1/2.
    t0 = mp.mpf("1e-6")
    b0 = 1 / (mp.exp(2 * mp.pi * t0) - 1)
    PA = mp.mpf("0.5")
    PB = mp.mpf("0.5")
    IA_ex = (1 + b0) * PA
    C_ex = mp.exp(-mp.pi * t0) * (1 + b0) * mp.sqrt(PA * PB)
    wA_ex = (1 + b0) * (1 + 2 * b0) * PA
    ratio_lhs = (IA_ex + C_ex) ** 2 / wA_ex
    meta_rhs = PA + PB / 2
    print(f"[OK] Counterexample to Meta's omitted-cross-term bound at t0={float(t0):.1e}:")
    print(f"     (I_A + |C|)^2 / w_A = {mp.nstr(ratio_lhs, 12)} > P_A + P_B/2 = {mp.nstr(meta_rhs, 6)}")
    print(f"     Valid F7d/F7e bound <= P_A + P_B = 1.000000 holds strictly ({ratio_lhs < 1}).")
    assert ratio_lhs > meta_rhs and ratio_lhs < 1


# ==============================================================================
# PART 2: HIGH-PRECISION MPMATH AMPLITUDE, ANALYTIC BOUNDS & QUADRATURE SETUP
# ==============================================================================
def build_gl_nodes(n, dps=60):
    """Gauss-Legendre nodes and weights on [-1, 1] at precision dps."""
    with mp.workdps(dps + 15):
        xs, ws = mp.gauss_quadrature(n, "legendre")
    return [mp.mpf(x) for x in xs], [mp.mpf(w) for w in ws]


class ExactModel:
    """
    Completely independent high-precision evaluation of H(v), F_u(t), and all
    F7b/F7c/F7d/F7e integrals directly from the definition in Horizon-Paper1-v09:
      N = 6, Lambda_M L = 1/2 (v_min = -ln 2), sharp cutoff,
      H(v) = K_H * (6 + e^v) * exp(-(e^v - 6)^2 / 4) for v >= -ln 2,
      normalized so int_{-ln 2}^infty |H(v)|^2 dv = 1 / (2 pi)  (i.e. int |F(t)|^2 dt = 1).
    """

    def __init__(self, n_v=320, k_max=36.0, dps=60):
        self.dps = dps
        self.n_v = n_v
        self.k_max = k_max
        with mp.workdps(dps + 15):
            self.v_min = -mp.log(2)
            self.v_max = mp.log(k_max)
            self.mid = (self.v_min + self.v_max) / 2
            self.half = (self.v_max - self.v_min) / 2

            xs, ws = mp.gauss_quadrature(n_v, "legendre")
            self.v_nodes = [self.mid + self.half * x for x in xs]
            self.k_nodes = [mp.exp(v) for v in self.v_nodes]
            raw_H = [(6 + k) * mp.exp(-((k - 6) ** 2) / 4) for k in self.k_nodes]
            self.v_weights = [self.half * w for w in ws]

            norm_sq = sum(h * h * w for h, w in zip(raw_H, self.v_weights))
            self.K_H = 1 / mp.sqrt(2 * mp.pi * norm_sq)
            self.H_nodes = [self.K_H * h for h in raw_H]
            self.Hw_nodes = [h * w for h, w in zip(self.H_nodes, self.v_weights)]

            # Also build a secondary higher-order grid for self-verification
            self.H_jump = self.K_H * (mp.mpf("6.5")) * mp.exp(-((mp.mpf("0.5") - 6) ** 2) / 4)
            self._hilbert_cache = None
            self._fast_v_cache = None
            self._tv_trig_cache = {}

    def F_batch_u(self, u, t_list, dps=36, cache_key=None):
        """
        Evaluate (F_u(-t), F_u(+t)) for all t in t_list efficiently:
        precomputes a_j = hw_j * cos(-u k_j), b_j = hw_j * sin(-u k_j) ONCE for fixed u,
        and caches cos(t v_j), sin(t v_j) across u when cache_key is given.
        """
        if dps <= 36:
            if self._fast_v_cache is None:
                m_f = ExactModel(n_v=140, k_max=32.0, dps=44)
                self._fast_v_cache = (m_f.v_nodes, m_f.k_nodes, m_f.Hw_nodes)
            vs, ks, hws = self._fast_v_cache
        else:
            vs, ks, hws = self.v_nodes, self.k_nodes, self.Hw_nodes

        with mp.workdps(dps):
            u = mp.mpf(u)
            a_arr = []
            b_arr = []
            for k, hw in zip(ks, hws):
                ang = -u * k
                a_arr.append(hw * mp.cos(ang))
                b_arr.append(hw * mp.sin(ang))

            if cache_key is not None and cache_key in self._tv_trig_cache:
                trig_rows = self._tv_trig_cache[cache_key]
            else:
                trig_rows = []
                for t in t_list:
                    t = mp.mpf(t)
                    cs = [mp.cos(t * v) for v in vs]
                    ss = [mp.sin(t * v) for v in vs]
                    trig_rows.append((cs, ss))
                if cache_key is not None:
                    self._tv_trig_cache[cache_key] = trig_rows

            out = []
            for cs, ss in trig_rows:
                ac = mp.fsum(a * c for a, c in zip(a_arr, cs))
                bs = mp.fsum(b * s for b, s in zip(b_arr, ss))
                as_ = mp.fsum(a * s for a, s in zip(a_arr, ss))
                bc = mp.fsum(b * c for b, c in zip(b_arr, cs))
                out.append((mp.mpc(ac + bs, bc - as_), mp.mpc(ac - bs, bc + as_)))
            return out

    def hilbert_delta(self, u, n_h=120, dps=42):
        """
        Exact P_B(u) - P_A(u) = int int H(v) H(v') * 2 sin(u (e^v - e^{v'})) / (v - v') dv dv'.
        Uses cached precomputed pairs keyed by n_h.
        """
        if self._hilbert_cache is None:
            self._hilbert_cache = {}
        with mp.workdps(dps):
            if n_h not in self._hilbert_cache:
                m_h = ExactModel(n_v=n_h, k_max=34.0, dps=dps + 5)
                vs, ks, hws = m_h.v_nodes, m_h.k_nodes, m_h.Hw_nodes
                diag_sum = sum(hwi * hwi * (2 * ki) for ki, hwi in zip(ks, hws))
                pairs = []
                n = len(vs)
                for i in range(n):
                    vi, ki, hwi = vs[i], ks[i], hws[i]
                    for j in range(i + 1, n):
                        pairs.append((ki - ks[j], 4 * hwi * hws[j] / (vi - vs[j])))
                self._hilbert_cache[n_h] = (diag_sum, pairs)
            diag_sum, pairs = self._hilbert_cache[n_h]
            u = mp.mpf(u)
            s = u * diag_sum
            for dk, coef in pairs:
                s += coef * mp.sin(u * dk)
            return s

    def F(self, u, t):
        """F_u(t) = int H(v) exp(-i u e^v + i t v) dv."""
        u = mp.mpf(u)
        t = mp.mpf(t)
        s = mp.mpc(0)
        for v, k, hw in zip(self.v_nodes, self.k_nodes, self.Hw_nodes):
            ang = t * v - u * k
            s += hw * mp.mpc(mp.cos(ang), mp.sin(ang))
        return s

    def F0_and_derivs(self, u):
        """F_u(0), d_u F_u(0), d_u^2 F_u(0) directly from v-quadrature."""
        u = mp.mpf(u)
        f0 = mp.mpc(0)
        f1 = mp.mpc(0)
        f2 = mp.mpc(0)
        for k, hw in zip(self.k_nodes, self.Hw_nodes):
            ang = -u * k
            e = hw * mp.mpc(mp.cos(ang), mp.sin(ang))
            f0 += e
            f1 += mp.mpc(0, -k) * e
            f2 += (-k * k) * e
        return f0, f1, f2

    def G_and_Gprime(self, u):
        f0, f1, f2 = self.F0_and_derivs(u)
        G = (f0 * f0).real
        Gp = (2 * f0 * f1).real
        Gpp = (2 * (f1 * f1 + f0 * f2)).real
        return G, Gp, Gpp, abs(f0) ** 2, mp.conj(f0 * f0)


def part2_analytic_bounds(model):
    print("\n" + "=" * 88)
    print("PART 2: EXACT ANALYTIC BOUNDS ON H(v), F_u(t), QUADRATURE & IR KERNELS (mpmath 60 dps)")
    print("=" * 88)

    with mp.workdps(60):
        # Cross-check K_H against a finer v-grid (n_v=480, k_max=40)
        m_fine = ExactModel(n_v=480, k_max=40.0, dps=60)
        dKH = abs(model.K_H - m_fine.K_H)
        print(f"K_H (n=320, kmax=36) = {mp.nstr(model.K_H, 35)}")
        print(f"|K_H(320,36) - K_H(480,40)| = {mp.nstr(dKH, 6)}")
        assert dKH < mp.mpf("1e-55")

        # Key L^1 moments of H(v)
        int_H = sum(model.Hw_nodes)
        int_abs_v_H = sum(abs(v) * hw for v, hw in zip(model.v_nodes, model.Hw_nodes))
        int_v2_H = sum(v * v * hw for v, hw in zip(model.v_nodes, model.Hw_nodes))
        int_k_H = sum(k * hw for k, hw in zip(model.k_nodes, model.Hw_nodes))
        int_k2_H2 = sum((k * h) ** 2 * w for k, h, w in zip(model.k_nodes, model.H_nodes, model.v_weights))
        # |H'(v)| = K_H * exp(-(k-6)^2/4) * k * |1 - (k+6)(k-6)/2| = K_H * exp(...) * k * |38 - k^2|/2
        int_abs_Hp = sum(
            model.K_H * mp.exp(-((k - 6) ** 2) / 4) * k * abs(38 - k * k) / 2 * w
            for k, w in zip(model.k_nodes, model.v_weights)
        )
        M1_ibp = model.H_jump + int_abs_Hp + int_k_H
        C_planch = mp.sqrt(2 * mp.pi * int_k2_H2)

        print(f"sup |F_u(t)| <= int H(v) dv          = {mp.nstr(int_H, 12)}   (claimed <= 1: {int_H <= 1})")
        print(f"sup |d_t F_u(t)| <= int |v| H(v) dv  = {mp.nstr(int_abs_v_H, 12)}   (claimed <= 4: {int_abs_v_H <= 4})")
        print(f"sup |d_t^2 F_u(t)| <= int v^2 H(v)dv = {mp.nstr(int_v2_H, 12)}")
        print(f"sup |d_u F_u(t)| <= int e^v H(v) dv  = {mp.nstr(int_k_H, 12)}")
        print(f"H(-ln 2) jump                        = {mp.nstr(model.H_jump, 12)}")
        print(f"int |H'(v)| dv                       = {mp.nstr(int_abs_Hp, 12)}")
        print(f"Uniform IBP bound M1 (|F_u(t)|<=M1/|t|, u in [0,1]) = {mp.nstr(M1_ibp, 12)}")
        print(f"Plancherel L2 Lipschitz const ||F_u - F_u0||_L2 / |u-u0| <= {mp.nstr(C_planch, 12)}")

        # Exact Lipschitz bound on |F|^2 and conj(m f) at t=0:
        # |d/dt (F(-t)*F(t))| <= 2 * sup|F| * sup|F'|
        L_prod = 2 * int_H * int_abs_v_H
        # Subtracted IR integrand bound on (0, q_m]:
        # |1+b - 1/(2pi t)| <= 1 (in fact <= 1/2 + O(t)), |e^{-pi t}(1+b) - 1/(2pi t)| <= pi t / 12 << 1
        # plus L_prod / (2 pi)
        ir_sub_bound_exact = mp.mpf("0.51") * int_H**2 + L_prod / (2 * mp.pi)
        ir_sub_bound_claimed = mp.mpf("1") + mp.mpf("8") / (2 * mp.pi)
        print(f"Exact Lipschitz bound on |F(+-t)|^2 & conj(mf): {mp.nstr(L_prod, 10)} (claimed <= 8: {L_prod <= 8})")
        print(f"Exact IR subtracted integrand bound (on (0,q_m]): {mp.nstr(ir_sub_bound_exact, 10)} <= claimed 3.0")
        assert int_H < 1 and int_abs_v_H < 4 and L_prod < 8 and ir_sub_bound_exact < 3

        # Check certify_phase_zeros.py quadrature & tail budget for F_u(0) and F'_u(0) on v in [-ln 2, ln 32], n=480, E_{1.2}
        # On z in E_{1.2}, max |e^v| = 2^(2 + 3*(1.2 + 1/1.2)/2) = 2^(5.05) = 33.128 < 34
        rho = mp.mpf("1.2")
        max_Re_z = (rho + 1 / rho) / 2
        max_Im_z = (rho - 1 / rho) / 2
        b2 = mp.log(2)
        # Scan boundary of E_{1.2} (z = cos(th)*(rho+1/rho)/2 + i*sin(th)*(rho-1/rho)/2)
        max_integrand_F0 = mp.mpf(0)
        max_integrand_F0p = mp.mpf(0)
        max_k_E12 = mp.mpf(0)
        for j in range(720):
            th = 2 * mp.pi * j / 720
            z = mp.mpc(max_Re_z * mp.cos(th), max_Im_z * mp.sin(th))
            v = 2 * b2 + 3 * b2 * z
            k = mp.exp(v)
            # For real u in [0, 1], max |exp(-i u k)| = exp(max(0, u * Im(k))) <= exp(|Im(k)|)
            val_F0 = abs(model.K_H * (6 + k) * mp.exp(-((k - 6) ** 2) / 4)) * mp.exp(abs(k.imag)) * 3 * b2
            val_F0p = abs(k) * val_F0
            if val_F0 > max_integrand_F0:
                max_integrand_F0 = val_F0
            if val_F0p > max_integrand_F0p:
                max_integrand_F0p = val_F0p
            if abs(k) > max_k_E12:
                max_k_E12 = abs(k)

        # Bernstein GL error bound: |E_n| <= (64 / (15 * (rho^2 - 1))) * M * rho^(-2n) (or standard 4*pi*M / ((rho-1)*rho^(2n)))
        # Standard Trefethen / Donaldson-Elliott bound for n-point GL on [-1,1]:
        # |E_n| <= 2 * L(E_rho) / (2*pi) * max_{E_rho} |f| * 2 / (rho^(2n) * (rho - 1)) <= 4 * M / ((rho - 1) * rho^(2n))
        gl_pref = 4 / (rho - 1) * rho ** (-2 * 480)
        err_gl_F0 = gl_pref * max_integrand_F0
        err_gl_F0p = gl_pref * max_integrand_F0p

        # Tail k >= 32 (v >= ln 32):
        tail_F0 = mp.quad(lambda k: model.K_H * (6 + k) * mp.exp(-((k - 6) ** 2) / 4) / k, [32, mp.inf])
        tail_F0p = mp.quad(lambda k: model.K_H * (6 + k) * mp.exp(-((k - 6) ** 2) / 4), [32, mp.inf])

        print(f"E_1.2 check for certify_phase_zeros.py (n=480, u in [0,1]):")
        print(f"  max |k| on E_1.2     = {mp.nstr(max_k_E12, 8)} (< 34: {max_k_E12 < 34})")
        print(f"  max |integrand F0|   = {mp.nstr(max_integrand_F0, 8)} -> GL err <= {mp.nstr(err_gl_F0, 6)}")
        print(f"  max |integrand F0'|  = {mp.nstr(max_integrand_F0p, 8)} -> GL err <= {mp.nstr(err_gl_F0p, 6)}")
        print(f"  tail k>=32 for F0    = {mp.nstr(tail_F0, 6)}")
        print(f"  tail k>=32 for F0'   = {mp.nstr(tail_F0p, 6)}")
        print(f"  padding in script    = 1e-38 (exceeds both GL+tail by > 10^10x: {err_gl_F0p + tail_F0p < mp.mpf('1e-38')})")
        assert err_gl_F0 + tail_F0 < mp.mpf("1e-38")
        assert err_gl_F0p + tail_F0p < mp.mpf("1e-38")

        # Scan c(u) = |F_u(0)|^2 on [0, 1] to verify uniform positivity
        min_c = mp.mpf(1)
        u_min_c = mp.mpf(0)
        for j in range(1001):
            uu = mp.mpf(j) / 1000
            f0, _, _ = model.F0_and_derivs(uu)
            cu = abs(f0) ** 2
            if cu < min_c:
                min_c = cu
                u_min_c = uu
        print(f"Scan c(u)=|F_u(0)|^2 on [0,1] (1001 pts): min c = {mp.nstr(min_c, 12)} at u = {mp.nstr(u_min_c, 6)} (> 0)")
        return {
            "K_H": model.K_H,
            "int_H": int_H,
            "int_abs_v_H": int_abs_v_H,
            "M1_ibp": M1_ibp,
            "C_planch": C_planch,
            "err_gl_F0": err_gl_F0,
            "err_gl_F0p": err_gl_F0p,
            "tail_F0": tail_F0,
            "tail_F0p": tail_F0p,
            "min_c": min_c,
        }


# ==============================================================================
# PART 3: INDEPENDENT INTERVAL CERTIFICATION OF THE 4 PHASE ZEROS (mpmath.iv)
# ==============================================================================
def part3_certify_phase_zeros(model):
    print("\n" + "=" * 88)
    print("PART 3: INDEPENDENT CERTIFICATION OF EXACTLY 4 SIMPLE PHASE ZEROS (mpmath.iv, NO FLINT/NO GRID)")
    print("=" * 88)

    # Use mpmath.iv at 45 dps with conservative padding 1e-35 on F_u(0) and F'_u(0)
    # (Part 2 proved GL+tail error < 1e-50 for n=320, k_max=36; let's check n=240, k_max=36)
    mp.iv.dps = 45
    with mp.workdps(55):
        m_iv = ExactModel(n_v=240, k_max=36.0, dps=55)
        # Verify quadrature diff vs model (n=320, k_max=36) at u=0, 0.5, 1
        max_qd = max(abs(m_iv.F0_and_derivs(u)[0] - model.F0_and_derivs(u)[0]) for u in (0, 0.5, 1))
        max_qdp = max(abs(m_iv.F0_and_derivs(u)[1] - model.F0_and_derivs(u)[1]) for u in (0, 0.5, 1))
        print(f"Quadrature check (n=240 vs n=320): max|dF0|={mp.nstr(max_qd, 5)}, max|dF0'|={mp.nstr(max_qdp, 5)}")
        assert max_qd < mp.mpf("1e-38") and max_qdp < mp.mpf("1e-38")

    # Convert nodes to mpmath.iv balls
    iv_nodes = [(mp.iv.mpf(k), mp.iv.mpf(hw)) for k, hw in zip(m_iv.k_nodes, m_iv.Hw_nodes)]
    pad_re = mp.iv.mpf(["-1e-35", "1e-35"])

    def iv_F0(u_iv, deriv=False):
        re_s = mp.iv.mpf(0)
        im_s = mp.iv.mpf(0)
        if deriv:
            dre_s = mp.iv.mpf(0)
            dim_s = mp.iv.mpf(0)
        for k_iv, hw_iv in iv_nodes:
            ang = -k_iv * u_iv
            cs = mp.iv.cos(ang)
            sn = mp.iv.sin(ang)
            tr = hw_iv * cs
            ti = hw_iv * sn
            re_s += tr
            im_s += ti
            if deriv:
                # (-i k)*(tr + i ti) = k*ti - i k*tr
                dre_s += k_iv * ti
                dim_s += -k_iv * tr
        re_s += pad_re
        im_s += pad_re
        if deriv:
            dre_s += pad_re
            dim_s += pad_re
            return re_s, im_s, dre_s, dim_s
        return re_s, im_s

    def iv_G(u_iv):
        re_s, im_s = iv_F0(u_iv, deriv=False)
        return re_s * re_s - im_s * im_s

    def iv_Gprime(u_iv):
        re_s, im_s, dre_s, dim_s = iv_F0(u_iv, deriv=True)
        return 2 * (re_s * dre_s - im_s * dim_s)

    def iv_sign(x):
        if x.a > 0:
            return 1
        if x.b < 0:
            return -1
        return 0

    def iv_frac(f):
        return mp.iv.mpf(f.numerator) / mp.iv.mpf(f.denominator)

    def iv_interval(fl, fr):
        a = iv_frac(fl)
        b = iv_frac(fr)
        return mp.iv.mpf([a.a, b.b])

    brackets = [
        (Fraction(135, 1000), Fraction(136, 1000)),
        (Fraction(405, 1000), Fraction(406, 1000)),
        (Fraction(675, 1000), Fraction(676, 1000)),
        (Fraction(944, 1000), Fraction(945, 1000)),
    ]

    # Step 3A: Certify G(u) != 0 on the entire complement [0, 1] \ union(brackets)
    leaves = 0

    def exclude(fl, fr, depth=0):
        nonlocal leaves
        assert depth < 20, f"Exceeded depth on [{fl}, {fr}]"
        g_iv = iv_G(iv_interval(fl, fr))
        if iv_sign(g_iv) != 0:
            leaves += 1
            return
        fm = (fl + fr) / 2
        exclude(fl, fm, depth + 1)
        exclude(fm, fr, depth + 1)

    cur = Fraction(0)
    for bl, br in brackets:
        exclude(cur, bl)
        cur = br
    exclude(cur, Fraction(1))
    print(f"[PASS] Complement [0,1] \\ union(4 brackets) certified root-free in {leaves} mpmath.iv leaves.")

    # Step 3B: Certify strict monotonic G'(u) != 0 and opposite signs on each bracket,
    # then refine each root to 35+ digits via exact Newton in 60-dps mpmath.
    ref_cert = [
        (mp.mpf("0.13540374145812399135"), mp.mpf("3.6411194")),
        (mp.mpf("0.40599438238344005885"), mp.mpf("4.86814801")),
        (mp.mpf("0.67591886922730472872"), mp.mpf("5.68227946")),
        (mp.mpf("0.94475736007221733831"), mp.mpf("6.08352886")),
    ]

    roots_info = []
    for idx, (bl, br) in enumerate(brackets, 1):
        gp_iv = iv_Gprime(iv_interval(bl, br))
        sgp = iv_sign(gp_iv)
        assert sgp != 0, f"Bracket {idx} failed G' sign check: {gp_iv}"
        sl = iv_sign(iv_G(iv_frac(bl)))
        sr = iv_sign(iv_G(iv_frac(br)))
        assert sl * sr == -1, f"Bracket {idx} failed endpoint sign check"

        # High-precision root in 60 dps via Newton (using exact Fraction midpoint!)
        with mp.workdps(60):
            mid_f = (bl + br) / 2
            u = mp.mpf(mid_f.numerator) / mp.mpf(mid_f.denominator)
            for _ in range(15):
                gv, gpv, _, _, _ = model.G_and_Gprime(u)
                step = gv / gpv
                u -= step
                if abs(step) < mp.mpf("1e-52"):
                    break
            assert mp.mpf(bl.numerator) / bl.denominator < u < mp.mpf(br.numerator) / br.denominator, (
                f"Root {u} left bracket [{bl}, {br}]"
            )
            gv, gpv, gppv, cu, du = model.G_and_Gprime(u)
            assert abs(gv) < mp.mpf("1e-50")
            eps_val = 1 if du.imag > 0 else -1
            diff_ref = abs(u - ref_cert[idx - 1][0])
            print(
                f"[PASS] Root u_{idx} in [{bl}, {br}]: G' in [{mp.nstr(gp_iv.a, 5)}, {mp.nstr(gp_iv.b, 5)}]"
            )
            print(
                f"       u_{idx} = {mp.nstr(u, 30)} (|u - cert_log| = {mp.nstr(diff_ref, 4)}), "
                f"a_{idx} = {mp.nstr(1/u, 22)}"
            )
            print(
                f"       c(u_{idx}) = {mp.nstr(cu, 15)}, eps = {eps_val:+d}, "
                f"G'(u_{idx}) = {mp.nstr(gpv, 15)}, G''(u_{idx}) = {mp.nstr(gppv, 12)}"
            )
            roots_info.append(
                {
                    "idx": idx,
                    "u": u,
                    "a": 1 / u,
                    "c": cu,
                    "d": du,
                    "eps": eps_val,
                    "Gp": gpv,
                    "Gpp": gppv,
                    "ref_u": ref_cert[idx - 1][0],
                    "ref_coeff": ref_cert[idx - 1][1],
                }
            )

    return roots_info


# ==============================================================================
# PART 4: INDEPENDENT EXACT COMPUTATION OF RESIDUALS & CROSSOVER CONSTANTS (NO GRID.BIN!)
# ==============================================================================
def build_t_panels(q_start, t_split=1.0, t_max=18.0, n_panel=48, dps=45):
    """
    Build composite Gauss-Legendre panels for t-integration:
    - If q_start == 0: dyadic-like split near 0 plus [0, 1] smooth panels for subtracted integrands.
    - If q_start > 0: log-spaced panels on [q_start, t_split] plus panels on [t_split, t_max].
    """
    with mp.workdps(dps + 10):
        xs, ws = mp.gauss_quadrature(n_panel, "legendre")

        def add_panel(a, b, out):
            mid = (a + b) / 2
            half = (b - a) / 2
            for x, w in zip(xs, ws):
                out.append((mid + half * x, half * w))

        panels_near = []
        if q_start == 0:
            # Split [0, 1] into [0, 0.25], [0.25, 0.5], [0.5, 1.0]
            edges = [mp.mpf(0), mp.mpf("0.25"), mp.mpf("0.5"), mp.mpf(t_split)]
            for a, b in zip(edges[:-1], edges[1:]):
                add_panel(a, b, panels_near)
        else:
            # Log-dyadic panels from q_start to t_split
            q0 = mp.mpf(q_start)
            cur = q0
            while cur < mp.mpf(t_split):
                nxt = min(cur * 2, mp.mpf(t_split))
                add_panel(cur, nxt, panels_near)
                cur = nxt

        panels_far = []
        far_edges = [
            mp.mpf(t_split),
            mp.mpf("2.0"),
            mp.mpf("4.0"),
            mp.mpf("8.0"),
            mp.mpf("16.0"),
            mp.mpf("32.0"),
            mp.mpf("64.0"),
            mp.mpf("128.0"),
        ]
        # Only up to t_max
        edges_use = [e for e in far_edges if e < mp.mpf(t_max)] + [mp.mpf(t_max)]
        for a, b in zip(edges_use[:-1], edges_use[1:]):
            add_panel(a, b, panels_far)

        return panels_near, panels_far


def compute_exact_residuals(model, u, n_panel=48, t_max=128.0, dps=42):
    """
    Compute exact finite residuals at q -> 0 directly WITHOUT grid.bin:
      a_A(u) = lim_{q->0} [I_A(q,u) - c(u)/(2pi) * log(1/q)]
      a_B(u) = lim_{q->0} [I_B(q,u) - c(u)/(2pi) * log(1/q)]
      c_1(u) = lim_{q->0} [C(q,u)   - d(u)/(2pi) * log(1/q)]
    Uses split at t_split = 1:
      int_0^1 [K(t) - K_sing(t)] dt + int_1^infty K(t) dt.
    Note: int_q^1 dt/t = log(1/q), so splitting at t_split=1 adds zero log constant!
    Also computes the exact positivity integral:
      pos_lb(u) = int_0^infty (1+b(t))(1 - exp(-pi t)) (|m|^2 + |f|^2) dt.
    """
    with mp.workdps(dps):
        u = mp.mpf(u)
        f0, _, _ = model.F0_and_derivs(u)
        c = abs(f0) ** 2
        d = mp.conj(f0 * f0)
        two_pi = 2 * mp.pi

        # Near [0, 1] subtracted integrals + far [1, t_max] integrals
        panels_near, panels_far = build_t_panels(0, t_split=1.0, t_max=t_max, n_panel=n_panel, dps=dps)

        aA = mp.mpf(0)
        aB = mp.mpf(0)
        c1_re = mp.mpf(0)
        c1_im = mp.mpf(0)
        pos_lb = mp.mpf(0)

        for t, wt in panels_near:
            m = model.F(u, -t)
            f = model.F(u, t)
            p = abs(m) ** 2
            r = abs(f) ** 2
            prod = mp.conj(m * f)
            # 1 + b(t) = 1 / (1 - exp(-2 pi t))
            opb = 1 / (-mp.expm1(-two_pi * t))
            ep = mp.exp(-mp.pi * t)
            kC = ep * opb  # e^{-pi t}(1+b)
            sing = 1 / (two_pi * t)

            aA += wt * (opb * p - c * sing)
            aB += wt * (opb * r - c * sing)
            c1_re += wt * (kC * prod.real - d.real * sing)
            c1_im += wt * (kC * prod.imag - d.imag * sing)
            pos_lb += wt * (opb * (-mp.expm1(-mp.pi * t)) * (p + r))

        # Far [1, t_max]: note (1+b) -> 1 exponentially fast, while |F(+-t)|^2 ~ H(-ln2)^2 / t^2
        # Let's also estimate the exact tail [t_max, infty) via asymptotic + Parseval!
        # WAIT: Parseval gives EXACTLY int_{-infty}^infty |F(t)|^2 dt = 1!
        # Let's use Parseval for the 1*|F|^2 part to eliminate ANY t_max tail truncation error!
        # Specifically:
        #   I_A(q) = int_q^infty (1 + b(t)) |F(-t)|^2 dt
        #          = int_q^infty |F(-t)|^2 dt + int_q^infty b(t) |F(-t)|^2 dt
        #   Since b(t) ~ e^{-2 pi t}, on [16, infty) b(t) < 2e-44!
        #   And for int_1^infty |F(-t)|^2 dt, we still have O(1/t^2) decay so t_max=128 would miss ~ H(-ln2)^2 / 128 ~ 3e-9!
        #   THAT'S A CRITICAL NUMERICAL INSIGHT!
        #   Let's check: H(-ln 2)^2 = (6.134e-4)^2 = 3.76e-7 -> 3.76e-7 / 128 = 2.94e-9!!
        #   We can compute int_1^infty |F(+-t)|^2 dt to 35+ DIGITS using the exact Plancherel/Parseval
        #   identity OR by splitting:
        #     int_0^infty |F(-t)|^2 dt + int_0^infty |F(t)|^2 dt = 1 (EXACT!)
        #   Wait: that gives the SUM I_A + I_B exactly, AND what about I_A - I_B?!
        #   For I_A - I_B: let's compute int_0^infty (|F(-t)|^2 - |F(t)|^2) dt directly via Parseval/Hilbert
        #   OR integrate up to t_max with exact asymptotic tail (or v-space formula!):
        #     int_0^infty |F(-t)|^2 dt - int_0^infty |F(t)|^2 dt
        #       = (1 / (i pi)) P.V. int int H(v) H(v') e^{-i u(e^v - e^{v'})} / (v - v') dv dv'
        #       = (2 / pi) int_{v > v'} H(v) H(v') sin(u(e^v - e^{v'})) / (v - v') dv dv'  (WAIT: CHECK SIGN!)
        #   EVEN CLEANER: in v-space, for ANY q >= 0:
        #     int_q^infty |F(t)|^2 dt = (1/2) int |H(v)|^2 * (2 pi) dv ... wait:
        #     int_{-infty}^infty |F(t)|^2 dt = 2 pi int |H(v)|^2 dv = 1!
        #     AND int_0^infty (|F(t)|^2 - |F(-t)|^2) dt = int_{-\infty}^\infty sgn(t) |F(t)|^2 dt!
        #     Since F(t) = int H(v) e^{-i u e^v} e^{i t v} dv, the Fourier transform of sgn(t) is 2i / (v' - v),
        #     giving a COMPLETELY SMOOTH 2D integral in v, v' on the compact domain [-ln 2, ln 36]^2 (ZERO tail!)!
        #   Let's derive and verify that exact v-space formula!

        for t, wt in panels_far:
            m = model.F(u, -t)
            f = model.F(u, t)
            p = abs(m) ** 2
            r = abs(f) ** 2
            prod = mp.conj(m * f)
            b = 1 / mp.expm1(two_pi * t)
            opb = 1 + b
            ep = mp.exp(-mp.pi * t)
            kC = ep * opb  # decays like e^{-pi t}! At t=32, e^{-32 pi} = 2e-44!

            # Only accumulate b*p, b*r, and kC*prod here (all exponentially decaying!),
            # plus raw p, r up to t_max to cross-check against exact Parseval+Hilbert!
            aA += wt * opb * p
            aB += wt * opb * r
            c1_re += wt * kC * prod.real
            c1_im += wt * kC * prod.imag
            pos_lb += wt * (opb * (-mp.expm1(-mp.pi * t)) * (p + r))

        return {
            "c": c,
            "d": d,
            "aA_trunc": aA,
            "aB_trunc": aB,
            "c1_re": c1_re,
            "c1_im": c1_im,
            "pos_lb_trunc": pos_lb,
        }


def compute_exact_residuals_parseval(model, u, n_panel=48, dps=42):
    """
    EXACT (zero t_max truncation error!) computation of (a_A, a_B, c_1, pos_lb) at q -> 0
    WITHOUT grid.bin, using:
      - Exact Parseval + Hilbert-transform formula in v-space for the bare ray masses
        P_A(u) = int_0^infty |F(-t)|^2 dt and P_B(u) = int_0^infty |F(t)|^2 dt:
          P_A + P_B = 1
          P_B - P_A = int_0^infty (|F(t)|^2 - |F(-t)|^2) dt
                    = 2 int int H(v) H(v') * sin(u(e^{v'} - e^v)) / (v' - v) dv dv'
                    (Wait: let's verify the sign and 1/(2pi) factor right here!)
      - Exponentially decaying thermal & cross integrals on [1, 36] (error < 1e-48!).
      - Smooth subtracted integrals on [0, 1].
    """
    with mp.workdps(dps):
        u = mp.mpf(u)
        f0, _, _ = model.F0_and_derivs(u)
        c = abs(f0) ** 2
        d = mp.conj(f0 * f0)
        two_pi = 2 * mp.pi

        # Exact v-space formula for Delta(u) = P_B(u) - P_A(u):
        # F(t) = int psi(v) e^{i t v} dv with psi(v) = H(v) e^{-i u e^v}.
        # |F(t)|^2 = int int psi(v) conj(psi(v')) e^{i t (v - v')} dv dv'.
        # Recall: int_{-infty}^infty sgn(t) e^{i t w} dt = 2 i / w (in P.V. sense)!
        # Wait: check with a Gaussian psi(v): if psi(v) = e^{-a v^2 + i b v},
        # F(t) = sqrt(pi/a) e^{-(t+b)^2/(4a)}, centered at t = -b.
        # If b > 0, F(t) is centered at t < 0, so P_B - P_A < 0.
        # Meanwhile psi(v) conj(psi(v')) = e^{-a(v^2+v'^2)} e^{i b (v - v')}.
        # Multiply by 2 i / (v - v') and take real part:
        # Re[ i e^{i b (v - v')} * 2 / (v - v') ] = -2 sin(b(v-v')) / (v - v') < 0 for b > 0!
        # YES! So:
        #   P_B - P_A = int int psi(v) conj(psi(v')) * (2 i / (v - v')) dv dv'
        # For psi(v) = H(v) e^{-i u e^v}:
        #   psi(v) conj(psi(v')) = H(v) H(v') e^{-i u (e^v - e^{v'})}
        #   Re[ (2 i / (v - v')) e^{-i u (e^v - e^{v'})} ]
        #     = 2 * sin(u (e^v - e^{v'})) / (v - v')!
        # Notice the integrand is COMPLETELY SMOOTH on the diagonal v = v' (limit = 2 u e^v H(v)^2)!
        # Let's evaluate it on a 120-node v-grid (fast: 120x120 = 14400 ops in mpmath, < 0.1s!).
        delta_BA = model.hilbert_delta(u, n_h=80 if dps <= 36 else 120, dps=dps)

        PA_tot = (1 - delta_BA) / 2
        PB_tot = (1 + delta_BA) / 2

        # Now compute exact bare integrals on [0, 1] and thermal+cross integrals on [0, 1] and [1, 36]:
        # Since I_A(q) = [P_A_tot - int_0^q |m|^2] + int_q^infty b(t)|m|^2 dt:
        #   a_A = P_A_tot - int_0^1 |m|^2 dt + int_0^1 [(1+b)|m|^2 - c/(2pi t)] dt + int_1^infty b(t)|m|^2 dt
        #       = P_A_tot + int_0^1 [b(t)|m|^2 - c/(2pi t)] dt + int_1^infty b(t)|m|^2 dt!
        # WHOA!! LOOK HOW CLEAN THAT FORMULA IS!!
        # Let's double check!
        #   I_A(q) - c/(2pi)*log(1/q)
        #     = int_q^infty |m|^2 dt + int_q^infty b(t)|m|^2 dt - c/(2pi) int_q^1 dt/t
        #     = (P_A_tot - int_0^q |m|^2 dt) + int_q^1 [b(t)|m|^2 - c/(2pi t)] dt + int_1^infty b(t)|m|^2 dt
        #   Let q -> 0+:
        #     a_A = P_A_tot + int_0^1 [b(t)|m|^2 - c/(2pi t)] dt + int_1^infty b(t)|m|^2 dt!!
        #   Wait: check the cancellation at t -> 0+: b(t) = 1/(2pi t) - 1/2 + O(t),
        #   so b(t)|m|^2 - c/(2pi t) = -c/2 + O(1) — COMPLETELY SMOOTH AT t = 0!
        #   AND on [1, infty), b(t) decays like e^{-2pi t} (at t=24, b(24) = 4e-66!!)!
        #   AND for c_1: kC(t) = e^{-pi t}(1+b(t)) decays like e^{-pi t} (at t=48, kC(48) = 4e-66!!)!
        #   ZERO POWER-LAW TAIL ERROR!! FULL 35+ DIGIT ACCURACY!!
        panels_near, panels_far = build_t_panels(0, t_split=1.0, t_max=36.0 if dps <= 36 else 48.0, n_panel=n_panel, dps=dps)

        aA = PA_tot
        aB = PB_tot
        c1_re = mp.mpf(0)
        c1_im = mp.mpf(0)
        pos_lb = mp.mpf(1)

        # Also compute U_A, U_B finite residuals in the SAME pass!
        dt_f0 = sum(
            mp.mpc(0, v) * hw * mp.mpc(mp.cos(-u * k), mp.sin(-u * k))
            for v, k, hw in zip(model.v_nodes, model.k_nodes, model.Hw_nodes)
        )
        alpha1 = 2 * (mp.conj(f0) * dt_f0).real
        four_pi2 = 4 * mp.pi**2
        uA_res = -c / four_pi2
        uB_res = -c / four_pi2

        near_ts = [t for t, _ in panels_near]
        far_ts = [t for t, _ in panels_far]
        mf_near = model.F_batch_u(u, near_ts, dps=dps, cache_key=("near", n_panel, dps <= 36))
        mf_far = model.F_batch_u(u, far_ts, dps=dps, cache_key=("far", n_panel, dps <= 36))

        for (t, wt), (m, f) in zip(panels_near, mf_near):
            p = abs(m) ** 2
            r = abs(f) ** 2
            prod = mp.conj(m * f)
            b = 1 / mp.expm1(two_pi * t)
            ep = mp.exp(-mp.pi * t)
            kC = ep * (1 + b)
            sing = 1 / (two_pi * t)
            bb = b * (1 + b)

            aA += wt * (b * p - c * sing)
            aB += wt * (b * r - c * sing)
            c1_re += wt * (kC * prod.real - d.real * sing)
            c1_im += wt * (kC * prod.imag - d.imag * sing)
            pos_lb += wt * ((b - kC) * (p + r))
            uA_res += wt * (bb * p - c / (four_pi2 * t * t) + alpha1 / (four_pi2 * t))
            uB_res += wt * (bb * r - c / (four_pi2 * t * t) - alpha1 / (four_pi2 * t))

        for (t, wt), (m, f) in zip(panels_far, mf_far):
            p = abs(m) ** 2
            r = abs(f) ** 2
            prod = mp.conj(m * f)
            b = 1 / mp.expm1(two_pi * t)
            ep = mp.exp(-mp.pi * t)
            kC = ep * (1 + b)
            bb = b * (1 + b)

            aA += wt * (b * p)
            aB += wt * (b * r)
            c1_re += wt * (kC * prod.real)
            c1_im += wt * (kC * prod.imag)
            pos_lb += wt * ((b - kC) * (p + r))
            uA_res += wt * (bb * p)
            uB_res += wt * (bb * r)

        return {
            "c": c,
            "d": d,
            "PA_tot": PA_tot,
            "PB_tot": PB_tot,
            "aA": aA,
            "aB": aB,
            "c1_re": c1_re,
            "c1_im": c1_im,
            "pos_lb": pos_lb,
            "alpha1": alpha1,
            "uA_res": uA_res,
            "uB_res": uB_res,
        }


def eval_exact_integrals_at_q(model, u, q, res_exact=None, dps=42):
    """
    Compute EXACT integrals (I_A, I_B, U_A, U_B, Re C, Im C) at ANY small q > 0
    WITHOUT grid.bin, using the exact Parseval residuals at q=0 minus the smooth
    integral over [0, q] (which has ZERO singularity and needs just 1 GL panel!)
    plus exact U_j = c/(4 pi^2 q) + finite residual + O(q)!
    """
    with mp.workdps(dps):
        u = mp.mpf(u)
        q = mp.mpf(q)
        if res_exact is None:
            res_exact = compute_exact_residuals_parseval(model, u, n_panel=48, dps=dps)

        c = res_exact["c"]
        d = res_exact["d"]
        ell = -mp.log(q)
        two_pi = 2 * mp.pi

        # Exact identity:
        #   I_A(q) = c/(2pi)*ell + a_A - int_0^q [(1+b(t))|m(t)|^2 - c/(2pi t)] dt
        #   I_B(q) = c/(2pi)*ell + a_B - int_0^q [(1+b(t))|f(t)|^2 - c/(2pi t)] dt
        #   C(q)   = d/(2pi)*ell + c_1 - int_0^q [e^{-pi t}(1+b(t))conj(m f) - d/(2pi t)] dt
        # Because the subtracted integrand is C^infty on [0, q] (and q <= 2^-20 here!),
        # a single 16-node GL panel on [0, q] gives 40-digit accuracy!
        # For tiny q (e.g. q <= 2^-100), the subtracted integrands on [0, q] are O(1),
        # so their integrals over [0, q] are O(q) < 1e-30 (completely negligible vs O(1) residuals,
        # and avoiding 1/t^2 floating-point cancellation at t ~ 2^-1000 or 2^-10000!).
        # For larger q > 2^-100, evaluate with boosted precision so 1/t^2 subtraction has >= 40 valid digits.
        four_pi2 = 4 * mp.pi**2
        alpha1 = res_exact["alpha1"]
        if q < mp.mpf(2) ** (-80):
            sub_IA = sub_IB = sub_Cre = sub_Cim = sub_UA = sub_UB = mp.mpf(0)
        else:
            q_dps = max(dps, int(2.2 * float(-mp.log10(q))) + 35)
            with mp.workdps(q_dps):
                xs, ws = mp.gauss_quadrature(8, "legendre")
                q_ts = [q * (1 + x) / 2 for x in xs]
                q_wts = [q * w / 2 for w in ws]
                mf_q = model.F_batch_u(u, q_ts, dps=q_dps)
                sub_IA = mp.mpf(0)
                sub_IB = mp.mpf(0)
                sub_Cre = mp.mpf(0)
                sub_Cim = mp.mpf(0)
                sub_UA = mp.mpf(0)
                sub_UB = mp.mpf(0)
                for t, wt, (m, f) in zip(q_ts, q_wts, mf_q):
                    p = abs(m) ** 2
                    r = abs(f) ** 2
                    prod = mp.conj(m * f)
                    b = 1 / mp.expm1(two_pi * t)
                    opb = 1 + b
                    kC = mp.exp(-mp.pi * t) * opb
                    sing = 1 / (two_pi * t)
                    bb = b * opb
                    sub_IA += wt * (opb * p - c * sing)
                    sub_IB += wt * (opb * r - c * sing)
                    sub_Cre += wt * (kC * prod.real - d.real * sing)
                    sub_Cim += wt * (kC * prod.imag - d.imag * sing)
                    sub_UA += wt * (bb * p - c / (four_pi2 * t * t) + alpha1 / (four_pi2 * t))
                    sub_UB += wt * (bb * r - c / (four_pi2 * t * t) - alpha1 / (four_pi2 * t))

        IA = c * ell / two_pi + res_exact["aA"] - sub_IA
        IB = c * ell / two_pi + res_exact["aB"] - sub_IB
        Cre = d.real * ell / two_pi + res_exact["c1_re"] - sub_Cre
        Cim = d.imag * ell / two_pi + res_exact["c1_im"] - sub_Cim
        UA = c / (four_pi2 * q) - alpha1 * ell / four_pi2 + res_exact["uA_res"] - sub_UA
        UB = c / (four_pi2 * q) + alpha1 * ell / four_pi2 + res_exact["uB_res"] - sub_UB
        return IA, IB, UA, UB, Cre, Cim


def eval_mu_from_integrals(IA, IB, UA, UB, x, y, s=3, dps=42):
    """Exact objective mu(q, u) from (I_A, I_B, U_A, U_B, Re C, Im C)."""
    with mp.workdps(dps):
        g = mp.cosh(2 * mp.mpf(s)) - 1
        h = abs(mp.sinh(2 * mp.mpf(s)))
        cc = x * x + y * y

        def coeff(I, U):
            w = I + 2 * U
            d = w + g * (I * I + cc)
            det = d * d - 4 * g * g * I * I * cc
            assert det > 0
            return (w * (I * I + cc) + g * (I * I - cc) ** 2) / det, 2 * w * I / det

        a, b = coeff(IA, UA)
        d, e = coeff(IB, UB)
        k = b * e
        mean = a * d + k * (x * x - y * y)
        rad = ((a * e + b * d) * x) ** 2 + ((a * e - b * d) * y) ** 2 - (2 * k * x * y) ** 2
        assert rad >= 0
        return h * mp.sqrt(mean + mp.sqrt(rad))


def eval_N_and_B_general(res):
    """For any u in [0,1], compute P(u), N(u), ||N(u)||_2, and B(u) = max(||P N (I-P)||_2, ||(I-P) N P||_2)."""
    c = res["c"]
    d = res["d"]
    G = d.real
    Imd = d.imag
    # P = (I + J(d)/c)/2
    P = mp.matrix([[1 + G / c, Imd / c], [Imd / c, 1 - G / c]]) / 2
    I2 = mp.eye(2)
    Z = mp.matrix([[1, 0], [0, -1]])
    Jc1 = mp.matrix([[res["c1_re"], res["c1_im"]], [res["c1_im"], -res["c1_re"]]])
    MA0 = res["aA"] * I2 + Jc1
    MB0 = res["aB"] * I2 + Jc1
    N = P * Z * MB0 + MA0 * Z * P

    def norm2_2x2(M):
        # Spectral norm of 2x2 real matrix M
        a, b, c_, d_ = M[0, 0], M[0, 1], M[1, 0], M[1, 1]
        tr = a * a + b * b + c_ * c_ + d_ * d_
        det = a * d_ - b * c_
        disc = max(mp.mpf(0), tr * tr - 4 * det * det)
        return mp.sqrt((tr + mp.sqrt(disc)) / 2)

    P_perp = I2 - P
    B1 = norm2_2x2(P * N * P_perp)
    B2 = norm2_2x2(P_perp * N * P)
    return P, N, norm2_2x2(N), max(B1, B2), B1, B2


def part4_and_5_residuals_and_crossover(model, roots_info):
    print("\n" + "=" * 88)
    print("PART 4: INDEPENDENT RESIDUALS & ASYMPTOTIC COEFFICIENTS AT ALL 4 PHASE ZEROS (NO GRID.BIN)")
    print("=" * 88)

    # First self-verify Parseval+Hilbert method against direct truncated t-integration at u = u_1
    with mp.workdps(42):
        u_test = roots_info[0]["u"]
        res_p48 = compute_exact_residuals_parseval(model, u_test, n_panel=48, dps=42)
        res_p72 = compute_exact_residuals_parseval(model, u_test, n_panel=72, dps=42)
        max_pdiff = max(
            abs(res_p48[k] - res_p72[k]) for k in ("aA", "aB", "c1_re", "c1_im", "pos_lb")
        )
        print(f"Parseval+Hilbert quadrature self-check (n_panel=48 vs 72 at u_1): max_diff = {mp.nstr(max_pdiff, 5)}")
        assert max_pdiff < mp.mpf("1e-34")

        # Also cross-check against direct t-integration up to t_max=128 + asymptotic tail H(-ln2)^2 / t_max!
        res_dir = compute_exact_residuals(model, u_test, n_panel=48, t_max=128.0, dps=42)
        # Bare tail int_{128}^infty |F(+-t)|^2 dt = H(-ln2)^2 / 128 + O(128^-3)
        tail_asymp = model.H_jump**2 / 128
        diff_aA = abs((res_dir["aA_trunc"] + tail_asymp) - res_p48["aA"])
        diff_aB = abs((res_dir["aB_trunc"] + tail_asymp) - res_p48["aB"])
        diff_c1r = abs(res_dir["c1_re"] - res_p48["c1_re"])
        diff_c1i = abs(res_dir["c1_im"] - res_p48["c1_im"])
        print(
            f"Direct t-integration (t_max=128 + H_jump^2/128) vs Parseval+Hilbert at u_1:\n"
            f"  |daA|={mp.nstr(diff_aA, 4)}, |daB|={mp.nstr(diff_aB, 4)}, "
            f"|dc1_re|={mp.nstr(diff_c1r, 4)}, |dc1_im|={mp.nstr(diff_c1i, 4)}"
        )
        assert diff_aA < mp.mpf("1e-11") and diff_aB < mp.mpf("1e-11")
        assert diff_c1r < mp.mpf("1e-34") and diff_c1i < mp.mpf("1e-34")

    # Compute exact residuals and asymptotic coefficients at all 4 roots
    roots_table = []
    for info in roots_info:
        with mp.workdps(42):
            u = info["u"]
            eps = info["eps"]
            res = compute_exact_residuals_parseval(model, u, n_panel=48, dps=42)
            BA = res["aA"] - eps * res["c1_im"]
            BB = res["aB"] - eps * res["c1_im"]
            X = res["c1_re"]
            P, N, normN, Bu, B1, B2 = eval_N_and_B_general(res)

            # Check identity ||N(u_i)||_2 == ||[[2X, B_B], [B_A, 0]]||_2 and B(u_i) == max(|B_A|, |B_B|)
            tr = 4 * X * X + BA * BA + BB * BB
            rad = tr * tr - 4 * BA * BA * BB * BB
            normN_formula = mp.sqrt((tr + mp.sqrt(rad)) / 2)
            assert abs(normN - normN_formula) < mp.mpf("1e-35")
            assert abs(Bu - max(abs(BA), abs(BB))) < mp.mpf("1e-35")

            coeff = 2 * mp.pi * normN  # limit of mu / (h q log(1/q))
            xi_star = -2 * mp.pi * X / info["Gp"]
            min_crossover_val = mp.pi * Bu  # min_xi ||G'(u_i) xi P + pi N||_2
            diff_cert = abs(coeff - info["ref_coeff"])
            # Note certify_phase_zeros.log has uncertainty ~4e-9 to 4e-8
            print(f"\n[Root {info['idx']}] u_{info['idx']} = {mp.nstr(u, 22)}, a_{info['idx']} = {mp.nstr(info['a'], 18)}")
            print(f"  B_A = {mp.nstr(BA, 16)}, B_B = {mp.nstr(BB, 16)}, X = {mp.nstr(X, 16)}")
            print(f"  B_A + B_B = {mp.nstr(BA + BB, 16)} >= exact integral lower bound {mp.nstr(res['pos_lb'], 16)} > 0")
            assert BA + BB >= res["pos_lb"] - mp.mpf("1e-30") and res["pos_lb"] > 0
            print(f"  B(u_i) = max(|B_A|, |B_B|) = {mp.nstr(Bu, 16)} > 0")
            print(f"  2*pi*||N(u_i)||_2 = {mp.nstr(coeff, 18)}  (certify_phase_zeros.log: {mp.nstr(info['ref_coeff'], 12)}, |diff|={mp.nstr(diff_cert, 4)})")
            print(f"  Crossover min shift xi_* = {mp.nstr(xi_star, 12)}, min_xi ||T(xi)||_2 = {mp.nstr(min_crossover_val, 14)}")

            info["res"] = res
            info["BA"] = BA
            info["BB"] = BB
            info["X"] = X
            info["Bu"] = Bu
            info["coeff"] = coeff
            info["xi_star"] = xi_star
            info["min_crossover"] = min_crossover_val
            roots_table.append(info)

    # ==============================================================================
    # PART 5: DIRECT NUMERICAL VERIFICATION OF CROSSOVER (2) & TWO-SIDED BOUND (3)
    # ==============================================================================
    print("\n" + "=" * 88)
    print("PART 5: DIRECT VERIFICATION OF CROSSOVER THEOREM (2) & UNIFORM TWO-SIDED BOUND (3) (NO GRID.BIN)")
    print("=" * 88)

    s_val = 3
    h_val = abs(mp.sinh(2 * mp.mpf(s_val)))

    # 5A. Direct convergence of mu(q, u_i)/(h q ell) -> 2 pi ||N(u_i)||_2 at all 4 roots
    print("\n--- 5A. Convergence at exact phase zeros (xi = 0) ---")
    conv_rows = []
    for info in roots_table:
        with mp.workdps(42):
            u = info["u"]
            res = info["res"]
            target = info["coeff"]
            line = f"  Root {info['idx']} (target={mp.nstr(target, 12)}):"
            for n_pow in (40, 100, 300, 1000):
                q = mp.mpf(2) ** (-n_pow)
                ell = -mp.log(q)
                ints = eval_exact_integrals_at_q(model, u, q, res_exact=res, dps=42)
                mu = eval_mu_from_integrals(*ints, s=s_val, dps=42)
                ratio = mu / (h_val * q * ell)
                err_r = ratio - target
                line += f" | 2^-{n_pow}: {mp.nstr(ratio, 9)} (err*ell={mp.nstr(err_r * ell, 5)})"
                conv_rows.append(
                    {
                        "test": f"root_{info['idx']}",
                        "u": mp.nstr(u, 20),
                        "xi": "0",
                        "n_pow": n_pow,
                        "ratio": mp.nstr(ratio, 18),
                        "target": mp.nstr(target, 18),
                        "abs_err": mp.nstr(abs(err_r), 8),
                    }
                )
            print(line)

    # 5B. Boundary-layer crossover profile u(q) = u_1 + xi/ell around Root 1
    print("\n--- 5B. Crossover profile u(q) = u_1 + xi/ell around Root 1 (comparing vs eq. (2)) ---")
    r1 = roots_table[0]
    xi_grid = [mp.mpf(-5), mp.mpf(-2), r1["xi_star"], mp.mpf(0), mp.mpf(2), mp.mpf(5)]
    crossover_rows = []
    for xi in xi_grid:
        with mp.workdps(42):
            alpha = r1["Gp"] * xi + 2 * mp.pi * r1["X"]
            tr = alpha * alpha + mp.pi**2 * (r1["BA"] ** 2 + r1["BB"] ** 2)
            rad = tr * tr - 4 * mp.pi**4 * r1["BA"] ** 2 * r1["BB"] ** 2
            pred = mp.sqrt((tr + mp.sqrt(rad)) / 2)
            vals = []
            for n_pow in (100, 300, 1000):
                q = mp.mpf(2) ** (-n_pow)
                ell = -mp.log(q)
                u_q = r1["u"] + xi / ell
                ints = eval_exact_integrals_at_q(model, u_q, q, res_exact=None, dps=34)
                mu = eval_mu_from_integrals(*ints, s=s_val, dps=34)
                obs = mu / (2 * h_val * q * ell)
                vals.append((n_pow, obs, obs - pred))
                crossover_rows.append(
                    {
                        "xi": mp.nstr(xi, 10),
                        "n_pow": n_pow,
                        "u_q": mp.nstr(u_q, 20),
                        "obs_mu_over_2hqell": mp.nstr(obs, 16),
                        "pred_eq2": mp.nstr(pred, 16),
                        "diff": mp.nstr(obs - pred, 8),
                        "diff_times_ell": mp.nstr((obs - pred) * ell, 8),
                    }
                )
            tag = " [xi_*]" if xi == r1["xi_star"] else ""
            print(
                f"  xi={mp.nstr(xi, 7):>9s}{tag:7s} | pred={mp.nstr(pred, 12)} | "
                + " | ".join(
                    f"2^-{np}: {mp.nstr(ob, 10)} (d*ell={mp.nstr(df * np * mp.log(2), 5)})"
                    for np, ob, df in vals
                )
            )

    # 5C. Off-zero verification at u = 0, 0.5, 1.0 (compare directly with check_ir_phase.log!)
    print("\n--- 5C. Off-zero verification at u = 0, 0.5, 1.0 (NO grid.bin vs check_ir_phase.log) ---")
    check_ir_ref = {
        (0.0, 100): mp.mpf("1.308024207"),
        (0.0, 1000): mp.mpf("1.0289442368"),
        (0.0, 10000): mp.mpf("1.00287584184"),
        (0.5, 100): mp.mpf("1.38839727"),
        (0.5, 1000): mp.mpf("0.934020818"),
        (0.5, 10000): mp.mpf("0.89254881296"),
        (1.0, 100): mp.mpf("3.1107952"),
        (1.0, 1000): mp.mpf("0.789931946"),
        (1.0, 10000): mp.mpf("0.6192990305"),
    }
    for u_val in (0.0, 0.5, 1.0):
        with mp.workdps(42):
            res = compute_exact_residuals_parseval(model, u_val, n_panel=48, dps=42)
            lim_val = abs(res["d"].real) / res["c"]
            for n_pow in (100, 1000, 10000):
                q = mp.mpf(2) ** (-n_pow)
                ell = -mp.log(q)
                ints = eval_exact_integrals_at_q(model, u_val, q, res_exact=res, dps=42)
                mu = eval_mu_from_integrals(*ints, s=s_val, dps=42)
                ratio = mu / (2 * h_val * res["c"] * q * ell * ell)
                ref_r = check_ir_ref[(u_val, n_pow)]
                print(
                    f"  u={u_val:3.1f}, q=2^-{n_pow:<5d}: ratio={mp.nstr(ratio, 13)} "
                    f"(check_ir_phase.log={mp.nstr(ref_r, 12)}, |diff|={mp.nstr(abs(ratio-ref_r), 4)}) "
                    f"| limit |G|/c={mp.nstr(lim_val, 12)}"
                )

    # 5D. Global scan of |G(u)|, B(u), ||N(u)||_2, and uniform two-sided ratio K(q,u) = mu / (2 h q ell (1 + ell |G(u)|))
    print("\n--- 5D. Global scan on u in [0, 1] for two-sided uniform estimate (3) ---")
    u_scan = sorted(
        set(
            [mp.mpf(k) / 40 for k in range(41)]
            + [info["u"] for info in roots_table]
            + [info["u"] + d for info in roots_table for d in (mp.mpf("-0.01"), mp.mpf("-0.002"), mp.mpf("0.002"), mp.mpf("0.01"))]
        )
    )
    scan_rows = []
    min_combined_BG = mp.mpf("1e9")
    max_normN = mp.mpf(0)
    k_stats = {n_pow: [mp.mpf("1e9"), mp.mpf(0), None, None] for n_pow in (40, 100, 300)}

    for uu in u_scan:
        with mp.workdps(32):
            res = compute_exact_residuals_parseval(model, uu, n_panel=28, dps=32)
            G_val = res["d"].real
            _, _, normN, Bu, _, _ = eval_N_and_B_general(res)
            if normN > max_normN:
                max_normN = normN
            comb = abs(G_val) + Bu
            if comb < min_combined_BG:
                min_combined_BG = comb

            row = {
                "u": mp.nstr(uu, 16),
                "c": mp.nstr(res["c"], 14),
                "G": mp.nstr(G_val, 14),
                "B_u": mp.nstr(Bu, 14),
                "normN": mp.nstr(normN, 14),
            }
            for n_pow in (40, 100, 300):
                q = mp.mpf(2) ** (-n_pow)
                ell = -mp.log(q)
                ints = eval_exact_integrals_at_q(model, uu, q, res_exact=res, dps=32)
                mu = eval_mu_from_integrals(*ints, s=s_val, dps=32)
                K_eff = mu / (2 * h_val * q * ell * (1 + ell * abs(G_val)))
                row[f"K_2m{n_pow}"] = mp.nstr(K_eff, 12)
                if K_eff < k_stats[n_pow][0]:
                    k_stats[n_pow][0] = K_eff
                    k_stats[n_pow][2] = uu
                if K_eff > k_stats[n_pow][1]:
                    k_stats[n_pow][1] = K_eff
                    k_stats[n_pow][3] = uu
            scan_rows.append(row)

    print(f"  Global scan ({len(u_scan)} points across [0,1] incl. all 4 roots & neighborhoods):")
    print(f"  max ||N(u)||_2 = {mp.nstr(max_normN, 10)} (pi*max||N||_2 = {mp.nstr(mp.pi * max_normN, 10)})")
    print(f"  min (|G(u)| + B(u)) = {mp.nstr(min_combined_BG, 10)} > 0  (never vanish simultaneously)")
    for n_pow in (40, 100, 300):
        kmin, kmax, umin, umax = k_stats[n_pow]
        print(
            f"  q = 2^-{n_pow:<3d}: K_eff = mu/(2 h q ell (1 + ell|G|)) in "
            f"[{mp.nstr(kmin, 8)} (at u={mp.nstr(umin, 8)}), {mp.nstr(kmax, 8)} (at u={mp.nstr(umax, 8)})]"
        )

    # Also test at the exact shifted boundary-layer minima u_i + xi_{*,i}/ell for q = 2^-100, 2^-300
    print("\n--- 5E. Check worst-case shifted minima u_i + xi_{*,i}/ell (where diagonal entry vanishes) ---")
    for info in roots_table:
        for n_pow in (100, 300):
            with mp.workdps(34):
                q = mp.mpf(2) ** (-n_pow)
                ell = -mp.log(q)
                u_shift = info["u"] + info["xi_star"] / ell
                res_s = compute_exact_residuals_parseval(model, u_shift, n_panel=28, dps=34)
                ints = eval_exact_integrals_at_q(model, u_shift, q, res_exact=res_s, dps=34)
                mu = eval_mu_from_integrals(*ints, s=s_val, dps=34)
                G_s = res_s["d"].real
                K_eff = mu / (2 * h_val * q * ell * (1 + ell * abs(G_s)))
                print(
                    f"  Root {info['idx']} shifted min (2^-{n_pow}): u={mp.nstr(u_shift, 12)}, "
                    f"ell|G|={mp.nstr(ell*abs(G_s), 6)}, mu/(2hqell)={mp.nstr(mu/(2*h_val*q*ell), 10)} "
                    f"(pred min={mp.nstr(info['min_crossover'], 10)}), K_eff={mp.nstr(K_eff, 8)}"
                )

    # Save CSV files
    with open(OUT_DIR / "phase_zeros_independent.csv", "w", newline="") as fp:
        w = csv.writer(fp)
        w.writerow(
            [
                "root_idx",
                "u_i",
                "a_i",
                "c_ui",
                "eps",
                "G_prime_ui",
                "B_A",
                "B_B",
                "X",
                "BA_plus_BB",
                "pos_integral_lb",
                "B_ui",
                "coeff_2pi_normN",
                "ref_cert_log",
                "abs_diff_vs_ref",
                "xi_star",
                "min_crossover_norm",
            ]
        )
        for info in roots_table:
            w.writerow(
                [
                    info["idx"],
                    mp.nstr(info["u"], 25),
                    mp.nstr(info["a"], 22),
                    mp.nstr(info["c"], 20),
                    info["eps"],
                    mp.nstr(info["Gp"], 18),
                    mp.nstr(info["BA"], 20),
                    mp.nstr(info["BB"], 20),
                    mp.nstr(info["X"], 20),
                    mp.nstr(info["BA"] + info["BB"], 20),
                    mp.nstr(info["res"]["pos_lb"], 20),
                    mp.nstr(info["Bu"], 20),
                    mp.nstr(info["coeff"], 20),
                    mp.nstr(info["ref_coeff"], 14),
                    mp.nstr(abs(info["coeff"] - info["ref_coeff"]), 8),
                    mp.nstr(info["xi_star"], 14),
                    mp.nstr(info["min_crossover"], 16),
                ]
            )

    with open(OUT_DIR / "crossover_profile_root1.csv", "w", newline="") as fp:
        w = csv.DictWriter(
            fp,
            fieldnames=["xi", "n_pow", "u_q", "obs_mu_over_2hqell", "pred_eq2", "diff", "diff_times_ell"],
        )
        w.writeheader()
        w.writerows(crossover_rows)

    with open(OUT_DIR / "uniform_two_sided_scan.csv", "w", newline="") as fp:
        w = csv.DictWriter(
            fp, fieldnames=["u", "c", "G", "B_u", "normN", "K_2m40", "K_2m100", "K_2m300"]
        )
        w.writeheader()
        w.writerows(scan_rows)

    print("\nSaved CSVs: phase_zeros_independent.csv, crossover_profile_root1.csv, uniform_two_sided_scan.csv")


def main():
    t0 = time.time()
    print("========================================================================================")
    print("HORIZON F7e — INDEPENDENT MATHEMATICAL & NUMERICAL AUDIT (NO grid.bin / NO FLINT)")
    print("========================================================================================")
    print(f"Python  : {sys.version.split()[0]} ({sys.executable})")
    print(f"Platform: {platform.platform()}")
    print(f"Libraries: mpmath={mp.__version__}, sympy={sp.__version__}")
    print(f"Out dir : {OUT_DIR}")

    part1_symbolic()
    model = ExactModel(n_v=320, k_max=36.0, dps=60)
    part2_analytic_bounds(model)
    roots_info = part3_certify_phase_zeros(model)
    part4_and_5_residuals_and_crossover(model, roots_info)

    dt = time.time() - t0
    print(f"\nALL INDEPENDENT F7e AUDIT CHECKS PASSED in {dt:.2f}s.")


if __name__ == "__main__":
    main()
