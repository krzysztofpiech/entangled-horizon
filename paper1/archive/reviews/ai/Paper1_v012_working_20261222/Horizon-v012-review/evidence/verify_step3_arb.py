#!/usr/bin/env python3
"""
F8a Independent 220-bit Arb Spot-Check of Step 3 (certify_qh_slab.cpp) & Unified 391-Slab Summary.
1. Cross-checks 4 representative points on the Q_h slab (including the float64 minimum
   (p*, theta*) ~ (0.96065213, 2.22283387)) in 220-bit Arb (flint.acb_mat + dual trace-norm
   upper/lower bounds) against certify_qh_slab.cpp's certified lower bound > 0.22508.
2. Merges Layer-1 pruned panels (global_3d_slabs.json) and Layer-2/3 screened panels
   (global_3d_slabs_summary.csv) into global_3d_all_391_slabs.csv and verifies exact
   contiguous gap-free coverage of [2^-34, 16].
"""

import csv
import json
import math
from fractions import Fraction
from pathlib import Path
import numpy as np
from flint import arb as A, acb as C, acb_mat, ctx

assert __debug__
OUT_DIR = Path(__file__).resolve().parent


def arb_thermal_bbp_perturb(Vc, D):
    """Exact 220-bit Arb thermal-BBP perturbation bound 0.5*||rho(V)-rho(Vc)||_1 <= sqrt(1-F(V,Vc))."""
    a, b, d = Vc[0][0], (Vc[0][1] + Vc[1][0]) / 2, Vc[1][1]
    det_c = a * d - b * b
    xc = det_c.sqrt()
    denom = xc * (a + d + 2 * xc).sqrt()
    Vm12 = [[(d + xc) / denom, -b / denom], [-b / denom, (a + xc) / denom]]
    def mm(X, Y):
        return [[X[0][0]*Y[0][0] + X[0][1]*Y[1][0], X[0][0]*Y[0][1] + X[0][1]*Y[1][1]],
                [X[1][0]*Y[0][0] + X[1][1]*Y[1][0], X[1][0]*Y[0][1] + X[1][1]*Y[1][1]]]
    W = mm(Vm12, mm(D, Vm12))
    m_ub = (W[0][0]*W[0][0] + W[0][1]*W[0][1] + W[1][0]*W[1][0] + W[1][1]*W[1][1]).upper().sqrt().upper()
    assert m_ub < A("0.5")
    xc_lo = xc.lower()
    ymin = xc_lo * (1 - m_ub)
    dmin = max(A(0), ((xc_lo*xc_lo - 1) * (ymin*ymin - 1)).lower())
    term1 = (xc_lo * m_ub)*(xc_lo * m_ub) / (xc_lo * ymin - 1 + dmin.sqrt())
    term2 = (xc_lo*xc_lo * (1 - (1 - m_ub*m_ub).sqrt())) / (xc_lo * ymin + 1)
    D_exc = term1 + term2
    return (D_exc / (2 + D_exc)).upper().sqrt().upper()


def arb_point_ph_bounds(SA, SB, H, p_val, th_val, N=256):
    """Independent 220-bit Arb evaluation of P_H(q in Q_h, p, theta) via exact midpoint Fock + thermal-BBP q-perturbation."""
    ctx.prec = 220
    p = A(p_val)
    th = A(th_val)
    c, s = th.cos(), th.sin()
    R = [[c, -s], [s, c]]
    Rt = [[c, s], [-s, c]]

    def mm(X, Y):
        return [[X[0][0]*Y[0][0] + X[0][1]*Y[1][0], X[0][0]*Y[0][1] + X[0][1]*Y[1][1]],
                [X[1][0]*Y[0][0] + X[1][1]*Y[1][0], X[1][0]*Y[0][1] + X[1][1]*Y[1][1]]]

    RtSAR = mm(Rt, mm(SA, R))
    RtH = mm(Rt, H)
    sp = (p * (1 - p)).sqrt()
    S_iv = [[p * RtSAR[i][j] + (1 - p) * SB[i][j] for j in range(2)] for i in range(2)]
    E_iv = [[S_iv[i][j] + sp * (RtH[i][j] + RtH[j][i]) for j in range(2)] for i in range(2)]
    S_iv[0][1] = S_iv[1][0] = (S_iv[0][1] + S_iv[1][0]) / 2
    E_iv[0][1] = E_iv[1][0] = (E_iv[0][1] + E_iv[1][0]) / 2

    # Exact zero-radius center point + exact Q_h-slab perturbation bound
    S = [[A(S_iv[i][j].mid()) for j in range(2)] for i in range(2)]
    E = [[A(E_iv[i][j].mid()) for j in range(2)] for i in range(2)]
    dS = [[S_iv[i][j] - S[i][j] for j in range(2)] for i in range(2)]
    dE = [[E_iv[i][j] - E[i][j] for j in range(2)] for i in range(2)]
    pert_q = (A("0.5") * (arb_thermal_bbp_perturb(S, dS) + arb_thermal_bbp_perturb(E, dE))).upper()

    # Float64 minimax symplectic M, then exact det=1 normalization in 220-bit Arb
    Sf = np.array([[float(S[i][j].mid()) for j in range(2)] for i in range(2)])
    Ef = np.array([[float(E[i][j].mid()) for j in range(2)] for i in range(2)])
    s_ev, QS = np.linalg.eigh(Sf)
    nuS = math.sqrt(s_ev[0] * s_ev[1])
    M1 = np.diag(np.sqrt(nuS / s_ev)) @ QS.T
    e_ev, QE = np.linalg.eigh(M1 @ Ef @ M1.T)
    alpha = (max(nuS, e_ev[1]) / max(nuS, e_ev[0])) ** 0.25
    Mf = np.diag([alpha, 1.0 / alpha]) @ QE.T @ M1
    M_a = [[A(float(Mf[i, j])) for j in range(2)] for i in range(2)]
    detM = M_a[0][0] * M_a[1][1] - M_a[0][1] * M_a[1][0]
    M_a[0][0] /= detM
    M_a[0][1] /= detM
    Mt_a = [[M_a[0][0], M_a[1][0]], [M_a[0][1], M_a[1][1]]]

    Sp = mm(M_a, mm(S, Mt_a))
    Ep = mm(M_a, mm(E, Mt_a))
    Sp[0][1] = Sp[1][0] = (Sp[0][1] + Sp[1][0]) / 2
    Ep[0][1] = Ep[1][0] = (Ep[0][1] + Ep[1][0]) / 2

    # Markov-Chernoff tail bound in 220-bit Arb
    def tail_ub(V):
        tr = V[0][0] + V[1][1]
        df = V[0][0] - V[1][1]
        lbar = ((tr + (df * df + 4 * V[0][1] * V[0][1]).sqrt()) / 2).upper()
        if lbar <= 1:
            return A(0)
        v = (lbar - 1) / (lbar + 1)
        z = A(N) / ((N + 1) * v)
        return ((1 - v) / (1 - v * z) * (1 / z) ** N).upper()

    dS = tail_ub(Sp)
    dE = tail_ub(Ep)
    tail_err = (A("0.5") * (dS.sqrt() + dE.sqrt()) + A("0.25") * (dS + dE)).upper()

    # Exact parity-decoupled Fock matrices in 220-bit Arb
    sq = [A(k).sqrt() for k in range(N + 1)]
    inv_sq = [A(0)] + [1 / sq[k] for k in range(1, N + 1)]
    m = N // 2

    def fock_blocks(V):
        v00, v11, v01 = V[0][0], V[1][1], V[0][1]
        detb = (v00 + 1) * (v11 + 1) - v01 * v01
        c0 = 2 / detb.sqrt()
        K00 = ((v00 - 1) * (v11 + 1) - v01 * v01) / detb
        K11 = ((v11 - 1) * (v00 + 1) - v01 * v01) / detb
        K01 = 2 * v01 / detb
        r_th = (K00 + K11) / 2
        w_sq = C((K00 - K11) / 2, K01)
        wc = w_sq.conjugate()
        rho = [[C(0)] * N for _ in range(N)]
        rho[0][0] = C(c0, 0)
        for mm_i in range(2, N, 2):
            rho[mm_i][0] = (sq[mm_i - 1] * inv_sq[mm_i]) * (w_sq * rho[mm_i - 2][0])
        for n in range(1, N):
            for mm_i in range(n & 1, N, 2):
                val = C(0)
                if mm_i >= 1:
                    val += sq[mm_i] * r_th * rho[mm_i - 1][n - 1]
                if n >= 2:
                    val += sq[n - 1] * (wc * rho[mm_i][n - 2])
                rho[mm_i][n] = inv_sq[n] * val
        Be = acb_mat([[rho[2 * i][2 * j] for j in range(m)] for i in range(m)])
        Bo = acb_mat([[rho[2 * i + 1][2 * j + 1] for j in range(m)] for i in range(m)])
        return Be, Bo

    Se, So = fock_blocks(Sp)
    Ee, Eo = fock_blocks(Ep)

    # Certified trace norm upper bound via float64 eigh + exact 220-bit Arb residual
    def tr_norm_ub(Db):
        Df = np.array([[complex(float(Db[i, j].real.mid()), float(Db[i, j].imag.mid())) for j in range(m)] for i in range(m)])
        Df = 0.5 * (Df + Df.conj().T)
        ev, Uf = np.linalg.eigh(Df)
        U_a = acb_mat([[C(float(Uf[i, j].real), float(Uf[i, j].imag)) for j in range(m)] for i in range(m)])
        Uh_a = acb_mat([[C(float(Uf[j, i].real), float(-Uf[j, i].imag)) for j in range(m)] for i in range(m)])
        L_a = acb_mat([[C(float(ev[i]), 0) if i == j else C(0) for j in range(m)] for i in range(m)])
        G = Uh_a * U_a - acb_mat([[C(1) if i == j else C(0) for j in range(m)] for i in range(m)])
        R = Db - U_a * L_a * Uh_a

        def frob_ub(M):
            s = A(0)
            for i in range(m):
                for j in range(m):
                    re_ij, im_ij = M[i, j].real, M[i, j].imag
                    s += re_ij * re_ij + im_ij * im_ij
            return s.upper().sqrt().upper()

        eta = frob_ub(G)
        rf = frob_ub(R)
        sum_ev = sum(abs(A(float(x))) for x in ev)
        return ((1 + eta) * sum_ev + A(m).sqrt() * rf).upper()

    tr_ub = tr_norm_ub(Ee - Se) + tr_norm_ub(Eo - So)
    ph_lb = (A("0.5") - A("0.25") * tr_ub - tail_err - pert_q).lower()
    return float(ph_lb), float(tail_err), float(pert_q)


def main():
    ctx.prec = 220
    # 1. Spot-check Q_h slab inputs in 220-bit Arb
    qh = json.load(open(OUT_DIR / "qh_slab_inputs.json"))
    def parse_mat(M):
        return [[A(M[r][c][0]).union(A(M[r][c][1])) for c in range(2)] for r in range(2)]
    SA, SB, H = parse_mat(qh["SA"]), parse_mat(qh["SB"]), parse_mat(qh["H"])

    pts = [
        ("near_min_qh", "0.96065213", "2.22283387", 288),
        ("near_witness_pt", "0.96120362", "2.22318687", 288),
        ("theta_shifted", "0.96065213", "2.35", 256),
        ("p_shifted", "0.94", "2.22283387", 256),
    ]
    print("=== 220-bit Arb Spot-Check on Entire Q_h Slab ===")
    for name, p_s, t_s, N in pts:
        ph_lb, te, pq = arb_point_ph_bounds(SA, SB, H, p_s, t_s, N=N)
        print(f"  {name:16s} (p={p_s}, th={t_s}, N={N}): P_H >= {ph_lb:.12f} (tail <= {te:.2e}, pert_q <= {pq:.2e}) -> {'> 0.22508 PASS' if ph_lb > 0.22508 else 'CHECK'}")
        assert ph_lb > 0.22508

    # 2. Merge Layer-1 and Layer-2/3 into unified 391-panel table covering [2^-34, 16] with zero gaps
    slabs_json = json.load(open(OUT_DIR / "global_3d_slabs.json"))
    l1_map = {x["idx"]: x for x in slabs_json["layer1_pruned"]}
    l23_map = {}
    with open(OUT_DIR / "global_3d_slabs_summary.csv") as fp:
        for r in csv.DictReader(fp):
            l23_map[int(r["slab_idx"])] = r

    n_tot = slabs_json["n_panels_total"]
    assert len(l1_map) + len(l23_map) == n_tot
    all_rows = []
    prev_hi = Fraction(1, 2**34)
    counts = {"EXCLUDED_L1_INEQA": 0, "EXCLUDED_L2_FVDG": 0, "EXCLUDED_L3_FOCK": 0, "UNRESOLVED_PARTIAL": 0}

    for i in range(n_tot):
        if i in l1_map:
            x = l1_map[i]
            ql, qh_f = Fraction(x["q_lo"]), Fraction(x["q_hi"])
            assert ql == prev_hi and ql < qh_f
            prev_hi = qh_f
            counts["EXCLUDED_L1_INEQA"] += 1
            all_rows.append({
                "slab_idx": i, "q_lo": x["q_lo"], "q_hi": x["q_hi"],
                "q_lo_f": x["q_lo_f"], "q_hi_f": x["q_hi_f"],
                "status": "EXCLUDED_L1_INEQA",
                "l2_leaves": 0, "l3_leaves": 0, "unres_boxes": 0, "fock_evals": 0, "max_N": 0,
                "min_lb_cert": x["ph_lb"], "unres_area_frac": 0.0,
                "p_min_u": -1.0, "p_max_u": -1.0, "th_min_u": -1.0, "th_max_u": -1.0,
            })
        else:
            r = l23_map[i]
            ql, qh_f = Fraction(r["q_lo"]), Fraction(r["q_hi"])
            assert ql == prev_hi and ql < qh_f
            prev_hi = qh_f
            counts[r["status"]] += 1
            all_rows.append(r)

    assert prev_hi == Fraction(16, 1)
    out_csv = OUT_DIR / "global_3d_all_391_slabs.csv"
    fieldnames = ["slab_idx", "q_lo", "q_hi", "q_lo_f", "q_hi_f", "status",
                  "l2_leaves", "l3_leaves", "unres_boxes", "fock_evals", "max_N",
                  "min_lb_cert", "unres_area_frac", "p_min_u", "p_max_u", "th_min_u", "th_max_u"]
    with open(out_csv, "w", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(all_rows)

    print(f"\n=== Unified 391-Panel Coverage Check on [2^-34, 16] ===")
    print(f"  Contiguous gap-free exact rational coverage [2^-34, 16]: PASS ({n_tot} panels)")
    for k, v in counts.items():
        print(f"  {k:20s}: {v:3d} / {n_tot}")
    print(f"  Saved {out_csv}")


if __name__ == "__main__":
    main()
