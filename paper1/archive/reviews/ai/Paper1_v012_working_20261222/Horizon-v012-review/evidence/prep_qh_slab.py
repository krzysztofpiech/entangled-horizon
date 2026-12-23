#!/usr/bin/env python3
"""
Compute 100% rigorous 220-bit Arb enclosures of the 6 spectral integrals and
2x2 sector covariance blocks (S_A, S_B, H) across the ENTIRE certified F7c
homodyne threshold interval:
    Q_h = [0.0862264249019952 - 5.23e-17, 0.0862264249019952 + 5.23e-17]
at a = 1, s = 3, sharp edges, WITHOUT grid.bin.
"""

import json
import math
import time
from fractions import Fraction
from pathlib import Path

from flint import arb as A, acb as C, ctx
from certify_witness import arb_integrals_at_q, arb_err

assert __debug__
OUT_DIR = Path(__file__).resolve().parent


def main():
    t0 = time.time()
    ctx.prec = 220
    pi = A.pi()

    # Exact rational endpoints enclosing [0.0862264249019952 +/- 5.23e-17]
    # Center = 862264249019952 / 10^16, half-width = 523 / 10^19 (pad generously to 6e-17)
    q_mid_f = Fraction(862264249019952, 10**16)
    dq_f = Fraction(6, 10**17)
    q_lo_f = q_mid_f - dq_f
    q_hi_f = q_mid_f + dq_f
    assert float(q_lo_f) <= 0.0862264249019952 - 5.23e-17
    assert float(q_hi_f) >= 0.0862264249019952 + 5.23e-17

    # Compute exact 220-bit Arb integrals at q_lo and q_hi (monotonicity gives exact enclosure for I_A, I_B, U_A, U_B!)
    IA_lo, IB_lo, UA_lo, UB_lo, x_lo, y_lo = arb_integrals_at_q(q_lo_f)
    IA_hi, IB_hi, UA_hi, UB_hi, x_hi, y_hi = arb_integrals_at_q(q_hi_f)

    # Since I_A, I_B, U_A, U_B are strictly decreasing in q (nonnegative integrands):
    IA = IA_hi.union(IA_lo)
    IB = IB_hi.union(IB_lo)
    UA = UA_hi.union(UA_lo)
    UB = UB_hi.union(UB_lo)

    # For Re C, Im C: on [q_lo, q_hi], |C(q) - C(q_lo)| <= (q_hi - q_lo) * e^{-pi q_lo}*(1 + b(q_lo)) * (sup |F|)^2
    # We proved sup |F| <= 0.376 < 1, so (sup |F|)^2 < 1!
    q_lo_a = A(q_lo_f.numerator) / q_lo_f.denominator
    dq_tot = A((q_hi_f - q_lo_f).numerator) / (q_hi_f - q_lo_f).denominator
    kC_max = (-pi * q_lo_a).exp() / (-(-2 * pi * q_lo_a).expm1())
    c_var = dq_tot * kC_max  # rigorous upper bound on |C(q) - C(q_lo)| for all q in [q_lo, q_hi]
    x = x_lo + arb_err(c_var)
    y = y_lo + arb_err(c_var)
    # Cross-check x_hi, y_hi lie inside x, y!
    assert x_hi.overlaps(x) and y_hi.overlaps(y)

    # Build 220-bit Arb enclosures of sector blocks S_A, S_B, H across the entire Q_h slab
    g = A(6).cosh() - 1
    h = A(6).sinh()

    def mat2_mul(X, Y):
        return [
            [X[0][0] * Y[0][0] + X[0][1] * Y[1][0], X[0][0] * Y[0][1] + X[0][1] * Y[1][1]],
            [X[1][0] * Y[0][0] + X[1][1] * Y[1][0], X[1][0] * Y[0][1] + X[1][1] * Y[1][1]],
        ]

    sIA, sIB = IA.sqrt(), IB.sqrt()
    TA = [[(IA + x) / sIA, y / sIA], [y / sIA, (IA - x) / sIA]]
    TB = [[(IB + x) / sIB, y / sIB], [y / sIB, (IB - x) / sIB]]
    TA2 = mat2_mul(TA, TA)
    TB2 = mat2_mul(TB, TB)
    wA_r = 1 + 2 * UA / IA
    wB_r = 1 + 2 * UB / IB
    SA = [[wA_r + g * TA2[0][0], g * TA2[0][1]], [g * TA2[1][0], wA_r + g * TA2[1][1]]]
    SB = [[wB_r + g * TB2[0][0], g * TB2[0][1]], [g * TB2[1][0], wB_r + g * TB2[1][1]]]
    Z = [[A(1), A(0)], [A(0), A(-1)]]
    H_blk = mat2_mul(TA, mat2_mul(Z, TB))
    H_blk = [[h * H_blk[0][0], h * H_blk[0][1]], [h * H_blk[1][0], h * H_blk[1][1]]]

    def to_f64_interval(ball):
        # Strictly enclosing IEEE-754 float64 pair [lo, hi]
        lo = float(ball.lower())
        hi = float(ball.upper())
        # Step 1 ULP outward to guarantee strict IEEE-754 enclosure regardless of conversion rounding
        lo = math.nextafter(lo, -math.inf)
        hi = math.nextafter(hi, math.inf)
        assert A(lo) <= ball <= A(hi)
        return [lo, hi]

    out = {
        "q_lo": str(q_lo_f),
        "q_hi": str(q_hi_f),
        "q_lo_float": float(q_lo_f),
        "q_hi_float": float(q_hi_f),
        "integrals_str": {
            "I_A": IA.str(22),
            "I_B": IB.str(22),
            "U_A": UA.str(22),
            "U_B": UB.str(22),
            "Re_C": x.str(22),
            "Im_C": y.str(22),
        },
        "SA": [[to_f64_interval(SA[i][j]) for j in range(2)] for i in range(2)],
        "SB": [[to_f64_interval(SB[i][j]) for j in range(2)] for i in range(2)],
        "H": [[to_f64_interval(H_blk[i][j]) for j in range(2)] for i in range(2)],
    }

    out_path = OUT_DIR / "qh_slab_inputs.json"
    with open(out_path, "w") as fp:
        json.dump(out, fp, indent=2)

    print(f"Computed Q_h slab 220-bit Arb enclosures in {time.time() - t0:.2f}s:")
    for k, v in out["integrals_str"].items():
        print(f"  {k:4s} = {v}")
    print(f"Saved strictly enclosing IEEE-754 sector blocks to {out_path}")


if __name__ == "__main__":
    main()
