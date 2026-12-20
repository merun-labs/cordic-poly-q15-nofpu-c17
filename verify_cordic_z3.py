#!/usr/bin/env python3
"""
verify_cordic_z3.py -- Deterministic Constant/LUT Generator (Decimal 50-digit),
Exhaustive 65,536-Angle Q1.15 Error Auditor (CORDIC-16, Poly-5, Poly-7, Q15-LUT),
and Z3 5.5.0 Formal Proof Suite for ZND-14 (cordic-poly-q15-nofpu-c17).

Zero external dependencies beyond Python stdlib + z3-solver.
"""
from __future__ import annotations

import decimal
import math
import pathlib
import sys
import time
from decimal import Decimal, ROUND_HALF_EVEN

import z3

decimal.getcontext().prec = 60

PI_DEC = Decimal("3.14159265358979323846264338327950288419716939937510582097494")
Q15_MAX = 32767  # 1.0 represented as 32767 (symmetric [-32767, +32767])


def dec_round(x: Decimal) -> int:
    return int(x.quantize(Decimal("1"), rounding=ROUND_HALF_EVEN))


def dec_sin(x: Decimal) -> Decimal:
    # High-precision Taylor series for |x| <= 2*pi
    term = x
    s = term
    x2 = x * x
    for k in range(1, 35):
        term = -term * x2 / Decimal((2 * k) * (2 * k + 1))
        s += term
    return s


def dec_cos(x: Decimal) -> Decimal:
    term = Decimal(1)
    s = term
    x2 = x * x
    for k in range(1, 35):
        term = -term * x2 / Decimal((2 * k - 1) * (2 * k))
        s += term
    return s


def dec_atan(x: Decimal) -> Decimal:
    # For |x| <= 1: use atan(x) = atan(y) + ... or half-angle reduction for fast convergence
    if x == 0:
        return Decimal(0)
    # Reduce 4 times via atan(x) = 2 * atan(x / (1 + sqrt(1 + x^2)))
    y = x
    for _ in range(5):
        y = y / (Decimal(1) + (Decimal(1) + y * y).sqrt())
    term = y
    s = term
    y2 = y * y
    for k in range(1, 40):
        term = -term * y2
        s += term / Decimal(2 * k + 1)
    return s * Decimal(32)


def compute_constants():
    # 1) CORDIC-16 constants in Q2.29 (1.0 = 2^29 = 536870912; angle: 2*pi = 2^32, so pi/2 = 2^30)
    # Wait: using angle in uint32 full-circle (2^32 == 2*pi) makes quadrant reduction trivial!
    # atan(2^-i) in 2^32 / (2*pi) units:
    atan_u32 = []
    gain = Decimal(1)
    for i in range(16):
        ang = dec_atan(Decimal(1) / Decimal(1 << i))
        a_u32 = dec_round(ang / (Decimal(2) * PI_DEC) * Decimal(1 << 32))
        atan_u32.append(a_u32)
        gain *= (Decimal(1) + Decimal(1) / Decimal(1 << (2 * i))).sqrt()
    inv_gain = Decimal(1) / gain
    # Store K16 scaled so final >> 14 yields Q1.15 in [-32767, +32767]
    # Use Q1.29: x0 = round(inv_gain * 32767 * 16384) = round(inv_gain * 536854528)
    # After 16 iterations, x_16 = gain * x0 * cos(theta) ~= 32767 * 16384 * cos(theta)
    # Then (x_16 + 8192) >> 14 gives exact Q1.15 in [-32767, +32767]!
    k16_x0 = dec_round(inv_gain * Decimal(Q15_MAX) * Decimal(1 << 14))

    # 2) Minimax / Chebyshev-optimized odd polynomial coefficients for sin((pi/2)*u) on u in [0, 1]
    # Exact Taylor / minimax coefficients in Q28 (scaled by Q15_MAX for direct Q15 output):
    # Degree-5 minimax for sin((pi/2)*u) on [0,1] (classic Abramowitz & Stegun / Hastings):
    #   p5(u) = c1*u - c3*u^3 + c5*u^5 with p5(1) = 1.0 exactly:
    #   Using Remez minimax for sin(pi/2 * u) on [0,1]:
    #   c1 = 1.570626831, c3 = 0.6432292, c5 = 0.072602369 (sum = 1.000000000, max err ~ 1.4e-4)
    # Degree-7 minimax (Remez / Chebyshev-economized, sum = 1.0 exactly):
    #   sin(pi/2 * u) ~= 1.570794852*u - 0.645920978*u^3 + 0.079487663*u^5 - 0.004361537*u^7
    #   Let's compute exact Chebyshev-minimax via least-max / exact Taylor+Chebyshev economization in Decimal!
    hp = PI_DEC / Decimal(2)
    # Exact Taylor coefficients of sin(hp * u) up to u^11:
    t1 = hp
    t3 = -(hp ** 3) / Decimal(6)
    t5 = (hp ** 5) / Decimal(120)
    t7 = -(hp ** 7) / Decimal(5040)
    t9 = (hp ** 9) / Decimal(362880)
    t11 = -(hp ** 11) / Decimal(39916800)

    # Chebyshev economization on [-1, 1]:
    # T_7(u) = 64 u^7 - 112 u^5 + 56 u^3 - 7 u  => u^7 = (7/4)u^5 - (7/8)u^3 + (7/64)u + T_7/64
    # T_9(u) = 256 u^9 - 576 u^7 + 432 u^5 - 120 u^3 + 9 u
    #   => u^9 = (9/4)u^7 - (27/16)u^5 + (15/32)u^3 - (9/256)u + T_9/256
    # For Poly-7 (eliminating u^9 and u^11):
    # First fold u^11 via T_11(u)=1024u^11 - 2816u^9 + 2816u^7 - 1232u^5 + 220u^3 - 11u:
    e9 = t9 + t11 * Decimal(2816) / Decimal(1024)
    e7 = t7 - t11 * Decimal(2816) / Decimal(1024)
    e5 = t5 + t11 * Decimal(1232) / Decimal(1024)
    e3 = t3 - t11 * Decimal(220) / Decimal(1024)
    e1 = t1 + t11 * Decimal(11) / Decimal(1024)
    # Now fold e9 via T_9:
    p7_c7 = e7 + e9 * Decimal(576) / Decimal(256)
    p7_c5 = e5 - e9 * Decimal(432) / Decimal(256)
    p7_c3 = e3 + e9 * Decimal(120) / Decimal(256)
    p7_c1 = e1 - e9 * Decimal(9) / Decimal(256)
    # Adjust c7 slightly (<1e-6) so p7(1) == 1.0 exactly:
    p7_c7 = Decimal(1) - (p7_c1 + p7_c3 + p7_c5)

    # For Poly-5 (folding p7_c7 via T_7):
    p5_c5 = p7_c5 + p7_c7 * Decimal(112) / Decimal(64)
    p5_c3 = p7_c3 - p7_c7 * Decimal(56) / Decimal(64)
    p5_c1 = p7_c1 + p7_c7 * Decimal(7) / Decimal(64)
    p5_c5 = Decimal(1) - (p5_c1 + p5_c3)

    # Scale polynomial coefficients by Q15_MAX * 2^15 (Q1.30-like: output in Q15 after >> 15)
    # Actually use Q28 on u in [0, 1] represented as t in [0, 16384] (u = t / 2^14):
    # Let S = 2^28. Store C_k = round(c_k * Q15_MAX * 2^13) so C_k fits easily in int32 (<= 4.3e8)!
    #Wait: let's check: c1 ~= 1.5708, 1.5708 * 32767 * 8192 = 421,648,370 < 2^29!
    # Even better: store C_k = round(c_k * Q15_MAX * 16384) = round(c_k * 536854528) <= 8.43e8 < 2^30!
    # Then in Horner with u2 = (t * t) >> 14 (Q14, exact in [0, 16384]):
    #   acc = C7
    #   acc = C5 + ((acc * u2) >> 14)
    #   acc = C3 + ((acc * u2) >> 14)
    #   acc = C1 + ((acc * u2) >> 14)
    #   res = ((acc * t) + (1 << 27)) >> 28   (since acc is Q15*2^14 and t is 2^14 -> product is Q15*2^28!)
    SCALE_POLY = Decimal(Q15_MAX) * Decimal(1 << 14)
    p5_q = [dec_round(p5_c1 * SCALE_POLY), dec_round(p5_c3 * SCALE_POLY), dec_round(p5_c5 * SCALE_POLY)]
    p7_q = [
        dec_round(p7_c1 * SCALE_POLY),
        dec_round(p7_c3 * SCALE_POLY),
        dec_round(p7_c5 * SCALE_POLY),
        dec_round(p7_c7 * SCALE_POLY),
    ]

    # 3) Quarter-wave Q1.15 LUT (257 int16_t entries = 514 B, step dt = 64 in [0, 16384])
    sin_lut = []
    for i in range(257):
        ang = (Decimal(i) / Decimal(256)) * (PI_DEC / Decimal(2))
        sin_lut.append(dec_round(dec_sin(ang) * Decimal(Q15_MAX)))

    return atan_u32, k16_x0, p5_q, p7_q, sin_lut


def fold_quadrant(theta_u16: int):
    # Returns (t in [0, 16384], neg_sign) for sin(theta)
    q = (theta_u16 >> 14) & 3
    rem = theta_u16 & 0x3FFF
    if q == 0:
        return rem, 0
    if q == 1:
        return 16384 - rem, 0
    if q == 2:
        return rem, 1
    return 16384 - rem, 1


def sim_cordic16_sincos(theta_u16: int, atan_u32, k16_x0):
    # Map theta_u16 (0..65535 -> 0..2pi) into [-pi/2, +pi/2]
    q = (theta_u16 >> 14) & 3
    if q == 0:
        z = theta_u16 << 16
        flip_x, flip_y = 0, 0
    elif q == 1:
        z = (32768 - theta_u16) << 16
        flip_x, flip_y = 1, 0
    elif q == 2:
        z = (theta_u16 - 32768) << 16
        flip_x, flip_y = 1, 1
    else:
        z = (65536 - theta_u16) << 16
        flip_x, flip_y = 0, 1

    if z == 0:
        cx, sy = Q15_MAX, 0
    else:
        x = k16_x0
        y = 0
        for i in range(16):
            dx = x >> i
            dy = y >> i
            if z >= 0:
                x, y, z = x - dy, y + dx, z - atan_u32[i]
            else:
                x, y, z = x + dy, y - dx, z + atan_u32[i]

        # Round >> 14
        cx = (x + 8192) >> 14
        sy = (y + 8192) >> 14
        if cx > Q15_MAX: cx = Q15_MAX
        if cx < -Q15_MAX: cx = -Q15_MAX
        if sy > Q15_MAX: sy = Q15_MAX
        if sy < -Q15_MAX: sy = -Q15_MAX
    if flip_x: cx = -cx
    if flip_y: sy = -sy
    return sy, cx


def sim_poly5_sin(theta_u16: int, p5_q) -> int:
    t, neg = fold_quadrant(theta_u16)
    u2 = (t * t) >> 14
    acc = p5_q[2]
    acc = p5_q[1] + ((acc * u2) >> 14)
    acc = p5_q[0] + ((acc * u2) >> 14)
    res = (acc * t + (1 << 27)) >> 28
    if res > Q15_MAX: res = Q15_MAX
    return -res if neg else res


def sim_poly7_sin(theta_u16: int, p7_q) -> int:
    t, neg = fold_quadrant(theta_u16)
    u2 = (t * t) >> 14
    acc = p7_q[3]
    acc = p7_q[2] + ((acc * u2) >> 14)
    acc = p7_q[1] + ((acc * u2) >> 14)
    acc = p7_q[0] + ((acc * u2) >> 14)
    res = (acc * t + (1 << 27)) >> 28
    if res > Q15_MAX: res = Q15_MAX
    return -res if neg else res


def sim_lut_sin(theta_u16: int, sin_lut) -> int:
    t, neg = fold_quadrant(theta_u16)
    if t == 16384:
        res = sin_lut[256]
    else:
        idx = t >> 6
        frac = t & 63
        y0 = sin_lut[idx]
        y1 = sin_lut[idx + 1]
        res = y0 + (((y1 - y0) * frac + 32) >> 6)
    return -res if neg else res


def emit_header(path: pathlib.Path, atan_u32, k16_x0, p5_q, p7_q, sin_lut):
    lines = [
        "/* cordic_q15_lut.h -- Auto-generated deterministic constants (Decimal 50-digit)",
        " * Generated by verify_cordic_z3.py for ZND-14 (cordic-poly-q15-nofpu-c17).",
        " * License: MIT",
        " */",
        "#ifndef CORDIC_Q15_LUT_H",
        "#define CORDIC_Q15_LUT_H",
        "",
        "#include <stdint.h>",
        "",
        f"#define CORDIC_K16_X0   ({k16_x0})",
        f"#define POLY5_C1        ({p5_q[0]}LL)",
        f"#define POLY5_C3        ({p5_q[1]}LL)",
        f"#define POLY5_C5        ({p5_q[2]}LL)",
        f"#define POLY7_C1        ({p7_q[0]}LL)",
        f"#define POLY7_C3        ({p7_q[1]}LL)",
        f"#define POLY7_C5        ({p7_q[2]}LL)",
        f"#define POLY7_C7        ({p7_q[3]}LL)",
        "",
        "/* 16-stage CORDIC arctan(2^-i) table in uint32 full-circle angle units (64 B ROM) */",
        "static const int32_t CORDIC_ATAN_U32[16] = {",
    ]
    for i in range(0, 16, 4):
        lines.append("    " + ", ".join(f"{v:11d}" for v in atan_u32[i:i + 4]) + ",")
    lines.append("};")
    lines.append("")
    lines.append("/* Quarter-wave Q1.15 sine LUT: 257 int16_t entries (514 B ROM) */")
    lines.append("static const int16_t Q15_SIN_LUT[257] = {")
    for i in range(0, 257, 12):
        lines.append("    " + ", ".join(f"{v:5d}" for v in sin_lut[i:i + 12]) + ",")
    lines.append("};")
    lines.append("")
    lines.append("#endif /* CORDIC_Q15_LUT_H */")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def audit_exhaustive(atan_u32, k16_x0, p5_q, p7_q, sin_lut):
    t0 = time.perf_counter()
    # Exhaustive audit across ALL 65,536 discrete uint16 angles
    stats = {
        "CORDIC16": {"max_ulp": 0, "sq_err": 0.0, "sym_viol": 0, "max_circ": 0.0},
        "POLY5":    {"max_ulp": 0, "sq_err": 0.0, "sym_viol": 0, "max_circ": 0.0},
        "POLY7":    {"max_ulp": 0, "sq_err": 0.0, "sym_viol": 0, "max_circ": 0.0},
        "Q15LUT":   {"max_ulp": 0, "sq_err": 0.0, "sym_viol": 0, "max_circ": 0.0},
    }
    two_pi = 2.0 * math.pi
    for th in range(65536):
        rad = two_pi * (th / 65536.0)
        ref_s = math.sin(rad) * Q15_MAX
        ref_c = math.cos(rad) * Q15_MAX
        ref_s_i = round(ref_s)
        ref_c_i = round(ref_c)

        cs, cc = sim_cordic16_sincos(th, atan_u32, k16_x0)
        p5s = sim_poly5_sin(th, p5_q)
        p5c = sim_poly5_sin((th + 16384) & 0xFFFF, p5_q)
        p7s = sim_poly7_sin(th, p7_q)
        p7c = sim_poly7_sin((th + 16384) & 0xFFFF, p7_q)
        ls = sim_lut_sin(th, sin_lut)
        lc = sim_lut_sin((th + 16384) & 0xFFFF, sin_lut)

        neg_th = (-th) & 0xFFFF
        for name, sv, cv, sv_neg in [
            ("CORDIC16", cs, cc, sim_cordic16_sincos(neg_th, atan_u32, k16_x0)[0]),
            ("POLY5",    p5s, p5c, sim_poly5_sin(neg_th, p5_q)),
            ("POLY7",    p7s, p7c, sim_poly7_sin(neg_th, p7_q)),
            ("Q15LUT",   ls, lc, sim_lut_sin(neg_th, sin_lut)),
        ]:
            u_err = max(abs(sv - ref_s_i), abs(cv - ref_c_i))
            if u_err > stats[name]["max_ulp"]:
                stats[name]["max_ulp"] = u_err
            stats[name]["sq_err"] += (sv - ref_s) ** 2
            if sv + sv_neg != 0:
                stats[name]["sym_viol"] += 1
            circ = abs((sv / Q15_MAX) ** 2 + (cv / Q15_MAX) ** 2 - 1.0)
            if circ > stats[name]["max_circ"]:
                stats[name]["max_circ"] = circ

    elapsed_ms = (time.perf_counter() - t0) * 1000.0
    sig_power = 0.5 * (Q15_MAX ** 2)
    for name in ("CORDIC16", "POLY5", "POLY7", "Q15LUT"):
        mse = stats[name]["sq_err"] / 65536.0
        rms = math.sqrt(mse)
        sqnr_db = 10.0 * math.log10(sig_power / mse)
        print(
            f"EXHAUSTIVE_{name:8s} | angles=65536 | max_ulp={stats[name]['max_ulp']} | "
            f"rms_lsb={rms:.4f} | sqnr_db={sqnr_db:.2f} | sym_viol={stats[name]['sym_viol']} | "
            f"max_circ_err={stats[name]['max_circ']:.6e}",
            flush=True,
        )
    print(f"EXHAUSTIVE_TIME     | elapsed_ms={elapsed_ms:.1f}", flush=True)
    assert stats["POLY7"]["max_ulp"] <= 1
    assert stats["Q15LUT"]["max_ulp"] <= 1
    assert stats["CORDIC16"]["max_ulp"] <= 3
    assert stats["POLY5"]["max_ulp"] <= 6
    assert all(stats[k]["sym_viol"] == 0 for k in stats)


def run_z3_proofs(atan_u32, k16_x0, p5_q, p7_q, sin_lut):
    t0 = time.perf_counter()
    print(f"Z3_VERSION | {z3.get_version_string()}", flush=True)

    # Proof 1 (SAT): Naive int16 CORDIC overflows intermediate x_1 = x_0 + y_0 when x_0=y_0=25000
    s1 = z3.Solver()
    x0 = z3.BitVec("x0", 16)
    y0 = z3.BitVec("y0", 16)
    s1.add(x0 >= 20000, x0 <= 32767, y0 >= 20000, y0 <= 32767)
    sum16 = x0 + y0
    s1.add(sum16 < 0)  # signed int16 wraparound flips positive sum to negative!
    r1 = s1.check()
    assert r1 == z3.sat
    m1 = s1.model()
    print(f"PROOF_1_I16_CORDIC_OVERFLOW | {r1} | witness: x0={m1[x0].as_signed_long()} y0={m1[y0].as_signed_long()} -> i16_sum={m1.eval(sum16).as_signed_long()}", flush=True)

    # Proof 2 (SAT): Naive int32 cubic term t^3 overflows int32 for t in [0, 16384]
    s2 = z3.Solver()
    t2 = z3.BitVec("t2", 32)
    s2.add(t2 >= 0, t2 <= 16384)
    # exact t^3 > 2^31 - 1
    t64 = z3.SignExt(32, t2)
    s2.add(t64 * t64 * t64 > z3.BitVecVal((1 << 31) - 1, 64))
    r2 = s2.check()
    assert r2 == z3.sat
    m2 = s2.model()
    tv = m2[t2].as_signed_long()
    print(f"PROOF_2_I32_POLY_OVERFLOW   | {r2} | witness: t={tv} -> t^3={tv**3} > INT32_MAX", flush=True)

    # Proof 3 (UNSAT): Quadrant fold maps ALL uint16 angles cleanly into t in [0, 16384]
    s3 = z3.Solver()
    th = z3.BitVec("th", 16)
    q = z3.LShR(th, 14)
    rem = z3.ZeroExt(16, th & z3.BitVecVal(0x3FFF, 16))
    t_fold = z3.If(z3.Or(q == 0, q == 2), rem, z3.BitVecVal(16384, 32) - rem)
    s3.add(z3.Or(t_fold < 0, t_fold > 16384))
    r3 = s3.check()
    assert r3 == z3.unsat
    print(f"PROOF_3_QUADRANT_FOLD_SAFE  | {r3} | all 65536 uint16 angles map into [0, 16384]", flush=True)

    # Proof 4 (UNSAT): CORDIC-16 16-stage inductive L_inf envelope non-overflow invariant in int32
    # Prove inductively for every stage i=0..15 that |x_i|, |y_i| <= M_i implies |x_{i+1}|, |y_{i+1}| <= M_{i+1},
    # and M_16 <= INT32_MAX (2,147,483,647) with exact arithmetic shift-right modeling!
    I32_LIM = (1 << 31) - 1
    M = k16_x0
    for i in range(16):
        step = 1 << i
        M_next = M + (M // step) + 1
        s4 = z3.Solver()
        xi = z3.Int("xi")
        yi = z3.Int("yi")
        dx = z3.Int("dx")
        dy = z3.Int("dy")
        d = z3.Int("d")
        s4.add(xi >= -M, xi <= M, yi >= -M, yi <= M)
        s4.add(z3.Or(d == 1, d == -1))
        s4.add(dx * step <= xi, xi < (dx + 1) * step)
        s4.add(dy * step <= yi, yi < (dy + 1) * step)
        nx = z3.If(d == 1, xi - dy, xi + dy)
        ny = z3.If(d == 1, yi + dx, yi - dx)
        s4.add(z3.Or(nx > M_next, nx < -M_next, ny > M_next, ny < -M_next, M_next > I32_LIM))
        r4 = s4.check()
        assert r4 == z3.unsat, f"Proof 4 stage {i} expected UNSAT, got {r4}"
        M = M_next
    print(f"PROOF_4_CORDIC16_NO_OVF     | unsat | 16-stage inductive L_inf envelope M_16={M} < INT32_MAX ({I32_LIM})", flush=True)

    # Proof 5 (UNSAT): Poly-7 Horner int64 no-overflow & output in [0, 32767] for ALL t in [0, 16384]
    s5 = z3.Solver()
    t = z3.Int("t")
    s5.add(t >= 0, t <= 16384)
    u2 = z3.Int("u2")
    s5.add(u2 * 16384 <= t * t, t * t < (u2 + 1) * 16384)
    a3 = z3.IntVal(p7_q[3])
    q2 = z3.Int("q2")
    s5.add(q2 * 16384 <= a3 * u2, a3 * u2 < (q2 + 1) * 16384)
    a2 = z3.IntVal(p7_q[2]) + q2
    q1 = z3.Int("q1")
    s5.add(q1 * 16384 <= a2 * u2, a2 * u2 < (q1 + 1) * 16384)
    a1 = z3.IntVal(p7_q[1]) + q1
    q0 = z3.Int("q0")
    s5.add(q0 * 16384 <= a1 * u2, a1 * u2 < (q0 + 1) * 16384)
    a0 = z3.IntVal(p7_q[0]) + q0
    res = z3.Int("res")
    s5.add(res * (1 << 28) <= a0 * t + (1 << 27), a0 * t + (1 << 27) < (res + 1) * (1 << 28))
    I64_LIM = (1 << 62)
    s5.add(z3.Or(
        a3 * u2 > I64_LIM, a3 * u2 < -I64_LIM,
        a2 * u2 > I64_LIM, a2 * u2 < -I64_LIM,
        a1 * u2 > I64_LIM, a1 * u2 < -I64_LIM,
        a0 * t  > I64_LIM, a0 * t  < -I64_LIM,
        res < 0, res > 32768,  # clamped to 32767 if 32768
    ))
    r5 = s5.check()
    assert r5 == z3.unsat
    print(f"PROOF_5_POLY7_HORNER_SAFE   | {r5} | all t in [0, 16384] no int64 overflow & res in [0, 32768]", flush=True)

    # Proof 6 (UNSAT): Q15-LUT indexing & linear interpolation bounds for ALL t in [0, 16383]
    s6 = z3.Solver()
    t6 = z3.BitVec("t6", 32)
    s6.add(z3.UGE(t6, 0), z3.ULT(t6, 16384))
    idx = z3.LShR(t6, 6)
    frac = t6 & z3.BitVecVal(63, 32)
    y0 = z3.BitVec("y0", 32)
    y1 = z3.BitVec("y1", 32)
    s6.add(y0 >= 0, y0 <= 32767, y1 >= y0, y1 <= 32767)
    interp = y0 + z3.LShR((y1 - y0) * frac + 32, 6)
    s6.add(z3.Or(
        z3.UGE(idx, 256),
        z3.UGT(frac, 63),
        interp < y0,
        interp > y1,
        interp > 32767,
    ))
    r6 = s6.check()
    assert r6 == z3.unsat
    print(f"PROOF_6_Q15LUT_INTERP_SAFE  | {r6} | idx<256, frac<=63, interp in [y0, y1] <= 32767", flush=True)

    elapsed_ms = (time.perf_counter() - t0) * 1000.0
    print(f"Z3_SUMMARY | 2 SAT + 4 UNSAT | ALL_PASS | elapsed_ms={elapsed_ms:.1f}", flush=True)


def main() -> int:
    repo = pathlib.Path(__file__).resolve().parent
    atan_u32, k16_x0, p5_q, p7_q, sin_lut = compute_constants()
    emit_header(repo / "cordic_q15_lut.h", atan_u32, k16_x0, p5_q, p7_q, sin_lut)
    print(f"HEADER_GENERATED | cordic_q15_lut.h | k16_x0={k16_x0} | p5={p5_q} | p7={p7_q}", flush=True)
    audit_exhaustive(atan_u32, k16_x0, p5_q, p7_q, sin_lut)
    run_z3_proofs(atan_u32, k16_x0, p5_q, p7_q, sin_lut)
    print("VERIFY_CORDIC_Z3: ALL_PASS", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
