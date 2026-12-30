/*
 * cordic_q15_tu.c -- Isolated Zero-FP Translation Unit for ZND-14 (ISO C17)
 * Compiled WITHOUT <math.h>; audited via isa_gate.py --strict (ZND-06):
 *   0 FP, 0 FMA, 0 DIV, 0 CHK, 0 ABI XMM, 0 EVEX across 100% of functions.
 *
 * License: MIT
 */
#include "cordic_q15.h"
#include "cordic_q15_lut.h"

#define Q15_MAX_VAL 32767

/* Strict ISO C17 arithmetic right-shift without signed-negative >> (§6.5.7 p5) */
static inline int32_t ashr32(int32_t v, int s) {
    uint32_t u = (uint32_t)v;
    return (v >= 0) ? (int32_t)(u >> s) : (int32_t)(~((~u) >> s));
}

static inline int64_t ashr64(int64_t v, int s) {
    uint64_t u = (uint64_t)v;
    return (v >= 0) ? (int64_t)(u >> s) : (int64_t)(~((~u) >> s));
}

static int32_t fold_quadrant_sin(uint16_t theta, int *out_neg) {
    uint32_t q = (uint32_t)(theta >> 14) & 3u;
    int32_t rem = (int32_t)(theta & 0x3FFFu);
    *out_neg = (int)(q >> 1);
    return (q & 1u) ? (16384 - rem) : rem;
}

void cordic16_sincos_q15(uint16_t theta, int16_t *out_sin, int16_t *out_cos) {
    uint32_t q = (uint32_t)(theta >> 14) & 3u;
    int32_t rem = (int32_t)(theta & 0x3FFFu);
    int32_t fold = (q & 1u) ? (16384 - rem) : rem;
    int32_t z = (int32_t)((uint32_t)fold << 16);
    int flip_x = (int)((q == 1u) | (q == 2u));
    int flip_y = (int)(q >> 1);
    int32_t cx, sy;

    if (z == 0) {
        cx = Q15_MAX_VAL;
        sy = 0;
    } else {
        int32_t x = CORDIC_K16_X0;
        int32_t y = 0;
        int i;
        for (i = 0; i < 16; ++i) {
            int32_t dx = ashr32(x, i);
            int32_t dy = ashr32(y, i);
            /* Branchless sign mask: 0 if z >= 0, -1 if z < 0 (ISO C17 safe) */
            int32_t m = -(int32_t)((uint32_t)z >> 31);
            int32_t s_dx = (dx ^ m) - m;
            int32_t s_dy = (dy ^ m) - m;
            int32_t s_at = (CORDIC_ATAN_U32[i] ^ m) - m;
            x -= s_dy;
            y += s_dx;
            z -= s_at;
        }
        cx = ashr32(x + 8192, 14);
        sy = ashr32(y + 8192, 14);
        if (cx > Q15_MAX_VAL) cx = Q15_MAX_VAL;
        if (cx < -Q15_MAX_VAL) cx = -Q15_MAX_VAL;
        if (sy > Q15_MAX_VAL) sy = Q15_MAX_VAL;
        if (sy < -Q15_MAX_VAL) sy = -Q15_MAX_VAL;
    }
    if (flip_x) cx = -cx;
    if (flip_y) sy = -sy;
    *out_sin = (int16_t)sy;
    *out_cos = (int16_t)cx;
}

int16_t poly5_sin_q15(uint16_t theta) {
    int neg = 0;
    int64_t t = (int64_t)fold_quadrant_sin(theta, &neg);
    int64_t u2 = (t * t) >> 14;
    int64_t acc = POLY5_C5;
    int64_t res;

    acc = POLY5_C3 + ashr64(acc * u2, 14);
    acc = POLY5_C1 + ashr64(acc * u2, 14);
    res = ashr64(acc * t + (1LL << 27), 28);
    if (res > Q15_MAX_VAL) res = Q15_MAX_VAL;
    return (int16_t)(neg ? -res : res);
}

void poly5_sincos_q15(uint16_t theta, int16_t *out_sin, int16_t *out_cos) {
    *out_sin = poly5_sin_q15(theta);
    *out_cos = poly5_sin_q15((uint16_t)(theta + 16384u));
}

int16_t poly7_sin_q15(uint16_t theta) {
    int neg = 0;
    int64_t t = (int64_t)fold_quadrant_sin(theta, &neg);
    int64_t u2 = (t * t) >> 14;
    int64_t acc = POLY7_C7;
    int64_t res;

    acc = POLY7_C5 + ashr64(acc * u2, 14);
    acc = POLY7_C3 + ashr64(acc * u2, 14);
    acc = POLY7_C1 + ashr64(acc * u2, 14);
    res = ashr64(acc * t + (1LL << 27), 28);
    if (res > Q15_MAX_VAL) res = Q15_MAX_VAL;
    return (int16_t)(neg ? -res : res);
}

void poly7_sincos_q15(uint16_t theta, int16_t *out_sin, int16_t *out_cos) {
    *out_sin = poly7_sin_q15(theta);
    *out_cos = poly7_sin_q15((uint16_t)(theta + 16384u));
}

int16_t lut_sin_q15(uint16_t theta) {
    int neg = 0;
    int32_t t = fold_quadrant_sin(theta, &neg);
    int32_t res;

    if (t == 16384) {
        res = (int32_t)Q15_SIN_LUT[256];
    } else {
        uint32_t idx = (uint32_t)t >> 6;
        int32_t frac = t & 63;
        int32_t y0 = (int32_t)Q15_SIN_LUT[idx];
        int32_t y1 = (int32_t)Q15_SIN_LUT[idx + 1u];
        res = y0 + ashr32((y1 - y0) * frac + 32, 6);
    }
    return (int16_t)(neg ? -res : res);
}

void lut_sincos_q15(uint16_t theta, int16_t *out_sin, int16_t *out_cos) {
    *out_sin = lut_sin_q15(theta);
    *out_cos = lut_sin_q15((uint16_t)(theta + 16384u));
}
