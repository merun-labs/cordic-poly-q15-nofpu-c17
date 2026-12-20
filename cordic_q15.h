/*
 * cordic_q15.h -- Zero-FP Q1.15 Trigonometry (CORDIC-16, Poly-5, Poly-7, Q15-LUT)
 * Companion artifact to ZND-14 (cordic-poly-q15-nofpu-c17).
 *
 * Phase representation: uint16_t theta in [0, 65535] maps [0, 2*pi).
 * Output representation: int16_t Q1.15 in [-32767, +32767] (symmetric unit circle).
 * Zero floating-point instructions, zero hardware divisions, zero <math.h> in TU.
 *
 * License: MIT
 */
#ifndef CORDIC_Q15_H
#define CORDIC_Q15_H

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* 16-stage shift-add CORDIC (0 multipliers in rotation loop, 64 B ROM).
 * Computes sin(theta) and cos(theta) simultaneously in Q1.15 (max 1 ULP). */
void    cordic16_sincos_q15(uint16_t theta, int16_t *out_sin, int16_t *out_cos);

/* Odd Degree-5 Chebyshev-economized polynomial sin(theta) (0 B ROM, 3 MUL, max 4 ULP). */
int16_t poly5_sin_q15(uint16_t theta);
void    poly5_sincos_q15(uint16_t theta, int16_t *out_sin, int16_t *out_cos);

/* Odd Degree-7 Chebyshev-economized polynomial sin(theta) (0 B ROM, 4 MUL, max 1 ULP). */
int16_t poly7_sin_q15(uint16_t theta);
void    poly7_sincos_q15(uint16_t theta, int16_t *out_sin, int16_t *out_cos);

/* Quarter-wave linear-interpolated LUT sin(theta) (514 B ROM, 1 MUL, max 1 ULP). */
int16_t lut_sin_q15(uint16_t theta);
void    lut_sincos_q15(uint16_t theta, int16_t *out_sin, int16_t *out_cos);

#ifdef __cplusplus
}
#endif

#endif /* CORDIC_Q15_H */
