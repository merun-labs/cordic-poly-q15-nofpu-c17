/*
 * cordic_bench.c -- Exhaustive 65,536-Angle Verification & Dual-Silicon ABBA
 * Benchmark for ZND-14 (cordic-poly-q15-nofpu-c17):
 *   CORDIC-16 vs. Poly-5 vs. Poly-7 vs. Q15-LUT vs. FP64 libm (sin + sincos).
 *
 * License: MIT
 */
#if defined(__linux__)
#ifndef _GNU_SOURCE
#define _GNU_SOURCE
#endif
#endif

#if defined(_MSC_VER)
#pragma fp_contract(off)
#elif defined(__clang__)
#pragma STDC FP_CONTRACT OFF
#endif

#include "cordic_q15.h"

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#if defined(_WIN32)
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#else
#include <sched.h>
#include <time.h>
#include <unistd.h>
#endif

static const double TWO_PI_D = 6.2831853071795864769252867665590057683943388;
static const double Q15_SCALE_D = 32767.0;

static uint64_t xs64_next(uint64_t *st) {
    uint64_t x = *st;
    x ^= x >> 12;
    x ^= x << 25;
    x ^= x >> 27;
    *st = x;
    return x * 0x2545F4914F6CDD1DULL;
}

static uint64_t fnv64_u32(uint64_t h, uint32_t v) {
    int b;
    for (b = 0; b < 4; ++b) {
        h ^= (v >> (b * 8)) & 0xFFu;
        h *= 1099511628211ULL;
    }
    return h;
}

static int pin_core2(void) {
#if defined(_WIN32)
    DWORD_PTR mask = (DWORD_PTR)1u << 2;
    return SetThreadAffinityMask(GetCurrentThread(), mask) != 0 ? 1 : 0;
#elif defined(__linux__)
    cpu_set_t set;
    CPU_ZERO(&set);
    CPU_SET(2, &set);
    return sched_setaffinity(0, sizeof(set), &set) == 0 ? 1 : 0;
#else
    return 0;
#endif
}

static double now_ns(void) {
#if defined(_WIN32)
    static LARGE_INTEGER freq;
    LARGE_INTEGER cnt;
    if (freq.QuadPart == 0) QueryPerformanceFrequency(&freq);
    QueryPerformanceCounter(&cnt);
    return (double)cnt.QuadPart * 1e9 / (double)freq.QuadPart;
#else
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC_RAW, &ts);
    return (double)ts.tv_sec * 1e9 + (double)ts.tv_nsec;
#endif
}

static int cmp_double(const void *a, const void *b) {
    double da = *(const double *)a;
    double db = *(const double *)b;
    return (da > db) - (da < db);
}

static double quantile_sorted(const double *a, size_t n, double q) {
    double pos = q * (double)(n - 1u);
    size_t lo = (size_t)pos;
    size_t hi = (lo + 1u < n) ? (lo + 1u) : lo;
    double frac = pos - (double)lo;
    return a[lo] + frac * (a[hi] - a[lo]);
}

/* Layer 0 & Layer 1: Exhaustive 65,536-Angle Audit & Pure-Integer Cross-OS Hash */
static int run_exhaustive_audit(void) {
    uint64_t h_cordic = 14695981039346656037ULL;
    uint64_t h_poly5  = 14695981039346656037ULL;
    uint64_t h_poly7  = 14695981039346656037ULL;
    uint64_t h_lut    = 14695981039346656037ULL;
    int max_ulp_c = 0, max_ulp_p5 = 0, max_ulp_p7 = 0, max_ulp_l = 0;
    double sq_c = 0.0, sq_p5 = 0.0, sq_p7 = 0.0, sq_l = 0.0;
    double circ_c = 0.0, circ_p5 = 0.0, circ_p7 = 0.0, circ_l = 0.0;
    int sym_fail = 0;
    uint32_t th;

    for (th = 0u; th < 65536u; ++th) {
        uint16_t a = (uint16_t)th;
        uint16_t na = (uint16_t)(0u - a);
        double rad = TWO_PI_D * ((double)th / 65536.0);
        double rs = sin(rad) * Q15_SCALE_D;
        double rc = cos(rad) * Q15_SCALE_D;
        int rsi = (int)llround(rs);
        int rci = (int)llround(rc);

        int16_t cs, cc, csn, ccn;
        int16_t p5s, p5c, p7s, p7c, ls, lc;
        int e;
        double ce;

        cordic16_sincos_q15(a, &cs, &cc);
        cordic16_sincos_q15(na, &csn, &ccn);
        poly5_sincos_q15(a, &p5s, &p5c);
        poly7_sincos_q15(a, &p7s, &p7c);
        lut_sincos_q15(a, &ls, &lc);

        if ((int)cs + (int)csn != 0) sym_fail++;
        if ((int)p5s + (int)poly5_sin_q15(na) != 0) sym_fail++;
        if ((int)p7s + (int)poly7_sin_q15(na) != 0) sym_fail++;
        if ((int)ls + (int)lut_sin_q15(na) != 0) sym_fail++;

        h_cordic = fnv64_u32(h_cordic, ((uint32_t)(uint16_t)cs << 16) | (uint16_t)cc);
        h_poly5  = fnv64_u32(h_poly5,  ((uint32_t)(uint16_t)p5s << 16) | (uint16_t)p5c);
        h_poly7  = fnv64_u32(h_poly7,  ((uint32_t)(uint16_t)p7s << 16) | (uint16_t)p7c);
        h_lut    = fnv64_u32(h_lut,    ((uint32_t)(uint16_t)ls << 16) | (uint16_t)lc);

        e = abs((int)cs - rsi); if (e > max_ulp_c) max_ulp_c = e;
        e = abs((int)cc - rci); if (e > max_ulp_c) max_ulp_c = e;
        e = abs((int)p5s - rsi); if (e > max_ulp_p5) max_ulp_p5 = e;
        e = abs((int)p5c - rci); if (e > max_ulp_p5) max_ulp_p5 = e;
        e = abs((int)p7s - rsi); if (e > max_ulp_p7) max_ulp_p7 = e;
        e = abs((int)p7c - rci); if (e > max_ulp_p7) max_ulp_p7 = e;
        e = abs((int)ls - rsi); if (e > max_ulp_l) max_ulp_l = e;
        e = abs((int)lc - rci); if (e > max_ulp_l) max_ulp_l = e;

        sq_c  += ((double)cs - rs) * ((double)cs - rs);
        sq_p5 += ((double)p5s - rs) * ((double)p5s - rs);
        sq_p7 += ((double)p7s - rs) * ((double)p7s - rs);
        sq_l  += ((double)ls - rs) * ((double)ls - rs);

        ce = fabs(((double)cs / Q15_SCALE_D) * ((double)cs / Q15_SCALE_D) +
                  ((double)cc / Q15_SCALE_D) * ((double)cc / Q15_SCALE_D) - 1.0);
        if (ce > circ_c) circ_c = ce;
        ce = fabs(((double)p5s / Q15_SCALE_D) * ((double)p5s / Q15_SCALE_D) +
                  ((double)p5c / Q15_SCALE_D) * ((double)p5c / Q15_SCALE_D) - 1.0);
        if (ce > circ_p5) circ_p5 = ce;
        ce = fabs(((double)p7s / Q15_SCALE_D) * ((double)p7s / Q15_SCALE_D) +
                  ((double)p7c / Q15_SCALE_D) * ((double)p7c / Q15_SCALE_D) - 1.0);
        if (ce > circ_p7) circ_p7 = ce;
        ce = fabs(((double)ls / Q15_SCALE_D) * ((double)ls / Q15_SCALE_D) +
                  ((double)lc / Q15_SCALE_D) * ((double)lc / Q15_SCALE_D) - 1.0);
        if (ce > circ_l) circ_l = ce;
    }

    {
        double sig_pow = 0.5 * Q15_SCALE_D * Q15_SCALE_D;
        printf("AUDIT_CORDIC16 | angles=65536 | max_ulp=%d | rms=%.4f | sqnr_db=%.2f | max_circ=%.6e | FNV64=0x%016llx\n",
               max_ulp_c, sqrt(sq_c / 65536.0), 10.0 * log10(sig_pow / (sq_c / 65536.0)), circ_c, (unsigned long long)h_cordic);
        printf("AUDIT_POLY5    | angles=65536 | max_ulp=%d | rms=%.4f | sqnr_db=%.2f | max_circ=%.6e | FNV64=0x%016llx\n",
               max_ulp_p5, sqrt(sq_p5 / 65536.0), 10.0 * log10(sig_pow / (sq_p5 / 65536.0)), circ_p5, (unsigned long long)h_poly5);
        printf("AUDIT_POLY7    | angles=65536 | max_ulp=%d | rms=%.4f | sqnr_db=%.2f | max_circ=%.6e | FNV64=0x%016llx\n",
               max_ulp_p7, sqrt(sq_p7 / 65536.0), 10.0 * log10(sig_pow / (sq_p7 / 65536.0)), circ_p7, (unsigned long long)h_poly7);
        printf("AUDIT_Q15LUT   | angles=65536 | max_ulp=%d | rms=%.4f | sqnr_db=%.2f | max_circ=%.6e | FNV64=0x%016llx\n",
               max_ulp_l, sqrt(sq_l / 65536.0), 10.0 * log10(sig_pow / (sq_l / 65536.0)), circ_l, (unsigned long long)h_lut);
        printf("AUDIT_SYMMETRY | sym_fail=%d\n", sym_fail);
    }

    return (sym_fail != 0 || max_ulp_c > 1 || max_ulp_p5 > 4 || max_ulp_p7 > 1 || max_ulp_l > 1);
}

static volatile int64_t g_sink = 0;

static void report_abba(const char *tag, const double *ta, const double *tb,
                        size_t r, double calls_per_run) {
    double ratios[32], sa[32], sb[32], sr[32];
    size_t i;
    double med_a, med_b, med_r, q25, q75, riqr;

    for (i = 0u; i < r; ++i) {
        ratios[i] = ta[i] / tb[i];
        sa[i] = ta[i]; sb[i] = tb[i]; sr[i] = ratios[i];
    }
    qsort(sa, r, sizeof(double), cmp_double);
    qsort(sb, r, sizeof(double), cmp_double);
    qsort(sr, r, sizeof(double), cmp_double);

    med_a = quantile_sorted(sa, r, 0.5);
    med_b = quantile_sorted(sb, r, 0.5);
    med_r = quantile_sorted(sr, r, 0.5);
    q25 = quantile_sorted(sr, r, 0.25);
    q75 = quantile_sorted(sr, r, 0.75);
    riqr = (med_r > 0.0) ? ((q75 - q25) / med_r * 100.0) : 999.0;

    printf("ABBA_%s | pairs=%zu | base_ns=%.2f (%.2f M/s) | cand_ns=%.2f (%.2f M/s) | speedup=%.4fx | rIQR=%.2f%% | gate=%s\n",
           tag, r,
           med_a / calls_per_run, calls_per_run / (med_a * 1e-3),
           med_b / calls_per_run, calls_per_run / (med_b * 1e-3),
           med_r, riqr, (riqr <= 5.0) ? "PASS" : "WARN");
    printf("PAIR_RATIOS_%s =", tag);
    for (i = 0u; i < r; ++i) printf(" %.5f", ratios[i]);
    printf("\n");
}

static void run_layer2_abba(void) {
    /* L1D-resident 2048-angle table (4 KiB u16 + 16 KiB f64 = 20 KiB) x 1024 passes = 2,097,152 calls */
    const size_t RING = 2048u;
    const size_t PASSES = 1024u;
    const double CALLS = (double)(RING * PASSES);
    const size_t R = 15u;
    uint16_t *ang = (uint16_t *)malloc(RING * sizeof(uint16_t));
    double   *rad = (double *)malloc(RING * sizeof(double));
    uint64_t rng = 0x14D4EB2F165667C5ULL;
    size_t i, j, p;
    double ta[15], tb[15];

    if (!ang || !rad) exit(2);
    for (i = 0u; i < RING; ++i) {
        ang[i] = (uint16_t)(xs64_next(&rng) & 0xFFFFu);
        rad[i] = TWO_PI_D * ((double)ang[i] / 65536.0);
    }

    /* Warmup */
    for (p = 0u; p < 3u; ++p) {
        int64_t acc = 0;
        for (j = 0u; j < PASSES; ++j) {
            for (i = 0u; i < RING; ++i) acc += poly7_sin_q15(ang[i]);
        }
        g_sink ^= acc;
    }

    /* 1) FP64 libm sin+cos vs CORDIC-16 sincos */
    for (p = 0u; p < R; ++p) {
        double t0, t1, t2, t3, t4;
        int64_t acc = 0;
        t0 = now_ns();
        for (j = 0u; j < PASSES; ++j)
            for (i = 0u; i < RING; ++i) acc += (int64_t)(sin(rad[i]) * Q15_SCALE_D) + (int64_t)(cos(rad[i]) * Q15_SCALE_D);
        t1 = now_ns();
        for (j = 0u; j < PASSES; ++j)
            for (i = 0u; i < RING; ++i) { int16_t s, c; cordic16_sincos_q15(ang[i], &s, &c); acc += (int64_t)s + (int64_t)c; }
        t2 = now_ns();
        for (j = 0u; j < PASSES; ++j)
            for (i = 0u; i < RING; ++i) { int16_t s, c; cordic16_sincos_q15(ang[i], &s, &c); acc += (int64_t)s + (int64_t)c; }
        t3 = now_ns();
        for (j = 0u; j < PASSES; ++j)
            for (i = 0u; i < RING; ++i) acc += (int64_t)(sin(rad[i]) * Q15_SCALE_D) + (int64_t)(cos(rad[i]) * Q15_SCALE_D);
        t4 = now_ns();
        g_sink ^= acc;
        ta[p] = 0.5 * ((t1 - t0) + (t4 - t3));
        tb[p] = 0.5 * ((t2 - t1) + (t3 - t2));
    }
    report_abba("LIBM_VS_CORDIC16_SINCOS", ta, tb, R, CALLS);

    /* 2) FP64 libm sin+cos vs Poly-5 sincos */
    for (p = 0u; p < R; ++p) {
        double t0, t1, t2, t3, t4;
        int64_t acc = 0;
        t0 = now_ns();
        for (j = 0u; j < PASSES; ++j)
            for (i = 0u; i < RING; ++i) acc += (int64_t)(sin(rad[i]) * Q15_SCALE_D) + (int64_t)(cos(rad[i]) * Q15_SCALE_D);
        t1 = now_ns();
        for (j = 0u; j < PASSES; ++j)
            for (i = 0u; i < RING; ++i) { int16_t s, c; poly5_sincos_q15(ang[i], &s, &c); acc += (int64_t)s + (int64_t)c; }
        t2 = now_ns();
        for (j = 0u; j < PASSES; ++j)
            for (i = 0u; i < RING; ++i) { int16_t s, c; poly5_sincos_q15(ang[i], &s, &c); acc += (int64_t)s + (int64_t)c; }
        t3 = now_ns();
        for (j = 0u; j < PASSES; ++j)
            for (i = 0u; i < RING; ++i) acc += (int64_t)(sin(rad[i]) * Q15_SCALE_D) + (int64_t)(cos(rad[i]) * Q15_SCALE_D);
        t4 = now_ns();
        g_sink ^= acc;
        ta[p] = 0.5 * ((t1 - t0) + (t4 - t3));
        tb[p] = 0.5 * ((t2 - t1) + (t3 - t2));
    }
    report_abba("LIBM_VS_POLY5_SINCOS", ta, tb, R, CALLS);

    /* 3) FP64 libm sin+cos vs Poly-7 sincos (<= 1 ULP, 0 B ROM) */
    for (p = 0u; p < R; ++p) {
        double t0, t1, t2, t3, t4;
        int64_t acc = 0;
        t0 = now_ns();
        for (j = 0u; j < PASSES; ++j)
            for (i = 0u; i < RING; ++i) acc += (int64_t)(sin(rad[i]) * Q15_SCALE_D) + (int64_t)(cos(rad[i]) * Q15_SCALE_D);
        t1 = now_ns();
        for (j = 0u; j < PASSES; ++j)
            for (i = 0u; i < RING; ++i) { int16_t s, c; poly7_sincos_q15(ang[i], &s, &c); acc += (int64_t)s + (int64_t)c; }
        t2 = now_ns();
        for (j = 0u; j < PASSES; ++j)
            for (i = 0u; i < RING; ++i) { int16_t s, c; poly7_sincos_q15(ang[i], &s, &c); acc += (int64_t)s + (int64_t)c; }
        t3 = now_ns();
        for (j = 0u; j < PASSES; ++j)
            for (i = 0u; i < RING; ++i) acc += (int64_t)(sin(rad[i]) * Q15_SCALE_D) + (int64_t)(cos(rad[i]) * Q15_SCALE_D);
        t4 = now_ns();
        g_sink ^= acc;
        ta[p] = 0.5 * ((t1 - t0) + (t4 - t3));
        tb[p] = 0.5 * ((t2 - t1) + (t3 - t2));
    }
    report_abba("LIBM_VS_POLY7_SINCOS", ta, tb, R, CALLS);

    /* 4) FP64 libm sin+cos vs Q15-LUT sincos (<= 1 ULP, 514 B ROM) */
    for (p = 0u; p < R; ++p) {
        double t0, t1, t2, t3, t4;
        int64_t acc = 0;
        t0 = now_ns();
        for (j = 0u; j < PASSES; ++j)
            for (i = 0u; i < RING; ++i) acc += (int64_t)(sin(rad[i]) * Q15_SCALE_D) + (int64_t)(cos(rad[i]) * Q15_SCALE_D);
        t1 = now_ns();
        for (j = 0u; j < PASSES; ++j)
            for (i = 0u; i < RING; ++i) { int16_t s, c; lut_sincos_q15(ang[i], &s, &c); acc += (int64_t)s + (int64_t)c; }
        t2 = now_ns();
        for (j = 0u; j < PASSES; ++j)
            for (i = 0u; i < RING; ++i) { int16_t s, c; lut_sincos_q15(ang[i], &s, &c); acc += (int64_t)s + (int64_t)c; }
        t3 = now_ns();
        for (j = 0u; j < PASSES; ++j)
            for (i = 0u; i < RING; ++i) acc += (int64_t)(sin(rad[i]) * Q15_SCALE_D) + (int64_t)(cos(rad[i]) * Q15_SCALE_D);
        t4 = now_ns();
        g_sink ^= acc;
        ta[p] = 0.5 * ((t1 - t0) + (t4 - t3));
        tb[p] = 0.5 * ((t2 - t1) + (t3 - t2));
    }
    report_abba("LIBM_VS_Q15LUT_SINCOS", ta, tb, R, CALLS);

    /* 5) Direct head-to-head: CORDIC-16 vs Poly-7 sincos */
    for (p = 0u; p < R; ++p) {
        double t0, t1, t2, t3, t4;
        int64_t acc = 0;
        t0 = now_ns();
        for (j = 0u; j < PASSES; ++j)
            for (i = 0u; i < RING; ++i) { int16_t s, c; cordic16_sincos_q15(ang[i], &s, &c); acc += (int64_t)s + (int64_t)c; }
        t1 = now_ns();
        for (j = 0u; j < PASSES; ++j)
            for (i = 0u; i < RING; ++i) { int16_t s, c; poly7_sincos_q15(ang[i], &s, &c); acc += (int64_t)s + (int64_t)c; }
        t2 = now_ns();
        for (j = 0u; j < PASSES; ++j)
            for (i = 0u; i < RING; ++i) { int16_t s, c; poly7_sincos_q15(ang[i], &s, &c); acc += (int64_t)s + (int64_t)c; }
        t3 = now_ns();
        for (j = 0u; j < PASSES; ++j)
            for (i = 0u; i < RING; ++i) { int16_t s, c; cordic16_sincos_q15(ang[i], &s, &c); acc += (int64_t)s + (int64_t)c; }
        t4 = now_ns();
        g_sink ^= acc;
        ta[p] = 0.5 * ((t1 - t0) + (t4 - t3));
        tb[p] = 0.5 * ((t2 - t1) + (t3 - t2));
    }
    report_abba("CORDIC16_VS_POLY7", ta, tb, R, CALLS);

    /* 6) Direct head-to-head: Poly-7 (0 B ROM) vs Q15-LUT (514 B ROM) */
    for (p = 0u; p < R; ++p) {
        double t0, t1, t2, t3, t4;
        int64_t acc = 0;
        t0 = now_ns();
        for (j = 0u; j < PASSES; ++j)
            for (i = 0u; i < RING; ++i) { int16_t s, c; poly7_sincos_q15(ang[i], &s, &c); acc += (int64_t)s + (int64_t)c; }
        t1 = now_ns();
        for (j = 0u; j < PASSES; ++j)
            for (i = 0u; i < RING; ++i) { int16_t s, c; lut_sincos_q15(ang[i], &s, &c); acc += (int64_t)s + (int64_t)c; }
        t2 = now_ns();
        for (j = 0u; j < PASSES; ++j)
            for (i = 0u; i < RING; ++i) { int16_t s, c; lut_sincos_q15(ang[i], &s, &c); acc += (int64_t)s + (int64_t)c; }
        t3 = now_ns();
        for (j = 0u; j < PASSES; ++j)
            for (i = 0u; i < RING; ++i) { int16_t s, c; poly7_sincos_q15(ang[i], &s, &c); acc += (int64_t)s + (int64_t)c; }
        t4 = now_ns();
        g_sink ^= acc;
        ta[p] = 0.5 * ((t1 - t0) + (t4 - t3));
        tb[p] = 0.5 * ((t2 - t1) + (t3 - t2));
    }
    report_abba("POLY7_VS_Q15LUT", ta, tb, R, CALLS);

    free(ang);
    free(rad);
}

int main(void) {
    int pinned = pin_core2();
    int fail = 0;

    printf("=== ZND-14 cordic-poly-q15-nofpu-c17 (v1.0.0) ===\n");
    printf("AFFINITY | core2_pinned=%d\n", pinned);

    fail |= run_exhaustive_audit();
    run_layer2_abba();

    printf("SINK | 0x%016llx\n", (unsigned long long)(uint64_t)g_sink);
    printf("OVERALL_STATUS | %s\n", fail == 0 ? "PASS" : "FAIL");
    return fail;
}
