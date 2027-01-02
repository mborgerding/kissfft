/*
 *  Copyright (c) 2003-2010, Mark Borgerding. All rights reserved.
 *  This file is part of KISS FFT - https://github.com/mborgerding/kissfft
 *
 *  SPDX-License-Identifier: BSD-3-Clause
 *  See COPYING file for more information.
 */

/* Regression test covering every radix butterfly (2, 3, 4, 5, generic),
 * direct m == 1 leaf transforms, penultimate-stage inlined leaves,
 * composite sizes with prime leaves (e.g. 28 = 4 * 7), non-unit input
 * strides, in-place execution, and both forward and inverse directions
 * against a direct double-precision DFT reference. */

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "kiss_fft.h"

#ifndef M_PI
# define M_PI 3.14159265358979323846
#endif

static uint32_t next_u32(uint32_t *state)
{
    uint32_t x = *state;
    x ^= x << 13;
    x ^= x >> 17;
    x ^= x << 5;
    *state = x;
    return x;
}

static double lane_to_double(kiss_fft_scalar s)
{
#ifdef USE_SIMD
    float f = 0.0f;
    memcpy(&f, &s, sizeof(f));
    return (double)f;
#else
    return (double)s;
#endif
}

static kiss_fft_scalar double_to_lane(double v)
{
#ifdef USE_SIMD
# ifdef HAVE_LASX
    float f = (float)v;
    return (__m256)(__lasx_xvldrepl_w(&f, 0));
# elif defined(HAVE_LSX)
    float f = (float)v;
    return (__m128)(__lsx_vldrepl_w(&f, 0));
# else
    return _mm_set1_ps((float)v);
# endif
#elif defined(FIXED_POINT)
    return (kiss_fft_scalar)v;
#else
    return (kiss_fft_scalar)v;
#endif
}

static int check_case(int nfft, int inverse, int in_stride, int in_place)
{
    kiss_fft_cfg cfg = kiss_fft_alloc(nfft, inverse, NULL, NULL);
    kiss_fft_cpx *fin, *fout, *work;
    double *ref_r, *ref_i;
    uint32_t rng = 0x51A7F00Du ^ (uint32_t)(nfft * 131 + inverse * 17 + in_stride * 7);
    double sigpow = 0.0, errpow = 0.0;
    double scale = 1.0;
    double min_snr;
    int i, k;
    int ok = 1;

    if (cfg == NULL) {
        fprintf(stderr, "FAIL: kiss_fft_alloc(%d, %d) returned NULL\n", nfft, inverse);
        return 0;
    }

    fin = (kiss_fft_cpx *)KISS_FFT_MALLOC(sizeof(kiss_fft_cpx) * (size_t)nfft * (size_t)in_stride);
    fout = (kiss_fft_cpx *)KISS_FFT_MALLOC(sizeof(kiss_fft_cpx) * (size_t)nfft);
    work = (kiss_fft_cpx *)KISS_FFT_MALLOC(sizeof(kiss_fft_cpx) * (size_t)nfft);
    ref_r = (double *)malloc(sizeof(double) * (size_t)nfft);
    ref_i = (double *)malloc(sizeof(double) * (size_t)nfft);
    if (!fin || !fout || !work || !ref_r || !ref_i) {
        fprintf(stderr, "FAIL: out of memory for nfft=%d\n", nfft);
        exit(1);
    }

    for (i = 0; i < nfft * in_stride; ++i) {
        int32_t a = (int32_t)(next_u32(&rng) >> 8) - (1 << 23);
        int32_t b = (int32_t)(next_u32(&rng) >> 8) - (1 << 23);
#if defined(FIXED_POINT) && FIXED_POINT == 16
        double vr = (double)(a >> 10);
        double vi = (double)(b >> 10);
#elif defined(FIXED_POINT) && FIXED_POINT == 32
        double vr = (double)a * 64.0;
        double vi = (double)b * 64.0;
#else
        double vr = (double)a / (double)(1 << 23);
        double vi = (double)b / (double)(1 << 23);
#endif
        fin[i].r = double_to_lane(vr);
        fin[i].i = double_to_lane(vi);
    }

    if (in_place) {
        for (i = 0; i < nfft; ++i)
            work[i] = fin[i];
        kiss_fft(cfg, work, work);
        memcpy(fout, work, sizeof(kiss_fft_cpx) * (size_t)nfft);
    } else if (in_stride == 1) {
        kiss_fft(cfg, fin, fout);
    } else {
        kiss_fft_stride(cfg, fin, fout, in_stride);
    }

#ifdef FIXED_POINT
    scale = (double)nfft;
#endif

    for (k = 0; k < nfft; ++k) {
        double sr = 0.0, si = 0.0;
        double base_ang = (inverse ? 2.0 : -2.0) * M_PI * (double)k / (double)nfft;
        for (i = 0; i < nfft; ++i) {
            int idx = in_place ? i : i * in_stride;
            double xr = lane_to_double(fin[idx].r);
            double xi = lane_to_double(fin[idx].i);
            double ang = base_ang * (double)i;
            double c = cos(ang);
            double s = sin(ang);
            sr += xr * c - xi * s;
            si += xr * s + xi * c;
        }
        ref_r[k] = sr / scale;
        ref_i[k] = si / scale;
    }

    for (k = 0; k < nfft; ++k) {
        double gr = lane_to_double(fout[k].r);
        double gi = lane_to_double(fout[k].i);
        double dr = gr - ref_r[k];
        double di = gi - ref_i[k];
        sigpow += ref_r[k] * ref_r[k] + ref_i[k] * ref_i[k];
        errpow += dr * dr + di * di;
    }

#if defined(FIXED_POINT) && FIXED_POINT == 16
    min_snr = (nfft > 256) ? 20.0 : 30.0;
#elif defined(FIXED_POINT) && FIXED_POINT == 32
    min_snr = 80.0;
#elif defined(USE_SIMD)
    min_snr = 100.0;
#else
    min_snr = (sizeof(kiss_fft_scalar) >= 8) ? 200.0 : 100.0;
#endif

    {
        double snr = 10.0 * log10((sigpow + 1e-30) / (errpow + 1e-30));
        if (snr < min_snr) {
            fprintf(stderr, "FAIL: nfft=%d inv=%d stride=%d inplace=%d snr=%.2fdB < %.1fdB\n",
                    nfft, inverse, in_stride, in_place, snr, min_snr);
            ok = 0;
        }
    }

    free(ref_r);
    free(ref_i);
    KISS_FFT_FREE(work);
    KISS_FFT_FREE(fout);
    KISS_FFT_FREE(fin);
    kiss_fft_free(cfg);
    return ok;
}

int main(void)
{
    static const int sizes[] = {
        1, 2, 3, 4, 5,
        6, 7, 8, 9, 10, 12, 14, 15, 16, 20, 25, 28, 30, 35,
        48, 60, 64, 120, 127, 180, 256, 360, 512
    };
    size_t i;
    int failures = 0;

    for (i = 0; i < sizeof(sizes) / sizeof(sizes[0]); ++i) {
        int n = sizes[i];
        if (!check_case(n, 0, 1, 0)) ++failures;
        if (!check_case(n, 1, 1, 0)) ++failures;
        if (n <= 64) {
            if (!check_case(n, 0, 3, 0)) ++failures;
            if (!check_case(n, 1, 7, 0)) ++failures;
            if (!check_case(n, 0, 1, 1)) ++failures;
        }
    }

    printf("test_butterfly_leaf: %s\n", failures ? "FAIL" : "PASS");
    return failures ? 1 : 0;
}
