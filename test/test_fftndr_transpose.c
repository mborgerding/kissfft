/*
 *  Copyright (c) 2003-2010, Mark Borgerding. All rights reserved.
 *  This file is part of KISS FFT - https://github.com/mborgerding/kissfft
 *
 *  SPDX-License-Identifier: BSD-3-Clause
 *  See COPYING file for more information.
 */

/* Regression test for cache-tiled transposition and strip gathering in
 * kiss_fftndr / kiss_fftndri: compares outputs bit-for-bit against a direct
 * reference built from kiss_fftr / kiss_fftri and kiss_fftnd across:
 *  - 1D (dimOther == 1), 2D, and 3D transforms
 *  - sizes below, at, and above the tiling threshold (16384 complex bins)
 *  - non-multiple-of-tile dimensions (partial tiles and strip tails)
 *  - out-of-place, in-place, and caller-supplied aligned buffer paths
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "kiss_fftnd.h"
#include "kiss_fftndr.h"
#include "kiss_fftr.h"

static int failures = 0;

static kiss_fft_scalar make_scalar(int v)
{
#ifdef USE_SIMD
#ifdef HAVE_LASX
    float f = (float)v;
    return (__m256)(__lasx_xvldrepl_w(&f, 0));
#elif defined(HAVE_LSX)
    float f = (float)v;
    return (__m128)(__lsx_vldrepl_w(&f, 0));
#else
    return _mm_set1_ps((float)v);
#endif
#elif defined(FIXED_POINT)
    return (kiss_fft_scalar)v;
#else
    return (kiss_fft_scalar)((double)v * 0.01);
#endif
}

static uint32_t next_rng(uint32_t *state)
{
    *state = (*state) * 1664525u + 1013904223u;
    return *state;
}

static kiss_fft_scalar rand_val(uint32_t *state)
{
    int v = (int)((next_rng(state) >> 16) % 251u) - 125;
    return make_scalar(v);
}

static void ref_fftndr(const int *dims, int ndims, const kiss_fft_scalar *timedata, kiss_fft_cpx *freqdata)
{
    size_t dimReal = (size_t)dims[ndims - 1];
    size_t nrbins = dimReal / 2 + 1;
    size_t dimOther = 1;
    size_t k1, k2;
    int d;
    kiss_fftr_cfg cfg_r;
    kiss_fftnd_cfg cfg_nd;
    kiss_fft_cpx *tmp1;
    kiss_fft_cpx *tmp2;

    for (d = 0; d < ndims - 1; ++d)
        dimOther *= (size_t)dims[d];

    cfg_r = kiss_fftr_alloc((int)dimReal, 0, NULL, NULL);
    cfg_nd = kiss_fftnd_alloc(dims, ndims - 1, 0, NULL, NULL);
    tmp1 = (kiss_fft_cpx *)KISS_FFT_MALLOC((dimOther > nrbins ? dimOther : nrbins) * sizeof(kiss_fft_cpx));
    tmp2 = (kiss_fft_cpx *)KISS_FFT_MALLOC(dimOther * nrbins * sizeof(kiss_fft_cpx));

    for (k1 = 0; k1 < dimOther; ++k1) {
        kiss_fftr(cfg_r, timedata + k1 * dimReal, tmp1);
        for (k2 = 0; k2 < nrbins; ++k2)
            tmp2[k2 * dimOther + k1] = tmp1[k2];
    }
    for (k2 = 0; k2 < nrbins; ++k2) {
        kiss_fftnd(cfg_nd, tmp2 + k2 * dimOther, tmp1);
        for (k1 = 0; k1 < dimOther; ++k1)
            freqdata[k1 * nrbins + k2] = tmp1[k1];
    }

    KISS_FFT_FREE(tmp1);
    KISS_FFT_FREE(tmp2);
    kiss_fftr_free(cfg_r);
    kiss_fft_free(cfg_nd);
}

static void ref_fftndri(const int *dims, int ndims, const kiss_fft_cpx *freqdata, kiss_fft_scalar *timedata)
{
    size_t dimReal = (size_t)dims[ndims - 1];
    size_t nrbins = dimReal / 2 + 1;
    size_t dimOther = 1;
    size_t k1, k2;
    int d;
    kiss_fftr_cfg cfg_r;
    kiss_fftnd_cfg cfg_nd;
    kiss_fft_cpx *tmp1;
    kiss_fft_cpx *tmp2;

    for (d = 0; d < ndims - 1; ++d)
        dimOther *= (size_t)dims[d];

    cfg_r = kiss_fftr_alloc((int)dimReal, 1, NULL, NULL);
    cfg_nd = kiss_fftnd_alloc(dims, ndims - 1, 1, NULL, NULL);
    tmp1 = (kiss_fft_cpx *)KISS_FFT_MALLOC((dimOther > nrbins ? dimOther : nrbins) * sizeof(kiss_fft_cpx));
    tmp2 = (kiss_fft_cpx *)KISS_FFT_MALLOC(dimOther * nrbins * sizeof(kiss_fft_cpx));

    for (k2 = 0; k2 < nrbins; ++k2) {
        for (k1 = 0; k1 < dimOther; ++k1)
            tmp1[k1] = freqdata[k1 * nrbins + k2];
        kiss_fftnd(cfg_nd, tmp1, tmp2 + k2 * dimOther);
    }
    for (k1 = 0; k1 < dimOther; ++k1) {
        for (k2 = 0; k2 < nrbins; ++k2)
            tmp1[k2] = tmp2[k2 * dimOther + k1];
        kiss_fftri(cfg_r, tmp1, timedata + k1 * dimReal);
    }

    KISS_FFT_FREE(tmp1);
    KISS_FFT_FREE(tmp2);
    kiss_fftr_free(cfg_r);
    kiss_fft_free(cfg_nd);
}

static void check_shape(const int *dims, int ndims, int use_caller_buf, uint32_t seed)
{
    size_t dimReal = (size_t)dims[ndims - 1];
    size_t nrbins = dimReal / 2 + 1;
    size_t dimOther = 1;
    size_t i, nreal, ncpx;
    int d;
    kiss_fft_scalar *in_real;
    kiss_fft_scalar *got_inv;
    kiss_fft_scalar *ref_inv;
    kiss_fft_cpx *got_fwd;
    kiss_fft_cpx *got_ip;
    kiss_fft_cpx *ref_fwd;
    kiss_fftndr_cfg fwd;
    kiss_fftndr_cfg inv;
    void *fwd_buf = NULL;
    void *inv_buf = NULL;

    for (d = 0; d < ndims - 1; ++d)
        dimOther *= (size_t)dims[d];

    nreal = dimOther * dimReal;
    ncpx = dimOther * nrbins;

    in_real = (kiss_fft_scalar *)KISS_FFT_MALLOC(nreal * sizeof(kiss_fft_scalar));
    got_inv = (kiss_fft_scalar *)KISS_FFT_MALLOC(nreal * sizeof(kiss_fft_scalar));
    ref_inv = (kiss_fft_scalar *)KISS_FFT_MALLOC(nreal * sizeof(kiss_fft_scalar));
    got_fwd = (kiss_fft_cpx *)KISS_FFT_MALLOC(ncpx * sizeof(kiss_fft_cpx));
    got_ip = (kiss_fft_cpx *)KISS_FFT_MALLOC(ncpx * sizeof(kiss_fft_cpx));
    ref_fwd = (kiss_fft_cpx *)KISS_FFT_MALLOC(ncpx * sizeof(kiss_fft_cpx));

    for (i = 0; i < nreal; ++i)
        in_real[i] = rand_val(&seed);

    if (use_caller_buf) {
        size_t flen = 0, ilen = 0;
        (void)kiss_fftndr_alloc(dims, ndims, 0, NULL, &flen);
        (void)kiss_fftndr_alloc(dims, ndims, 1, NULL, &ilen);
        fwd_buf = KISS_FFT_MALLOC(flen);
        inv_buf = KISS_FFT_MALLOC(ilen);
        fwd = kiss_fftndr_alloc(dims, ndims, 0, fwd_buf, &flen);
        inv = kiss_fftndr_alloc(dims, ndims, 1, inv_buf, &ilen);
    } else {
        fwd = kiss_fftndr_alloc(dims, ndims, 0, NULL, NULL);
        inv = kiss_fftndr_alloc(dims, ndims, 1, NULL, NULL);
    }

    if (!fwd || !inv) {
        printf("FAIL: alloc failed (ndims=%d, dim0=%d, dimReal=%lu)\n",
               ndims, dims[0], (unsigned long)dimReal);
        ++failures;
        goto cleanup;
    }

    kiss_fftndr(fwd, in_real, got_fwd);
    ref_fftndr(dims, ndims, in_real, ref_fwd);
    if (memcmp(got_fwd, ref_fwd, ncpx * sizeof(kiss_fft_cpx)) != 0) {
        printf("FAIL: forward mismatch (ndims=%d, dim0=%d, dimReal=%lu)\n",
               ndims, dims[0], (unsigned long)dimReal);
        ++failures;
    }

    /* In-place forward check */
    memcpy(got_ip, in_real, nreal * sizeof(kiss_fft_scalar));
    kiss_fftndr(fwd, (const kiss_fft_scalar *)got_ip, got_ip);
    if (memcmp(got_ip, ref_fwd, ncpx * sizeof(kiss_fft_cpx)) != 0) {
        printf("FAIL: forward in-place mismatch (ndims=%d, dim0=%d, dimReal=%lu)\n",
               ndims, dims[0], (unsigned long)dimReal);
        ++failures;
    }

    /* Inverse check using forward spectrum (exact complex input) */
    kiss_fftndri(inv, ref_fwd, got_inv);
    ref_fftndri(dims, ndims, ref_fwd, ref_inv);
    if (memcmp(got_inv, ref_inv, nreal * sizeof(kiss_fft_scalar)) != 0) {
        printf("FAIL: inverse mismatch (ndims=%d, dim0=%d, dimReal=%lu)\n",
               ndims, dims[0], (unsigned long)dimReal);
        ++failures;
    }

cleanup:
    if (use_caller_buf) {
        KISS_FFT_FREE(fwd_buf);
        KISS_FFT_FREE(inv_buf);
    } else {
        kiss_fftndr_free(fwd);
        kiss_fftndr_free(inv);
    }
    KISS_FFT_FREE(in_real);
    KISS_FFT_FREE(got_inv);
    KISS_FFT_FREE(ref_inv);
    KISS_FFT_FREE(got_fwd);
    KISS_FFT_FREE(got_ip);
    KISS_FFT_FREE(ref_fwd);
}

int main(void)
{
    static const int d1_16[] = {16};
    static const int d1_256[] = {256};
    static const int d2_16x16[] = {16, 16};
    static const int d2_below[] = {128, 252};    /* 128 * 127 = 16256 < 16384 */
    static const int d2_at[] = {128, 254};       /* 128 * 128 = 16384 == 16384 */
    static const int d2_odd1[] = {129, 258};     /* non-multiple of 8 on both axes */
    static const int d2_odd2[] = {131, 260};     /* remainder 3 rows, remainder 3 cols */
    static const int d2_tall[] = {2000, 18};     /* narrow nrbins=10, tall dimOther=2000 */
    static const int d2_wide[] = {5, 6554};      /* dimOther < 8 (partial strip), wide nrbins */
    static const int d2_256[] = {256, 256};
    static const int d3_small[] = {3, 11, 14};
    static const int d3_odd[] = {17, 19, 102};   /* 323 * 52 = 16796 >= 16384 */
    static const int d3_32[] = {32, 32, 32};     /* 1024 * 17 = 17408 >= 16384 */

    check_shape(d1_16, 1, 0, 101u);
    check_shape(d1_256, 1, 1, 102u);
    check_shape(d2_16x16, 2, 0, 103u);
    check_shape(d2_below, 2, 0, 104u);
    check_shape(d2_at, 2, 0, 105u);
    check_shape(d2_at, 2, 1, 106u);
    check_shape(d2_odd1, 2, 0, 107u);
    check_shape(d2_odd2, 2, 1, 108u);
    check_shape(d2_tall, 2, 0, 109u);
    check_shape(d2_wide, 2, 0, 110u);
    check_shape(d2_256, 2, 0, 111u);
    check_shape(d3_small, 3, 0, 112u);
    check_shape(d3_odd, 3, 0, 113u);
    check_shape(d3_32, 3, 1, 114u);

    printf("%s\n", failures ? "FAIL" : "PASS");
    return failures ? 1 : 0;
}
