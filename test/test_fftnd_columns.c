/*
 *  Copyright (c) 2003-2010, Mark Borgerding. All rights reserved.
 *  This file is part of KISS FFT - https://github.com/mborgerding/kissfft
 *
 *  SPDX-License-Identifier: BSD-3-Clause
 *  See COPYING file for more information.
 */

/* kiss_fftnd must give the same bits as one kiss_fft_stride call per column.
 * Large transforms gather several columns at a time, small ones do not, and the
 * last columns of a dimension can be left over, so the shapes cover all three.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "kiss_fftnd.h"

static int failures = 0;

/* the textbook loop: fft every column of each dimension, transposing on the way */
static int reference(const int *dims, int ndims, int inverse, int n, kiss_fft_cpx *data, kiss_fft_cpx *tmp)
{
    int k, i;
    for (k = 0; k < ndims; ++k) {
        int stride = n / dims[k];
        kiss_fft_cfg cfg = kiss_fft_alloc(dims[k], inverse, NULL, NULL);
        if (cfg == NULL)
            return 0;
        for (i = 0; i < stride; ++i)
            kiss_fft_stride(cfg, data + i, tmp + i * dims[k], stride);
        kiss_fft_free(cfg);
        memcpy(data, tmp, sizeof(*data) * n);
    }
    return 1;
}

static void check(const int *dims, int ndims, int inverse)
{
    int i, n = 1;
    size_t nbytes;
    unsigned rnd = 1;
    kiss_fft_cpx *in, *out, *want, *tmp;
    kiss_fftnd_cfg cfg = kiss_fftnd_alloc(dims, ndims, inverse, NULL, NULL);

    for (i = 0; i < ndims; ++i)
        n *= dims[i];
    nbytes = sizeof(kiss_fft_cpx) * n;
    in = (kiss_fft_cpx *)KISS_FFT_MALLOC(nbytes);
    out = (kiss_fft_cpx *)KISS_FFT_MALLOC(nbytes);
    want = (kiss_fft_cpx *)KISS_FFT_MALLOC(nbytes);
    tmp = (kiss_fft_cpx *)KISS_FFT_MALLOC(nbytes);
    if (!cfg || !in || !out || !want || !tmp) {
        printf("FAIL: out of memory\n");
        ++failures;
    } else {
#ifdef USE_SIMD
        float *p = (float *)in; /* the elements of the vectors */
#else
        kiss_fft_scalar *p = (kiss_fft_scalar *)in;
#endif
        for (i = 0; i < (int)(nbytes / sizeof(*p)); ++i) {
            rnd = rnd * 1103515245u + 12345u;
#ifdef FIXED_POINT
            p[i] = (kiss_fft_scalar)(rnd >> 16);
#else
            p[i] = (float)(rnd >> 16) / 65536 - .5f;
#endif
        }
        memcpy(want, in, nbytes);
        if (!reference(dims, ndims, inverse, n, want, tmp)) {
            printf("FAIL: out of memory\n");
            ++failures;
        }
        kiss_fftnd(cfg, in, out);
        if (memcmp(out, want, nbytes) != 0) {
            printf("FAIL: output differs, dims[0]=%d ndims=%d inverse=%d\n", dims[0], ndims, inverse);
            ++failures;
        }
        kiss_fftnd(cfg, in, in);
        if (memcmp(in, want, nbytes) != 0) {
            printf("FAIL: in-place output differs, dims[0]=%d ndims=%d inverse=%d\n", dims[0], ndims, inverse);
            ++failures;
        }
    }
    kiss_fft_free(cfg);
    KISS_FFT_FREE(in);
    KISS_FFT_FREE(out);
    KISS_FFT_FREE(want);
    KISS_FFT_FREE(tmp);
}

int main(void)
{
    static const int small[] = {12, 10, 9};
    static const int large2[] = {1024, 600};
    static const int large3[] = {91, 81, 75}; /* no dimension leaves a multiple of 4 columns */
    static const int narrow[] = {3, 200000}; /* the longest dimension has only 3 columns */
    int inverse;

    for (inverse = 0; inverse < 2; ++inverse) {
        check(small, 3, inverse);
        check(large2, 2, inverse);
        check(large3, 3, inverse);
        check(narrow, 2, inverse);
    }
    printf("%s\n", failures ? "FAIL" : "PASS");
    return failures ? 1 : 0;
}
