/*
 *  Copyright (c) 2003-2010, Mark Borgerding. All rights reserved.
 *  This file is part of KISS FFT - https://github.com/mborgerding/kissfft
 *
 *  SPDX-License-Identifier: BSD-3-Clause
 *  See COPYING file for more information.
 */

/* Regression tests for the filter arguments of tools/kiss_fastfir.c:
 *  1. kiss_fastfir_alloc must refuse an nfft that is shorter than the impulse
 *     response (it wrote before the start of its buffer), an nfft that the real
 *     FFT does not support (it used uninitialized sizes), and an empty response
 *  2. direct filtering with a single tap must not write past its history buffer
 *
 * The tool is compiled into this test, in its real (REAL_FASTFIR) variant.
 */
#define REAL_FASTFIR
#define FAST_FILT_UTIL
#define main fastconvr_main
/* keep the warnings of the tool out of this test */
#if defined(__GNUC__) || defined(__clang__)
# pragma GCC diagnostic push
# pragma GCC diagnostic ignored "-Wsign-compare"
# pragma GCC diagnostic ignored "-Wmissing-prototypes"
# pragma GCC diagnostic ignored "-Wstrict-prototypes"
#endif
#include "../tools/kiss_fastfir.c"
#if defined(__GNUC__) || defined(__clang__)
# pragma GCC diagnostic pop
#endif
#undef main

static int failures = 0;

static void check_alloc(const char *what, size_t ntaps, size_t nfft, int want_ok)
{
    kiss_fastfir_cfg cfg;
    kffsamp_t *h = (kffsamp_t *)calloc(ntaps + 1, sizeof(kffsamp_t));

    if (h == NULL) {
        printf("FAIL: out of memory\n");
        ++failures;
        return;
    }
    printf("%s: %lu taps, nfft %lu\n", what, (unsigned long)ntaps, (unsigned long)nfft);
    fflush(stdout); /* an unfixed kiss_fastfir_alloc may crash */
    cfg = kiss_fastfir_alloc(h, ntaps, &nfft, NULL, NULL);
    if ((cfg != NULL) != want_ok) {
        printf("FAIL: kiss_fastfir_alloc %s these arguments\n", cfg ? "accepted" : "refused");
        ++failures;
    }
    free(cfg);
    free(h);
}

static void test_alloc_arguments(void)
{
    check_alloc("default nfft", 100, 0, 1);
    check_alloc("nfft == taps", 100, 100, 1);
    check_alloc("odd nfft", 100, 255, 0);
    check_alloc("no taps", 0, 256, 0);
    check_alloc("nfft == taps - 2", 100, 98, 0);
    check_alloc("negative nfft", 100, (size_t)-6, 0);

    if ((size_t)-1 > UINT_MAX) { /* only ask for the size: accepting this one would need 16 GB */
        kffsamp_t h[2];
        size_t nfft = (size_t)UINT_MAX + 257; /* 256 when converted to int */
        size_t len = 0;
        memset(h, 0, sizeof(h));
        (void)kiss_fastfir_alloc(h, 2, &nfft, NULL, &len);
        if (len != 0) {
            printf("FAIL: kiss_fastfir_alloc accepted an nfft above INT_MAX\n");
            ++failures;
        }
    }
}

/* more samples than the 4096 that direct_file_filter reads at once */
#define NSAMP 10000

static void test_direct_single_tap(void)
{
    static kffsamp_t x[NSAMP], y[NSAMP + 1];
    kffsamp_t tap;
    FILE *fin = tmpfile(), *fout = tmpfile();
    size_t n;
#ifndef USE_SIMD
    int i;
#endif

    printf("direct filter: 1 tap\n");
    fflush(stdout);
    memset(&tap, 0, sizeof(tap));
#ifndef USE_SIMD
    tap = 2;
    for (i = 0; i < NSAMP; ++i)
        x[i] = (kffsamp_t)(i % 100 - 50);
#endif
    if (fin == NULL || fout == NULL || fwrite(x, sizeof(x[0]), NSAMP, fin) != NSAMP) {
        printf("FAIL: could not create temporary files\n");
        ++failures;
        return;
    }
    rewind(fin);
    direct_file_filter(fin, fout, &tap, 1);
    rewind(fout);
    n = fread(y, sizeof(y[0]), NSAMP + 1, fout);
    if (n != NSAMP) {
        printf("FAIL: %lu output samples, expected %d\n", (unsigned long)n, NSAMP);
        ++failures;
    }
#ifndef USE_SIMD
    for (i = 0; i < NSAMP; ++i) {
        if (y[i] != (kffsamp_t)(2 * x[i])) {
            printf("FAIL: wrong output at sample %d\n", i);
            ++failures;
            break;
        }
    }
#endif
    fclose(fin);
    fclose(fout);
}

int main(void)
{
    test_direct_single_tap();
    test_alloc_arguments();
    printf("%s\n", failures ? "FAIL" : "PASS");
    return failures ? 1 : 0;
}
