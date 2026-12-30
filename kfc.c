/*
 *  Copyright (c) 2003-2004, Mark Borgerding. All rights reserved.
 *  This file is part of KISS FFT - https://github.com/mborgerding/kissfft
 *
 *  SPDX-License-Identifier: BSD-3-Clause
 *  See COPYING file for more information.
 */

#include "kfc.h"
#include "_kiss_fft_guts.h"
#if defined(__STDC_VERSION__) && __STDC_VERSION__ >= 201112L && !defined(__STDC_NO_ATOMICS__)
#include <stdatomic.h>
#endif

typedef struct cached_fft *kfc_cfg;

struct cached_fft
{
    kfc_cfg next;
    /* Keep the variable-length plan last. Its type supplies the alignment. */
    struct kiss_fft_state cfg;
};

static kfc_cfg cache_root;
#if defined(ATOMIC_POINTER_LOCK_FREE) && ATOMIC_POINTER_LOCK_FREE == 2
/* Only the hint may change on hits. Cache misses and cleanup still need
 * external synchronization, as before. */
static _Atomic(kfc_cfg) last;
#define KFC_LAST() atomic_load_explicit(&last, memory_order_relaxed)
#define KFC_SET_LAST(p) atomic_store_explicit(&last, (p), memory_order_relaxed)
#else
#define KFC_LAST() NULL
#define KFC_SET_LAST(p) ((void)0)
#endif

static void kfc_transform(int nfft, const kiss_fft_cpx *fin, kiss_fft_cpx *fout, int inverse)
{
    size_t len = 0;
    kfc_cfg cur = KFC_LAST();

    if (cur && cur->cfg.nfft == nfft && cur->cfg.inverse == inverse)
        goto transform;

    for (cur = cache_root; cur; cur = cur->next) {
        if (cur->cfg.nfft == nfft && cur->cfg.inverse == inverse)
            break;
    }

    if (cur == NULL) {
        kfc_cfg *link;
        kiss_fft_alloc(nfft, inverse, NULL, &len);
        if (len == 0)
            return;
        cur = (kfc_cfg)KISS_FFT_MALLOC(sizeof(*cur) - sizeof(cur->cfg) + len);
        if (cur == NULL)
            return;
        kiss_fft_alloc(nfft, inverse, &cur->cfg, &len);

        /* Keep the oldest and newest plans close even without a hint. */
        link = cache_root ? &cache_root->next : &cache_root;
        cur->next = *link;
        *link = cur;
    }

    /* Do not evict the hint for the list head. With just two plans,
     * alternating directions then needs no stores after warmup. */
    if (cur != cache_root)
        KFC_SET_LAST(cur);
transform:
    kiss_fft(&cur->cfg, fin, fout);
}

void kfc_cleanup(void)
{
    kfc_cfg cur = cache_root;
    kfc_cfg next;
    KFC_SET_LAST(NULL);
    while (cur) {
        next = cur->next;
        KISS_FFT_FREE(cur);
        cur = next;
    }
    cache_root = NULL;
}
void kfc_fft(int nfft, const kiss_fft_cpx * fin,kiss_fft_cpx * fout)
{
    kfc_transform(nfft, fin, fout, 0);
}

void kfc_ifft(int nfft, const kiss_fft_cpx * fin,kiss_fft_cpx * fout)
{
    kfc_transform(nfft, fin, fout, 1);
}

#ifdef KFC_TEST
static void check(int nc)
{
    int ncached = 0;
    kfc_cfg cur;
    for (cur = cache_root; cur; cur = cur->next)
        ++ncached;
    if (ncached != nc) {
        fprintf(stderr,"ncached should be %d,but it is %d\n",nc,ncached);
        exit(1);
    }
}

int main(void)
{
    kiss_fft_cpx buf1[1024],buf2[1024];
    memset(buf1,0,sizeof(buf1));
    check(0);
    kfc_fft(512,buf1,buf2);
    check(1);
    kfc_fft(512,buf1,buf2);
    check(1);
    kfc_ifft(512,buf1,buf2);
    check(2);
    kfc_fft(256,buf1,buf2);
    check(3);
    kfc_fft(512,buf1,buf2);
    kfc_ifft(512,buf1,buf2);
    check(3);
    kfc_cleanup();
    check(0);
    kfc_ifft(512,buf1,buf2);
    check(1);
    kfc_cleanup();
    check(0);
    kfc_fft(0,buf1,buf2);
    check(0);
    return 0;
}
#endif
