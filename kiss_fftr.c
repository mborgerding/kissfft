/*
 *  Copyright (c) 2003-2004, Mark Borgerding. All rights reserved.
 *  This file is part of KISS FFT - https://github.com/mborgerding/kissfft
 *
 *  SPDX-License-Identifier: BSD-3-Clause
 *  See COPYING file for more information.
 */

#include "kiss_fftr.h"
#include "_kiss_fft_guts.h"

struct kiss_fftr_state{
    kiss_fft_cfg substate;
    kiss_fft_cpx * tmpbuf;
    kiss_fft_cpx * super_twiddles;
#ifdef KISS_FFT_HAVE_OPT
    kiss_fft_scalar * super_tw_re;
    kiss_fft_scalar * super_tw_im;
#endif
#ifdef USE_SIMD
    void * pad;
#endif
};

kiss_fftr_cfg kiss_fftr_alloc(int nfft,int inverse_fft,void * mem,size_t * lenmem)
{
	KISS_FFT_ALIGN_CHECK(mem)

    int i;
    kiss_fftr_cfg st = NULL;
    size_t subsize = 0, memneeded;
    size_t off_sub, off_tmp, off_stw;
#ifdef KISS_FFT_HAVE_OPT
    size_t off_stw_re = 0, off_stw_im = 0;
    int use_opt = 0;
#endif

    if (nfft <= 0 || (nfft & 1)) {
        KISS_FFT_ERROR("Real FFT optimization must be even and positive.");
        return NULL;
    }
    nfft >>= 1;

    kiss_fft_alloc (nfft, inverse_fft, NULL, &subsize);
    off_sub = KISS_FFT_PACK_SIZE_UP(sizeof(struct kiss_fftr_state));
    off_tmp = off_sub + KISS_FFT_PACK_SIZE_UP(subsize);
    off_stw = off_tmp + KISS_FFT_PACK_SIZE_UP(sizeof(kiss_fft_cpx) * (size_t)nfft);
    memneeded = off_stw + KISS_FFT_PACK_SIZE_UP(sizeof(kiss_fft_cpx) * (size_t)(nfft / 2));

#ifdef KISS_FFT_HAVE_OPT
    use_opt = (nfft >= 2 && nfft <= KISS_FFT_OPT_MAX);
    if (use_opt) {
        const size_t stw_bytes = KISS_FFT_PACK_SIZE_UP(sizeof(kiss_fft_scalar) * (size_t)(nfft / 2));
        off_stw_re = memneeded;
        off_stw_im = off_stw_re + stw_bytes;
        memneeded = off_stw_im + stw_bytes;
    }
#endif
    memneeded = KISS_FFT_ALIGN_SIZE_UP(memneeded);

    if (lenmem == NULL) {
        st = (kiss_fftr_cfg) KISS_FFT_MALLOC (memneeded);
    } else {
        if (*lenmem >= memneeded)
            st = (kiss_fftr_cfg) mem;
        *lenmem = memneeded;
    }
    if (!st)
        return NULL;

    st->substate = (kiss_fft_cfg)(void *)(((char *) st) + off_sub);
    st->tmpbuf = (kiss_fft_cpx *)(void *)(((char *) st) + off_tmp);
    st->super_twiddles = (kiss_fft_cpx *)(void *)(((char *) st) + off_stw);
#ifdef KISS_FFT_HAVE_OPT
    if (use_opt) {
        st->super_tw_re = (kiss_fft_scalar *)(void *)(((char *) st) + off_stw_re);
        st->super_tw_im = (kiss_fft_scalar *)(void *)(((char *) st) + off_stw_im);
    } else {
        st->super_tw_re = NULL;
        st->super_tw_im = NULL;
    }
#endif
    kiss_fft_alloc(nfft, inverse_fft, st->substate, &subsize);

    for (i = 0; i < nfft/2; ++i) {
        double phase =
            -3.14159265358979323846264338327 * ((double) (i+1) / nfft + .5);
        if (inverse_fft)
            phase *= -1;
        kf_cexp (st->super_twiddles+i,phase);
#ifdef KISS_FFT_HAVE_OPT
        if (use_opt) {
            st->super_tw_re[i] = st->super_twiddles[i].r;
            st->super_tw_im[i] = st->super_twiddles[i].i;
        }
#endif
    }
    return st;
}

#if defined(KISS_FFT_HAVE_OPT) && !defined(_OPENMP)
/* Gather permuted real-pair samples timedata[2*src], timedata[2*src+1] into
 * SoA re/im, fusing stage 0 when m == 1 and p is 4 or 2 (floating-point). */
static inline int kf_opt_gather_real_pairs(
    const struct kiss_fft_state *st,
    const kiss_fft_scalar * KF_RESTRICT timedata,
    kiss_fft_scalar * KF_RESTRICT re,
    kiss_fft_scalar * KF_RESTRICT im)
{
    const int n = st->nfft;
    const int * KF_RESTRICT perm = st->opt_perm;
    int b;

#ifndef FIXED_POINT
    const int p0 = st->stage_p[0];
    const int m0 = st->stage_m[0];

    if (m0 == 1 && p0 == 4) {
        const int q2s = (n >> 2) * 2;
        const int q4s = 2 * q2s;
        const int q6s = 3 * q2s;
        for (b = 0; b < n; b += 4) {
            const kiss_fft_scalar *base = timedata + (ptrdiff_t)perm[b] * 2;
            const kiss_fft_scalar f0r = base[0],       f0i = base[1];
            const kiss_fft_scalar s0r = base[q2s],     s0i = base[q2s + 1];
            const kiss_fft_scalar s1r = base[q4s],     s1i = base[q4s + 1];
            const kiss_fft_scalar s2r = base[q6s],     s2i = base[q6s + 1];
            const kiss_fft_scalar s5r = f0r - s1r,     s5i = f0i - s1i;
            const kiss_fft_scalar fpr = f0r + s1r,     fpi = f0i + s1i;
            const kiss_fft_scalar s3r = s0r + s2r,     s3i = s0i + s2i;
            const kiss_fft_scalar s4r = s0r - s2r,     s4i = s0i - s2i;
            re[b]     = fpr + s3r; im[b]     = fpi + s3i;
            re[b + 2] = fpr - s3r; im[b + 2] = fpi - s3i;
            re[b + 1] = s5r + s4i; im[b + 1] = s5i - s4r;
            re[b + 3] = s5r - s4i; im[b + 3] = s5i + s4r;
        }
        return 1;
    }

    if (m0 == 1 && p0 == 2) {
        const int qs = (n >> 1) * 2;
        for (b = 0; b < n; b += 2) {
            const kiss_fft_scalar *base = timedata + (ptrdiff_t)perm[b] * 2;
            const kiss_fft_scalar f0r = base[0],  f0i = base[1];
            const kiss_fft_scalar tr  = base[qs], ti  = base[qs + 1];
            re[b]     = f0r + tr; im[b]     = f0i + ti;
            re[b + 1] = f0r - tr; im[b + 1] = f0i - ti;
        }
        return 1;
    }
#endif

    for (b = 0; b < n; ++b) {
        const ptrdiff_t idx = (ptrdiff_t)perm[b] * 2;
        re[b] = timedata[idx];
        im[b] = timedata[idx + 1];
    }
    return 0;
}
#endif

void kiss_fftr(kiss_fftr_cfg st,const kiss_fft_scalar *timedata,kiss_fft_cpx *freqdata)
{
    /* input buffer timedata is stored row-wise */
    int k,ncfft;
    kiss_fft_cpx fpnk,fpk,f1k,f2k,tw,tdc;

    if ( st->substate->inverse) {
        KISS_FFT_ERROR("kiss fft usage error: improper alloc");
        return;/* The caller did not call the correct function */
    }

    ncfft = st->substate->nfft;

#if defined(KISS_FFT_HAVE_OPT) && !defined(_OPENMP)
    if (st->substate->opt_perm != NULL && st->super_tw_re != NULL) {
        kiss_fft_scalar re[KISS_FFT_OPT_MAX];
        kiss_fft_scalar im[KISS_FFT_OPT_MAX];
        const kiss_fft_scalar * KF_RESTRICT stw_r = st->super_tw_re;
        const kiss_fft_scalar * KF_RESTRICT stw_i = st->super_tw_im;
        const int half = ncfft >> 1;
        const int pairs = (ncfft - 1) >> 1;
        const int start_stage = kf_opt_gather_real_pairs(st->substate, timedata, re, im);
        kf_opt_run_stages(st->substate, re, im, start_stage);

        {
            const kiss_fft_scalar dc_r = KF_FIXDIV_S(re[0], 2);
            const kiss_fft_scalar dc_i = KF_FIXDIV_S(im[0], 2);
            freqdata[0].r = (kiss_fft_scalar)(dc_r + dc_i);
            freqdata[ncfft].r = (kiss_fft_scalar)(dc_r - dc_i);
            freqdata[0].i = 0;
            freqdata[ncfft].i = 0;
        }

        for (k = 1; k <= pairs; ++k) {
            const int nk = ncfft - k;
            const kiss_fft_scalar fpkr  = KF_FIXDIV_S(re[k], 2);
            const kiss_fft_scalar fpki  = KF_FIXDIV_S(im[k], 2);
            const kiss_fft_scalar fpnkr = KF_FIXDIV_S(re[nk], 2);
            const kiss_fft_scalar neg_i = (kiss_fft_scalar)(-im[nk]);
            const kiss_fft_scalar fpnki = KF_FIXDIV_S(neg_i, 2);
            const kiss_fft_scalar f1kr  = (kiss_fft_scalar)(fpkr + fpnkr);
            const kiss_fft_scalar f1ki  = (kiss_fft_scalar)(fpki + fpnki);
            const kiss_fft_scalar f2kr  = (kiss_fft_scalar)(fpkr - fpnkr);
            const kiss_fft_scalar f2ki  = (kiss_fft_scalar)(fpki - fpnki);
            const kiss_fft_scalar wr    = stw_r[k - 1];
            const kiss_fft_scalar wi    = stw_i[k - 1];
            const kiss_fft_scalar twr   = KF_CMUL_R(f2kr, f2ki, wr, wi);
            const kiss_fft_scalar twi   = KF_CMUL_I(f2kr, f2ki, wr, wi);
            freqdata[k].r  = (kiss_fft_scalar)HALF_OF(f1kr + twr);
            freqdata[k].i  = (kiss_fft_scalar)HALF_OF(f1ki + twi);
            freqdata[nk].r = (kiss_fft_scalar)HALF_OF(f1kr - twr);
            freqdata[nk].i = (kiss_fft_scalar)HALF_OF(twi - f1ki);
        }

        if ((ncfft & 1) == 0) {
            const kiss_fft_scalar fpkr  = KF_FIXDIV_S(re[half], 2);
            const kiss_fft_scalar fpki  = KF_FIXDIV_S(im[half], 2);
            const kiss_fft_scalar neg_i = (kiss_fft_scalar)(-im[half]);
            const kiss_fft_scalar fpnki = KF_FIXDIV_S(neg_i, 2);
            const kiss_fft_scalar f1kr  = (kiss_fft_scalar)(fpkr + fpkr);
            const kiss_fft_scalar f1ki  = (kiss_fft_scalar)(fpki + fpnki);
            const kiss_fft_scalar f2kr  = (kiss_fft_scalar)(fpkr - fpkr);
            const kiss_fft_scalar f2ki  = (kiss_fft_scalar)(fpki - fpnki);
            const kiss_fft_scalar wr    = stw_r[half - 1];
            const kiss_fft_scalar wi    = stw_i[half - 1];
            const kiss_fft_scalar twr   = KF_CMUL_R(f2kr, f2ki, wr, wi);
            const kiss_fft_scalar twi   = KF_CMUL_I(f2kr, f2ki, wr, wi);
            freqdata[half].r = (kiss_fft_scalar)HALF_OF(f1kr - twr);
            freqdata[half].i = (kiss_fft_scalar)HALF_OF(twi - f1ki);
        }
        return;
    }
#endif

    /*perform the parallel fft of two real signals packed in real,imag*/
    kiss_fft( st->substate , (const kiss_fft_cpx*)timedata, st->tmpbuf );
    /* The real part of the DC element of the frequency spectrum in st->tmpbuf
     * contains the sum of the even-numbered elements of the input time sequence
     * The imag part is the sum of the odd-numbered elements
     *
     * The sum of tdc.r and tdc.i is the sum of the input time sequence.
     *      yielding DC of input time sequence
     * The difference of tdc.r - tdc.i is the sum of the input (dot product) [1,-1,1,-1...
     *      yielding Nyquist bin of input time sequence
     */

    tdc.r = st->tmpbuf[0].r;
    tdc.i = st->tmpbuf[0].i;
    C_FIXDIV(tdc,2);
    CHECK_OVERFLOW_OP(tdc.r ,+, tdc.i);
    CHECK_OVERFLOW_OP(tdc.r ,-, tdc.i);
    freqdata[0].r = tdc.r + tdc.i;
    freqdata[ncfft].r = tdc.r - tdc.i;
#ifdef USE_SIMD
#ifdef HAVE_LASX
    freqdata[0].i = (__m256)(__lasx_xvreplgr2vr_w(0));
    freqdata[ncfft].i = freqdata[0].i;
#elif defined(HAVE_LSX)
    freqdata[0].i = (__m128)(__lsx_vreplgr2vr_w(0));
    freqdata[ncfft].i = freqdata[0].i;
#else
    freqdata[ncfft].i = freqdata[0].i = _mm_set1_ps(0);
#endif
#else
    freqdata[ncfft].i = freqdata[0].i = 0;
#endif

    for ( k=1;k <= ncfft/2 ; ++k ) {
        fpk    = st->tmpbuf[k];
        fpnk.r =   st->tmpbuf[ncfft-k].r;
        fpnk.i = - st->tmpbuf[ncfft-k].i;
        C_FIXDIV(fpk,2);
        C_FIXDIV(fpnk,2);

        C_ADD( f1k, fpk , fpnk );
        C_SUB( f2k, fpk , fpnk );
        C_MUL( tw , f2k , st->super_twiddles[k-1]);

        freqdata[k].r = HALF_OF(f1k.r + tw.r);
        freqdata[k].i = HALF_OF(f1k.i + tw.i);
        freqdata[ncfft-k].r = HALF_OF(f1k.r - tw.r);
        freqdata[ncfft-k].i = HALF_OF(tw.i - f1k.i);
    }
}

void kiss_fftri(kiss_fftr_cfg st,const kiss_fft_cpx *freqdata,kiss_fft_scalar *timedata)
{
    /* input buffer timedata is stored row-wise */
    int k, ncfft;

    if (st->substate->inverse == 0) {
        KISS_FFT_ERROR("kiss fft usage error: improper alloc");
        return;/* The caller did not call the correct function */
    }

    ncfft = st->substate->nfft;

#if defined(KISS_FFT_HAVE_OPT) && !defined(_OPENMP)
    if (st->substate->opt_perm != NULL && st->super_tw_re != NULL) {
        kiss_fft_scalar tmp_r[KISS_FFT_OPT_MAX];
        kiss_fft_scalar tmp_i[KISS_FFT_OPT_MAX];
        kiss_fft_scalar re[KISS_FFT_OPT_MAX];
        kiss_fft_scalar im[KISS_FFT_OPT_MAX];
        const kiss_fft_scalar * KF_RESTRICT stw_r = st->super_tw_re;
        const kiss_fft_scalar * KF_RESTRICT stw_i = st->super_tw_im;
        const int half = ncfft >> 1;
        const int pairs = (ncfft - 1) >> 1;
        int start_stage;

        {
            const kiss_fft_scalar dc_r = (kiss_fft_scalar)(freqdata[0].r + freqdata[ncfft].r);
            const kiss_fft_scalar dc_i = (kiss_fft_scalar)(freqdata[0].r - freqdata[ncfft].r);
            tmp_r[0] = KF_FIXDIV_S(dc_r, 2);
            tmp_i[0] = KF_FIXDIV_S(dc_i, 2);
        }

        for (k = 1; k <= pairs; ++k) {
            const int nk = ncfft - k;
            const kiss_fft_scalar fkr   = KF_FIXDIV_S(freqdata[k].r, 2);
            const kiss_fft_scalar fki   = KF_FIXDIV_S(freqdata[k].i, 2);
            const kiss_fft_scalar fnkcr = KF_FIXDIV_S(freqdata[nk].r, 2);
            const kiss_fft_scalar neg_i = (kiss_fft_scalar)(-freqdata[nk].i);
            const kiss_fft_scalar fnkci = KF_FIXDIV_S(neg_i, 2);
            const kiss_fft_scalar fekr  = (kiss_fft_scalar)(fkr + fnkcr);
            const kiss_fft_scalar feki  = (kiss_fft_scalar)(fki + fnkci);
            const kiss_fft_scalar tmpr  = (kiss_fft_scalar)(fkr - fnkcr);
            const kiss_fft_scalar tmpi  = (kiss_fft_scalar)(fki - fnkci);
            const kiss_fft_scalar wr    = stw_r[k - 1];
            const kiss_fft_scalar wi    = stw_i[k - 1];
            const kiss_fft_scalar fokr  = KF_CMUL_R(tmpr, tmpi, wr, wi);
            const kiss_fft_scalar foki  = KF_CMUL_I(tmpr, tmpi, wr, wi);
            tmp_r[k]  = (kiss_fft_scalar)(fekr + fokr);
            tmp_i[k]  = (kiss_fft_scalar)(feki + foki);
            tmp_r[nk] = (kiss_fft_scalar)(fekr - fokr);
            tmp_i[nk] = (kiss_fft_scalar)((kiss_fft_scalar)(feki - foki) * (kiss_fft_scalar)-1);
        }

        if ((ncfft & 1) == 0) {
            const kiss_fft_scalar fkr   = KF_FIXDIV_S(freqdata[half].r, 2);
            const kiss_fft_scalar fki   = KF_FIXDIV_S(freqdata[half].i, 2);
            const kiss_fft_scalar neg_i = (kiss_fft_scalar)(-freqdata[half].i);
            const kiss_fft_scalar fnkci = KF_FIXDIV_S(neg_i, 2);
            const kiss_fft_scalar fekr  = (kiss_fft_scalar)(fkr + fkr);
            const kiss_fft_scalar feki  = (kiss_fft_scalar)(fki + fnkci);
            const kiss_fft_scalar tmpr  = (kiss_fft_scalar)(fkr - fkr);
            const kiss_fft_scalar tmpi  = (kiss_fft_scalar)(fki - fnkci);
            const kiss_fft_scalar wr    = stw_r[half - 1];
            const kiss_fft_scalar wi    = stw_i[half - 1];
            const kiss_fft_scalar fokr  = KF_CMUL_R(tmpr, tmpi, wr, wi);
            const kiss_fft_scalar foki  = KF_CMUL_I(tmpr, tmpi, wr, wi);
            tmp_r[half] = (kiss_fft_scalar)(fekr - fokr);
            tmp_i[half] = (kiss_fft_scalar)((kiss_fft_scalar)(feki - foki) * (kiss_fft_scalar)-1);
        }

        start_stage = kf_opt_gather_soa(st->substate, tmp_r, tmp_i, 1, re, im);
        kf_opt_run_stages(st->substate, re, im, start_stage);

        for (k = 0; k < ncfft; ++k) {
            timedata[2 * k]     = re[k];
            timedata[2 * k + 1] = im[k];
        }
        return;
    }
#endif

    st->tmpbuf[0].r = freqdata[0].r + freqdata[ncfft].r;
    st->tmpbuf[0].i = freqdata[0].r - freqdata[ncfft].r;
    C_FIXDIV(st->tmpbuf[0],2);

    for (k = 1; k <= ncfft / 2; ++k) {
        kiss_fft_cpx fk, fnkc, fek, fok, tmp;
        fk = freqdata[k];
        fnkc.r = freqdata[ncfft - k].r;
        fnkc.i = -freqdata[ncfft - k].i;
        C_FIXDIV( fk , 2 );
        C_FIXDIV( fnkc , 2 );

        C_ADD (fek, fk, fnkc);
        C_SUB (tmp, fk, fnkc);
        C_MUL (fok, tmp, st->super_twiddles[k-1]);
        C_ADD (st->tmpbuf[k],     fek, fok);
        C_SUB (st->tmpbuf[ncfft - k], fek, fok);
#ifdef USE_SIMD
#ifdef HAVE_LASX
        __m256 neg_one = (__m256)__lasx_xvreplgr2vr_w(0xBF800000); // -1.0f
        st->tmpbuf[ncfft - k].i = __lasx_xvfmul_s(st->tmpbuf[ncfft - k].i, neg_one);
#elif defined(HAVE_LSX)
        __m128 neg_one = (__m128)__lsx_vreplgr2vr_w(0xBF800000); // -1.0f
        st->tmpbuf[ncfft - k].i = __lsx_vfmul_s(st->tmpbuf[ncfft - k].i, neg_one);
#else
        st->tmpbuf[ncfft - k].i *= _mm_set1_ps(-1.0);
#endif
#else
        st->tmpbuf[ncfft - k].i *= -1;
#endif
    }
    kiss_fft (st->substate, st->tmpbuf, (kiss_fft_cpx *) timedata);
}
