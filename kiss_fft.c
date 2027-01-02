/*
 *  Copyright (c) 2003-2010, Mark Borgerding. All rights reserved.
 *  This file is part of KISS FFT - https://github.com/mborgerding/kissfft
 *
 *  SPDX-License-Identifier: BSD-3-Clause
 *  See COPYING file for more information.
 */

#include <stdint.h>
#include "_kiss_fft_guts.h"
/* The guts header contains all the multiplication and addition macros that are defined for
 fixed or floating point complex numbers.  It also delares the kf_ internal functions.
 */

#if defined(__STDC_VERSION__) && __STDC_VERSION__ >= 199901L
# define KISS_FFT_RESTRICT restrict
#elif defined(_MSC_VER) || defined(__GNUC__) || defined(__clang__)
# define KISS_FFT_RESTRICT __restrict
#else
# define KISS_FFT_RESTRICT
#endif

static void kf_bfly2(
        kiss_fft_cpx * KISS_FFT_RESTRICT Fout,
        const size_t fstride,
        const kiss_fft_cfg st,
        int m
        )
{
    const kiss_fft_cpx * KISS_FFT_RESTRICT tw = st->twiddles;
    {
        kiss_fft_cpx * KISS_FFT_RESTRICT Fout0 = Fout;
        kiss_fft_cpx * KISS_FFT_RESTRICT Fout2 = Fout + m;
        int k;

        for (k = 0; k < m; ++k) {
            kiss_fft_cpx t;
            kiss_fft_cpx f0 = Fout0[k];
            kiss_fft_cpx f2 = Fout2[k];
            C_FIXDIV(f0, 2); C_FIXDIV(f2, 2);

            C_MUL(t, f2, tw[(size_t)k * fstride]);
            C_SUB(Fout2[k], f0, t);
            C_ADD(Fout0[k], f0, t);
        }
    }
}

static void kf_bfly4(
        kiss_fft_cpx * KISS_FFT_RESTRICT Fout,
        const size_t fstride,
        const kiss_fft_cfg st,
        const size_t m
        )
{
    const kiss_fft_cpx * KISS_FFT_RESTRICT tw = st->twiddles;
    const size_t fstride2 = fstride * 2;
    const size_t fstride3 = fstride * 3;
    {
        kiss_fft_cpx * KISS_FFT_RESTRICT F0 = Fout;
        kiss_fft_cpx * KISS_FFT_RESTRICT F1 = Fout + m;
        kiss_fft_cpx * KISS_FFT_RESTRICT F2 = Fout + 2 * m;
        kiss_fft_cpx * KISS_FFT_RESTRICT F3 = Fout + 3 * m;
        size_t k;

        if (st->inverse) {
            for (k = 0; k < m; ++k) {
                kiss_fft_cpx scratch[6];
                kiss_fft_cpx f0 = F0[k];
                kiss_fft_cpx f1 = F1[k];
                kiss_fft_cpx f2 = F2[k];
                kiss_fft_cpx f3 = F3[k];

                C_FIXDIV(f0, 4); C_FIXDIV(f1, 4); C_FIXDIV(f2, 4); C_FIXDIV(f3, 4);

                C_MUL(scratch[0], f1, tw[k * fstride]);
                C_MUL(scratch[1], f2, tw[k * fstride2]);
                C_MUL(scratch[2], f3, tw[k * fstride3]);

                C_SUB(scratch[5], f0, scratch[1]);
                C_ADDTO(f0, scratch[1]);
                C_ADD(scratch[3], scratch[0], scratch[2]);
                C_SUB(scratch[4], scratch[0], scratch[2]);
                C_SUB(F2[k], f0, scratch[3]);
                C_ADD(F0[k], f0, scratch[3]);

                F1[k].r = scratch[5].r - scratch[4].i;
                F1[k].i = scratch[5].i + scratch[4].r;
                F3[k].r = scratch[5].r + scratch[4].i;
                F3[k].i = scratch[5].i - scratch[4].r;
            }
        } else {
            for (k = 0; k < m; ++k) {
                kiss_fft_cpx scratch[6];
                kiss_fft_cpx f0 = F0[k];
                kiss_fft_cpx f1 = F1[k];
                kiss_fft_cpx f2 = F2[k];
                kiss_fft_cpx f3 = F3[k];

                C_FIXDIV(f0, 4); C_FIXDIV(f1, 4); C_FIXDIV(f2, 4); C_FIXDIV(f3, 4);

                C_MUL(scratch[0], f1, tw[k * fstride]);
                C_MUL(scratch[1], f2, tw[k * fstride2]);
                C_MUL(scratch[2], f3, tw[k * fstride3]);

                C_SUB(scratch[5], f0, scratch[1]);
                C_ADDTO(f0, scratch[1]);
                C_ADD(scratch[3], scratch[0], scratch[2]);
                C_SUB(scratch[4], scratch[0], scratch[2]);
                C_SUB(F2[k], f0, scratch[3]);
                C_ADD(F0[k], f0, scratch[3]);

                F1[k].r = scratch[5].r + scratch[4].i;
                F1[k].i = scratch[5].i - scratch[4].r;
                F3[k].r = scratch[5].r - scratch[4].i;
                F3[k].i = scratch[5].i + scratch[4].r;
            }
        }
    }
}

static void kf_bfly3(
         kiss_fft_cpx * KISS_FFT_RESTRICT Fout,
         const size_t fstride,
         const kiss_fft_cfg st,
         size_t m
         )
{
     const kiss_fft_cpx * KISS_FFT_RESTRICT tw = st->twiddles;
     const kiss_fft_scalar epi3i = tw[fstride * m].i;
     const size_t fstride2 = fstride * 2;
     {
         kiss_fft_cpx * KISS_FFT_RESTRICT F0 = Fout;
         kiss_fft_cpx * KISS_FFT_RESTRICT F1 = Fout + m;
         kiss_fft_cpx * KISS_FFT_RESTRICT F2 = Fout + 2 * m;
         size_t k;

         for (k = 0; k < m; ++k) {
             kiss_fft_cpx scratch[4];
             kiss_fft_cpx f0 = F0[k];
             kiss_fft_cpx f1 = F1[k];
             kiss_fft_cpx f2 = F2[k];
             kiss_fft_scalar mr, mi;

             C_FIXDIV(f0, 3); C_FIXDIV(f1, 3); C_FIXDIV(f2, 3);

             C_MUL(scratch[1], f1, tw[k * fstride]);
             C_MUL(scratch[2], f2, tw[k * fstride2]);

             C_ADD(scratch[3], scratch[1], scratch[2]);
             C_SUB(scratch[0], scratch[1], scratch[2]);

             mr = f0.r - HALF_OF(scratch[3].r);
             mi = f0.i - HALF_OF(scratch[3].i);

             C_MULBYSCALAR(scratch[0], epi3i);

             C_ADD(F0[k], f0, scratch[3]);

             F2[k].r = mr + scratch[0].i;
             F2[k].i = mi - scratch[0].r;

             F1[k].r = mr - scratch[0].i;
             F1[k].i = mi + scratch[0].r;
         }
     }
}

static void kf_bfly5(
        kiss_fft_cpx * KISS_FFT_RESTRICT Fout,
        const size_t fstride,
        const kiss_fft_cfg st,
        int m
        )
{
    const kiss_fft_cpx * KISS_FFT_RESTRICT tw = st->twiddles;
    const kiss_fft_cpx ya = tw[fstride * (size_t)m];
    const kiss_fft_cpx yb = tw[fstride * 2 * (size_t)m];
    const size_t fstride2 = fstride * 2;
    const size_t fstride3 = fstride * 3;
    const size_t fstride4 = fstride * 4;
    {
        kiss_fft_cpx * KISS_FFT_RESTRICT Fout0 = Fout;
        kiss_fft_cpx * KISS_FFT_RESTRICT Fout1 = Fout + m;
        kiss_fft_cpx * KISS_FFT_RESTRICT Fout2 = Fout + 2 * m;
        kiss_fft_cpx * KISS_FFT_RESTRICT Fout3 = Fout + 3 * m;
        kiss_fft_cpx * KISS_FFT_RESTRICT Fout4 = Fout + 4 * m;
        int u;

        for (u = 0; u < m; ++u) {
            size_t ku = (size_t)u;
            kiss_fft_cpx scratch[13];
            kiss_fft_cpx f0 = Fout0[u];
            kiss_fft_cpx f1 = Fout1[u];
            kiss_fft_cpx f2 = Fout2[u];
            kiss_fft_cpx f3 = Fout3[u];
            kiss_fft_cpx f4 = Fout4[u];

            C_FIXDIV(f0, 5); C_FIXDIV(f1, 5); C_FIXDIV(f2, 5); C_FIXDIV(f3, 5); C_FIXDIV(f4, 5);
            scratch[0] = f0;

            C_MUL(scratch[1], f1, tw[ku * fstride]);
            C_MUL(scratch[2], f2, tw[ku * fstride2]);
            C_MUL(scratch[3], f3, tw[ku * fstride3]);
            C_MUL(scratch[4], f4, tw[ku * fstride4]);

            C_ADD(scratch[7], scratch[1], scratch[4]);
            C_SUB(scratch[10], scratch[1], scratch[4]);
            C_ADD(scratch[8], scratch[2], scratch[3]);
            C_SUB(scratch[9], scratch[2], scratch[3]);

            Fout0[u].r = f0.r + (scratch[7].r + scratch[8].r);
            Fout0[u].i = f0.i + (scratch[7].i + scratch[8].i);

            scratch[5].r = scratch[0].r + S_MUL(scratch[7].r, ya.r) + S_MUL(scratch[8].r, yb.r);
            scratch[5].i = scratch[0].i + S_MUL(scratch[7].i, ya.r) + S_MUL(scratch[8].i, yb.r);

            scratch[6].r =  S_MUL(scratch[10].i, ya.i) + S_MUL(scratch[9].i, yb.i);
            scratch[6].i = -S_MUL(scratch[10].r, ya.i) - S_MUL(scratch[9].r, yb.i);

            C_SUB(Fout1[u], scratch[5], scratch[6]);
            C_ADD(Fout4[u], scratch[5], scratch[6]);

            scratch[11].r = scratch[0].r + S_MUL(scratch[7].r, yb.r) + S_MUL(scratch[8].r, ya.r);
            scratch[11].i = scratch[0].i + S_MUL(scratch[7].i, yb.r) + S_MUL(scratch[8].i, ya.r);
            scratch[12].r = -S_MUL(scratch[10].i, yb.i) + S_MUL(scratch[9].i, ya.i);
            scratch[12].i =  S_MUL(scratch[10].r, yb.i) - S_MUL(scratch[9].r, ya.i);

            C_ADD(Fout2[u], scratch[11], scratch[12]);
            C_SUB(Fout3[u], scratch[11], scratch[12]);
        }
    }
}

/* Fused m == 1 leaf butterflies: gather strided inputs directly into registers
 * without an intermediate Fout copy/reload, and elide twiddles[0] = (1, 0)
 * multiplies on non-fixed-point builds. */
static void kf_leaf2(
        kiss_fft_cpx * KISS_FFT_RESTRICT Fout,
        const kiss_fft_cpx * KISS_FFT_RESTRICT f,
        const size_t step,
        const kiss_fft_cfg st
        )
{
    kiss_fft_cpx a = f[0];
    kiss_fft_cpx b = f[step];
    C_FIXDIV(a, 2); C_FIXDIV(b, 2);
#ifdef FIXED_POINT
    {
        kiss_fft_cpx t;
        C_MUL(t, b, st->twiddles[0]);
        C_SUB(Fout[1], a, t);
        C_ADD(Fout[0], a, t);
    }
#else
    (void)st;
    C_SUB(Fout[1], a, b);
    C_ADD(Fout[0], a, b);
#endif
}

static void kf_leaf4(
        kiss_fft_cpx * KISS_FFT_RESTRICT Fout,
        const kiss_fft_cpx * KISS_FFT_RESTRICT f,
        const size_t step,
        const kiss_fft_cfg st
        )
{
    kiss_fft_cpx f0 = f[0];
    kiss_fft_cpx f1 = f[step];
    kiss_fft_cpx f2 = f[2 * step];
    kiss_fft_cpx f3 = f[3 * step];
    kiss_fft_cpx s3, s4, s5;
    C_FIXDIV(f0, 4); C_FIXDIV(f1, 4); C_FIXDIV(f2, 4); C_FIXDIV(f3, 4);
#ifdef FIXED_POINT
    {
        kiss_fft_cpx tw0 = st->twiddles[0];
        kiss_fft_cpx t1, t2, t3;
        C_MUL(t1, f1, tw0);
        C_MUL(t2, f2, tw0);
        C_MUL(t3, f3, tw0);
        f1 = t1; f2 = t2; f3 = t3;
    }
#endif
    C_SUB(s5, f0, f2);
    C_ADDTO(f0, f2);
    C_ADD(s3, f1, f3);
    C_SUB(s4, f1, f3);
    C_SUB(Fout[2], f0, s3);
    C_ADD(Fout[0], f0, s3);
    if (st->inverse) {
        Fout[1].r = s5.r - s4.i;
        Fout[1].i = s5.i + s4.r;
        Fout[3].r = s5.r + s4.i;
        Fout[3].i = s5.i - s4.r;
    } else {
        Fout[1].r = s5.r + s4.i;
        Fout[1].i = s5.i - s4.r;
        Fout[3].r = s5.r - s4.i;
        Fout[3].i = s5.i + s4.r;
    }
}

static void kf_leaf3(
        kiss_fft_cpx * KISS_FFT_RESTRICT Fout,
        const kiss_fft_cpx * KISS_FFT_RESTRICT f,
        const size_t step,
        const size_t fstride,
        const kiss_fft_cfg st
        )
{
    kiss_fft_cpx f0 = f[0];
    kiss_fft_cpx f1 = f[step];
    kiss_fft_cpx f2 = f[2 * step];
    kiss_fft_cpx s0, s3;
    const kiss_fft_scalar epi3i = st->twiddles[fstride].i;
    kiss_fft_scalar mr, mi;
    C_FIXDIV(f0, 3); C_FIXDIV(f1, 3); C_FIXDIV(f2, 3);
#ifdef FIXED_POINT
    {
        kiss_fft_cpx tw0 = st->twiddles[0];
        kiss_fft_cpx t1, t2;
        C_MUL(t1, f1, tw0);
        C_MUL(t2, f2, tw0);
        f1 = t1; f2 = t2;
    }
#endif
    C_ADD(s3, f1, f2);
    C_SUB(s0, f1, f2);
    mr = f0.r - HALF_OF(s3.r);
    mi = f0.i - HALF_OF(s3.i);
    C_MULBYSCALAR(s0, epi3i);
    C_ADD(Fout[0], f0, s3);
    Fout[2].r = mr + s0.i;
    Fout[2].i = mi - s0.r;
    Fout[1].r = mr - s0.i;
    Fout[1].i = mi + s0.r;
}

static void kf_leaf5(
        kiss_fft_cpx * KISS_FFT_RESTRICT Fout,
        const kiss_fft_cpx * KISS_FFT_RESTRICT f,
        const size_t step,
        const size_t fstride,
        const kiss_fft_cfg st
        )
{
    kiss_fft_cpx f0 = f[0];
    kiss_fft_cpx f1 = f[step];
    kiss_fft_cpx f2 = f[2 * step];
    kiss_fft_cpx f3 = f[3 * step];
    kiss_fft_cpx f4 = f[4 * step];
    kiss_fft_cpx s5, s6, s7, s8, s9, s10, s11, s12;
    const kiss_fft_cpx ya = st->twiddles[fstride];
    const kiss_fft_cpx yb = st->twiddles[2 * fstride];
    C_FIXDIV(f0, 5); C_FIXDIV(f1, 5); C_FIXDIV(f2, 5); C_FIXDIV(f3, 5); C_FIXDIV(f4, 5);
#ifdef FIXED_POINT
    {
        kiss_fft_cpx tw0 = st->twiddles[0];
        kiss_fft_cpx t1, t2, t3, t4;
        C_MUL(t1, f1, tw0);
        C_MUL(t2, f2, tw0);
        C_MUL(t3, f3, tw0);
        C_MUL(t4, f4, tw0);
        f1 = t1; f2 = t2; f3 = t3; f4 = t4;
    }
#endif
    C_ADD(s7, f1, f4);
    C_SUB(s10, f1, f4);
    C_ADD(s8, f2, f3);
    C_SUB(s9, f2, f3);
    Fout[0].r = f0.r + (s7.r + s8.r);
    Fout[0].i = f0.i + (s7.i + s8.i);
    s5.r = f0.r + S_MUL(s7.r, ya.r) + S_MUL(s8.r, yb.r);
    s5.i = f0.i + S_MUL(s7.i, ya.r) + S_MUL(s8.i, yb.r);
    s6.r =  S_MUL(s10.i, ya.i) + S_MUL(s9.i, yb.i);
    s6.i = -S_MUL(s10.r, ya.i) - S_MUL(s9.r, yb.i);
    C_SUB(Fout[1], s5, s6);
    C_ADD(Fout[4], s5, s6);
    s11.r = f0.r + S_MUL(s7.r, yb.r) + S_MUL(s8.r, ya.r);
    s11.i = f0.i + S_MUL(s7.i, yb.r) + S_MUL(s8.i, ya.r);
    s12.r = -S_MUL(s10.i, yb.i) + S_MUL(s9.i, ya.i);
    s12.i =  S_MUL(s10.r, yb.i) - S_MUL(s9.r, ya.i);
    C_ADD(Fout[2], s11, s12);
    C_SUB(Fout[3], s11, s12);
}

/* perform the butterfly for one stage of a mixed radix FFT */
static void kf_bfly_generic(
        kiss_fft_cpx * Fout,
        const size_t fstride,
        const kiss_fft_cfg st,
        int m,
        int p
        )
{
    int u,k,q1,q;
    kiss_fft_cpx * twiddles = st->twiddles;
    kiss_fft_cpx t;
    int Norig = st->nfft;

    kiss_fft_cpx * scratch = (kiss_fft_cpx*)KISS_FFT_TMP_ALLOC(sizeof(kiss_fft_cpx)*p);
    if (scratch == NULL){
        KISS_FFT_ERROR("Memory allocation failed.");
        return;
    }

    for ( u=0; u<m; ++u ) {
        k=u;
        for ( q1=0 ; q1<p ; ++q1 ) {
            scratch[q1] = Fout[ k  ];
            C_FIXDIV(scratch[q1],p);
            k += m;
        }

        k=u;
        for ( q1=0 ; q1<p ; ++q1 ) {
            int twidx=0;
            Fout[ k ] = scratch[0];
            for (q=1;q<p;++q ) {
                twidx += fstride * k;
                if (twidx>=Norig) twidx-=Norig;
                C_MUL(t,scratch[q] , twiddles[twidx] );
                C_ADDTO( Fout[ k ] ,t);
            }
            k += m;
        }
    }
    KISS_FFT_TMP_FREE(scratch);
}

static
void kf_work(
        kiss_fft_cpx * Fout,
        const kiss_fft_cpx * f,
        const size_t fstride,
        int in_stride,
        int * factors,
        const kiss_fft_cfg st
        )
{
    kiss_fft_cpx * Fout_beg=Fout;
    const int p=*factors++; /* the radix  */
    const int m=*factors++; /* stage's fft length/p */
    const kiss_fft_cpx * Fout_end = Fout + p*m;

#ifdef _OPENMP
    // use openmp extensions at the
    // top-level (not recursive)
    if (fstride==1 && p<=5 && m!=1)
    {
        int k;

        // execute the p different work units in different threads
#       pragma omp parallel for
        for (k=0;k<p;++k)
            kf_work( Fout +k*m, f+ fstride*in_stride*k,fstride*p,in_stride,factors,st);
        // all threads have joined by this point

        switch (p) {
            case 2: kf_bfly2(Fout,fstride,st,m); break;
            case 3: kf_bfly3(Fout,fstride,st,m); break;
            case 4: kf_bfly4(Fout,fstride,st,m); break;
            case 5: kf_bfly5(Fout,fstride,st,m); break;
            default: kf_bfly_generic(Fout,fstride,st,m,p); break;
        }
        return;
    }
#endif

    if (m==1) {
        const size_t step = fstride * (size_t)in_stride;
        switch (p) {
            case 2: kf_leaf2(Fout, f, step, st); return;
            case 3: kf_leaf3(Fout, f, step, fstride, st); return;
            case 4: kf_leaf4(Fout, f, step, st); return;
            case 5: kf_leaf5(Fout, f, step, fstride, st); return;
            default:
                do{
                    *Fout = *f;
                    f += step;
                }while(++Fout != Fout_end );
                kf_bfly_generic(Fout_beg,fstride,st,1,p);
                return;
        }
    }else if (factors[1] == 1 && factors[0] >= 2 && factors[0] <= 5) {
        const int lp = factors[0];
        const size_t lfstride = fstride * (size_t)p;
        const size_t lstep = lfstride * (size_t)in_stride;
        const size_t ostep = fstride * (size_t)in_stride;
        switch (lp) {
            case 4:
                do { kf_leaf4(Fout, f, lstep, st); f += ostep; } while ((Fout += 4) != Fout_end);
                break;
            case 2:
                do { kf_leaf2(Fout, f, lstep, st); f += ostep; } while ((Fout += 2) != Fout_end);
                break;
            case 3:
                do { kf_leaf3(Fout, f, lstep, lfstride, st); f += ostep; } while ((Fout += 3) != Fout_end);
                break;
            case 5:
                do { kf_leaf5(Fout, f, lstep, lfstride, st); f += ostep; } while ((Fout += 5) != Fout_end);
                break;
        }
    }else{
        do{
            // recursive call:
            // DFT of size m*p performed by doing
            // p instances of smaller DFTs of size m,
            // each one takes a decimated version of the input
            kf_work( Fout , f, fstride*p, in_stride, factors,st);
            f += fstride*in_stride;
        }while( (Fout += m) != Fout_end );
    }

    Fout=Fout_beg;

    // recombine the p smaller DFTs
    switch (p) {
        case 2: kf_bfly2(Fout,fstride,st,m); break;
        case 3: kf_bfly3(Fout,fstride,st,m); break;
        case 4: kf_bfly4(Fout,fstride,st,m); break;
        case 5: kf_bfly5(Fout,fstride,st,m); break;
        default: kf_bfly_generic(Fout,fstride,st,m,p); break;
    }
}

/*  facbuf is populated by p1,m1,p2,m2, ...
    where
    p[i] * m[i] = m[i-1]
    m0 = n                  */
static
void kf_factor(int n,int * facbuf)
{
    int p=4;
    double floor_sqrt;
    floor_sqrt = floor( sqrt((double)n) );

    /*factor out powers of 4, powers of 2, then any remaining primes */
    do {
        while (n % p) {
            switch (p) {
                case 4: p = 2; break;
                case 2: p = 3; break;
                default: p += 2; break;
            }
            if (p > floor_sqrt)
                p = n;          /* no more factors, skip to end */
        }
        n /= p;
        *facbuf++ = p;
        *facbuf++ = n;
    } while (n > 1);
}

/*
 *
 * User-callable function to allocate all necessary storage space for the fft.
 *
 * The return value is a contiguous block of memory, allocated with malloc.  As such,
 * It can be freed with free(), rather than a kiss_fft-specific function.
 * */
kiss_fft_cfg kiss_fft_alloc(int nfft,int inverse_fft,void * mem,size_t * lenmem )
{
    KISS_FFT_ALIGN_CHECK(mem)

    kiss_fft_cfg st=NULL;
    // reject empty/negative sizes and the overflow condition {memneeded > SIZE_MAX}.
    if (nfft <= 0 || (size_t)nfft >= (SIZE_MAX - 2*sizeof(struct kiss_fft_state))/sizeof(kiss_fft_cpx))
        return NULL;

    size_t memneeded = KISS_FFT_ALIGN_SIZE_UP(sizeof(struct kiss_fft_state)
        + sizeof(kiss_fft_cpx)*(nfft-1)); /* twiddle factors*/

    if ( lenmem==NULL ) {
        st = ( kiss_fft_cfg)KISS_FFT_MALLOC( memneeded );
    }else{
        if (mem != NULL && *lenmem >= memneeded)
            st = (kiss_fft_cfg)mem;
        *lenmem = memneeded;
    }
    if (st) {
        int i;
        st->nfft=nfft;
        st->inverse = inverse_fft;

        for (i=0;i<nfft;++i) {
            const double pi=3.141592653589793238462643383279502884197169399375105820974944;
            double phase = -2*pi*i / nfft;
            if (st->inverse)
                phase *= -1;
            kf_cexp(st->twiddles+i, phase );
        }

        kf_factor(nfft,st->factors);
    }
    return st;
}


void kiss_fft_stride(kiss_fft_cfg st,const kiss_fft_cpx *fin,kiss_fft_cpx *fout,int in_stride)
{
    if (fin == fout) {
        //NOTE: this is not really an in-place FFT algorithm.
        //It just performs an out-of-place FFT into a temp buffer
        if (fout == NULL){
            KISS_FFT_ERROR("fout buffer NULL.");
        return;
        }

        kiss_fft_cpx * tmpbuf = (kiss_fft_cpx*)KISS_FFT_TMP_ALLOC( sizeof(kiss_fft_cpx)*st->nfft);
        if (tmpbuf == NULL){
            KISS_FFT_ERROR("Memory allocation error.");
        return;
        }



        kf_work(tmpbuf,fin,1,in_stride, st->factors,st);
        memcpy(fout,tmpbuf,sizeof(kiss_fft_cpx)*st->nfft);
        KISS_FFT_TMP_FREE(tmpbuf);
    }else{
        kf_work( fout, fin, 1,in_stride, st->factors,st );
    }
}

void kiss_fft(kiss_fft_cfg cfg,const kiss_fft_cpx *fin,kiss_fft_cpx *fout)
{
    kiss_fft_stride(cfg,fin,fout,1);
}


void kiss_fft_cleanup(void)
{
    // nothing needed any more
}

int kiss_fft_next_fast_size(int n)
{
    if (n <= 0) /* nothing to factor; avoid infinite loop for n<=0 */
        return 1;
    if (n > 2125764000) /* 2^5 * 3^12 * 5^3 is the largest 2,3,5-smooth int; n++ would overflow */
        return n;
    while(1) {
        int m=n;
        while ( (m%2) == 0 ) m/=2;
        while ( (m%3) == 0 ) m/=3;
        while ( (m%5) == 0 ) m/=5;
        if (m<=1)
            break; /* n is completely factorable by twos, threes, and fives */
        n++;
    }
    return n;
}
