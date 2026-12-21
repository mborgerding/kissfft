/*
 *  Copyright (c) 2003-2010, Mark Borgerding. All rights reserved.
 *  This file is part of KISS FFT - https://github.com/mborgerding/kissfft
 *
 *  SPDX-License-Identifier: BSD-3-Clause
 *  See COPYING file for more information.
 */

/* kiss_fft.h
   defines kiss_fft_scalar as either short or a float type
   and defines
   typedef struct { kiss_fft_scalar r; kiss_fft_scalar i; }kiss_fft_cpx; */

#ifndef _kiss_fft_guts_h
#define _kiss_fft_guts_h

#include "kiss_fft.h"
#include "kiss_fft_log.h"
#include <limits.h>
#include <stddef.h>

#define MAXFACTORS 32
/* e.g. an fft of length 128 has 4 factors
 as far as kissfft is concerned
 4*4*4*2
 */

#if defined(__STDC_VERSION__) && __STDC_VERSION__ >= 199901L
# define KF_RESTRICT restrict
#elif defined(__GNUC__) || defined(__clang__) || defined(_MSC_VER)
# define KF_RESTRICT __restrict
#else
# define KF_RESTRICT
#endif

#if !defined(USE_SIMD) && !defined(CHECK_OVERFLOW)
# ifndef KISS_FFT_OPT_MAX
#  define KISS_FFT_OPT_MAX 1024
# endif
# if KISS_FFT_OPT_MAX >= 16
#  define KISS_FFT_HAVE_OPT 1
# endif
#endif

struct kiss_fft_state{
    int nfft;
    int inverse;
    int factors[2*MAXFACTORS];
#ifdef KISS_FFT_HAVE_OPT
    int nstages;
    int stage_p[MAXFACTORS];
    int stage_m[MAXFACTORS];
    int stage_fstride[MAXFACTORS];
    int stage_tw_off[MAXFACTORS];
    int *opt_perm;
    kiss_fft_scalar *opt_tw_re;
    kiss_fft_scalar *opt_tw_im;
#endif
    kiss_fft_cpx twiddles[1];
};

/* Rounds up the size of each object that kiss_fftnd_alloc / kiss_fftndr_alloc
 * pack into one block, so that the next object starts suitably aligned for
 * pointers, ints and kiss_fft_cpx (including SIMD vectors). */
union kiss_fft_pack_align { void *p; int i; kiss_fft_cpx c; };
#define KISS_FFT_PACK_SIZE_UP(size) \
    (((size) + sizeof(union kiss_fft_pack_align) - 1) / sizeof(union kiss_fft_pack_align) * sizeof(union kiss_fft_pack_align))

/*
  Explanation of macros dealing with complex math:

   C_MUL(m,a,b)         : m = a*b
   C_FIXDIV( c , div )  : if a fixed point impl., c /= div. noop otherwise
   C_SUB( res, a,b)     : res = a - b
   C_SUBFROM( res , a)  : res -= a
   C_ADDTO( res , a)    : res += a
 * */
#ifdef FIXED_POINT
#include <stdint.h>
#if (FIXED_POINT==32)
# define FRACBITS 31
# define SAMPPROD int64_t
#define SAMP_MAX INT32_MAX
#define SAMP_MIN INT32_MIN
#else
# define FRACBITS 15
# define SAMPPROD int32_t
#define SAMP_MAX INT16_MAX
#define SAMP_MIN INT16_MIN
#endif

#if defined(CHECK_OVERFLOW)
#  define CHECK_OVERFLOW_OP(a,op,b)  \
    if ( (SAMPPROD)(a) op (SAMPPROD)(b) > SAMP_MAX || (SAMPPROD)(a) op (SAMPPROD)(b) < SAMP_MIN ) { \
        KISS_FFT_WARNING("overflow (%d " #op" %d) = %ld", (a),(b),(SAMPPROD)(a) op (SAMPPROD)(b)); }
#endif


#   define smul(a,b) ( (SAMPPROD)(a)*(b) )
#   define sround( x )  (kiss_fft_scalar)( ( (x) + (1<<(FRACBITS-1)) ) >> FRACBITS )

#   define S_MUL(a,b) sround( smul(a,b) )

#   define C_MUL(m,a,b) \
      do{ (m).r = sround( smul((a).r,(b).r) - smul((a).i,(b).i) ); \
          (m).i = sround( smul((a).r,(b).i) + smul((a).i,(b).r) ); }while(0)

#   define DIVSCALAR(x,k) \
    (x) = sround( smul(  x, SAMP_MAX/k ) )

#   define C_FIXDIV(c,div) \
    do {    DIVSCALAR( (c).r , div);  \
        DIVSCALAR( (c).i  , div); }while (0)

#   define C_MULBYSCALAR( c, s ) \
    do{ (c).r =  sround( smul( (c).r , s ) ) ;\
        (c).i =  sround( smul( (c).i , s ) ) ; }while(0)

#else  /* not FIXED_POINT*/

#   define S_MUL(a,b) ( (a)*(b) )
#define C_MUL(m,a,b) \
    do{ (m).r = (a).r*(b).r - (a).i*(b).i;\
        (m).i = (a).r*(b).i + (a).i*(b).r; }while(0)
#   define C_FIXDIV(c,div) /* NOOP */
#   define C_MULBYSCALAR( c, s ) \
    do{ (c).r *= (s);\
        (c).i *= (s); }while(0)
#endif

#ifndef CHECK_OVERFLOW_OP
#  define CHECK_OVERFLOW_OP(a,op,b) /* noop */
#endif

#define  C_ADD( res, a,b)\
    do { \
        CHECK_OVERFLOW_OP((a).r,+,(b).r)\
        CHECK_OVERFLOW_OP((a).i,+,(b).i)\
        (res).r=(a).r+(b).r;  (res).i=(a).i+(b).i; \
    }while(0)
#define  C_SUB( res, a,b)\
    do { \
        CHECK_OVERFLOW_OP((a).r,-,(b).r)\
        CHECK_OVERFLOW_OP((a).i,-,(b).i)\
        (res).r=(a).r-(b).r;  (res).i=(a).i-(b).i; \
    }while(0)
#define C_ADDTO( res , a)\
    do { \
        CHECK_OVERFLOW_OP((res).r,+,(a).r)\
        CHECK_OVERFLOW_OP((res).i,+,(a).i)\
        (res).r += (a).r;  (res).i += (a).i;\
    }while(0)

#define C_SUBFROM( res , a)\
    do {\
        CHECK_OVERFLOW_OP((res).r,-,(a).r)\
        CHECK_OVERFLOW_OP((res).i,-,(a).i)\
        (res).r -= (a).r;  (res).i -= (a).i; \
    }while(0)


#ifdef FIXED_POINT
#  define KISS_FFT_COS(phase)  floor(.5+SAMP_MAX * cos (phase))
#  define KISS_FFT_SIN(phase)  floor(.5+SAMP_MAX * sin (phase))
#  define HALF_OF(x) ((x)>>1)
#elif defined(USE_SIMD)
#if defined(HAVE_LASX)
#define KISS_FFT_COS(phase) ({ \
    float __cos_val = cosf(phase); \
    (__m256)(__lasx_xvldrepl_w(&__cos_val, 0)); \
})
#define KISS_FFT_SIN(phase) ({ \
    float __sin_val = sinf(phase); \
    (__m256)(__lasx_xvldrepl_w(&__sin_val, 0)); \
})
#define HALF_OF(x) ((x) * (__m256)(__lasx_xvreplgr2vr_w(0x3F000000))) // 0.5f
#elif defined(HAVE_LSX)
#define KISS_FFT_COS(phase) ({ \
    float __cos_val = cosf(phase); \
    (__m128)(__lsx_vldrepl_w(&__cos_val, 0)); \
})
#define KISS_FFT_SIN(phase) ({ \
    float __sin_val = sinf(phase); \
    (__m128)(__lsx_vldrepl_w(&__sin_val, 0)); \
})
#define HALF_OF(x) ((x) * (__m128)(__lsx_vreplgr2vr_w(0x3F000000))) // 0.5f
#else
#  define KISS_FFT_COS(phase) _mm_set1_ps( cos(phase) )
#  define KISS_FFT_SIN(phase) _mm_set1_ps( sin(phase) )
#  define HALF_OF(x) ((x)*_mm_set1_ps(.5))
#endif
#else
#  define KISS_FFT_COS(phase) (kiss_fft_scalar) cos(phase)
#  define KISS_FFT_SIN(phase) (kiss_fft_scalar) sin(phase)
#  define HALF_OF(x) ((x)*((kiss_fft_scalar).5))
#endif

#define  kf_cexp(x,phase) \
    do{ \
        (x)->r = KISS_FFT_COS(phase);\
        (x)->i = KISS_FFT_SIN(phase);\
    }while(0)


/* a debugging function */
#define pcpx(c)\
    KISS_FFT_DEBUG("%g + %gi\n",(double)((c)->r),(double)((c)->i))


#ifdef KISS_FFT_USE_ALLOCA
// define this to allow use of alloca instead of malloc for temporary buffers
// Temporary buffers are used in two case:
// 1. FFT sizes that have "bad" factors. i.e. not 2,3 and 5
// 2. "in-place" FFTs.  Notice the quotes, since kissfft does not really do an in-place transform.
#include <alloca.h>
#define  KISS_FFT_TMP_ALLOC(nbytes) alloca(nbytes)
#define  KISS_FFT_TMP_FREE(ptr)
#else
#define  KISS_FFT_TMP_ALLOC(nbytes) KISS_FFT_MALLOC(nbytes)
#define  KISS_FFT_TMP_FREE(ptr) KISS_FFT_FREE(ptr)
#endif

#ifdef KISS_FFT_HAVE_OPT

#ifdef FIXED_POINT
# define KF_FIXDIV_S(x, k) S_MUL((x), (kiss_fft_scalar)(SAMP_MAX / (k)))
# define KF_CMUL_R(ar, ai, br, bi) sround(smul((ar), (br)) - smul((ai), (bi)))
# define KF_CMUL_I(ar, ai, br, bi) sround(smul((ar), (bi)) + smul((ai), (br)))
# define KF_MUL_TW0(x) S_MUL((x), (kiss_fft_scalar)SAMP_MAX)
#else
# define KF_FIXDIV_S(x, k) (x)
# define KF_CMUL_R(ar, ai, br, bi) ((ar) * (br) - (ai) * (bi))
# define KF_CMUL_I(ar, ai, br, bi) ((ar) * (bi) + (ai) * (br))
# define KF_MUL_TW0(x) (x)
#endif

static inline void kf_bfly2_block(
    kiss_fft_scalar * KF_RESTRICT r0,
    kiss_fft_scalar * KF_RESTRICT r1,
    kiss_fft_scalar * KF_RESTRICT i0,
    kiss_fft_scalar * KF_RESTRICT i1,
    const kiss_fft_scalar * KF_RESTRICT tw_r,
    const kiss_fft_scalar * KF_RESTRICT tw_i,
    int m)
{
    int k;
    for (k = 0; k < m; ++k) {
        const kiss_fft_scalar f0r = KF_FIXDIV_S(r0[k], 2);
        const kiss_fft_scalar f0i = KF_FIXDIV_S(i0[k], 2);
        const kiss_fft_scalar f1r = KF_FIXDIV_S(r1[k], 2);
        const kiss_fft_scalar f1i = KF_FIXDIV_S(i1[k], 2);
        const kiss_fft_scalar wr = tw_r[k];
        const kiss_fft_scalar wi = tw_i[k];
        const kiss_fft_scalar tr = KF_CMUL_R(f1r, f1i, wr, wi);
        const kiss_fft_scalar ti = KF_CMUL_I(f1r, f1i, wr, wi);
        r0[k] = (kiss_fft_scalar)(f0r + tr);
        i0[k] = (kiss_fft_scalar)(f0i + ti);
        r1[k] = (kiss_fft_scalar)(f0r - tr);
        i1[k] = (kiss_fft_scalar)(f0i - ti);
    }
}

static inline void kf_stage_bfly2(
    kiss_fft_scalar * KF_RESTRICT re,
    kiss_fft_scalar * KF_RESTRICT im,
    const kiss_fft_scalar * KF_RESTRICT tw_r,
    const kiss_fft_scalar * KF_RESTRICT tw_i,
    int n,
    int m)
{
    int b;
    if (m == 1) {
        for (b = 0; b < n; b += 2) {
            const kiss_fft_scalar f0r = KF_FIXDIV_S(re[b], 2);
            const kiss_fft_scalar f0i = KF_FIXDIV_S(im[b], 2);
            const kiss_fft_scalar f1r = KF_FIXDIV_S(re[b + 1], 2);
            const kiss_fft_scalar f1i = KF_FIXDIV_S(im[b + 1], 2);
            const kiss_fft_scalar tr = KF_MUL_TW0(f1r);
            const kiss_fft_scalar ti = KF_MUL_TW0(f1i);
            re[b]     = (kiss_fft_scalar)(f0r + tr);
            im[b]     = (kiss_fft_scalar)(f0i + ti);
            re[b + 1] = (kiss_fft_scalar)(f0r - tr);
            im[b + 1] = (kiss_fft_scalar)(f0i - ti);
        }
        return;
    }
    if (m == 4) {
        for (b = 0; b < n; b += 8) {
            kf_bfly2_block(re + b, re + b + 4, im + b, im + b + 4, tw_r, tw_i, 4);
        }
        return;
    }
    {
        const int step = 2 * m;
        for (b = 0; b < n; b += step) {
            kf_bfly2_block(re + b, re + b + m, im + b, im + b + m, tw_r, tw_i, m);
        }
    }
}

static inline void kf_bfly3_block(
    kiss_fft_scalar * KF_RESTRICT r0,
    kiss_fft_scalar * KF_RESTRICT r1,
    kiss_fft_scalar * KF_RESTRICT r2,
    kiss_fft_scalar * KF_RESTRICT i0,
    kiss_fft_scalar * KF_RESTRICT i1,
    kiss_fft_scalar * KF_RESTRICT i2,
    const kiss_fft_scalar * KF_RESTRICT tw1_r,
    const kiss_fft_scalar * KF_RESTRICT tw1_i,
    const kiss_fft_scalar * KF_RESTRICT tw2_r,
    const kiss_fft_scalar * KF_RESTRICT tw2_i,
    kiss_fft_scalar epi3i,
    int m)
{
    int k;
    for (k = 0; k < m; ++k) {
        const kiss_fft_scalar f0r = KF_FIXDIV_S(r0[k], 3);
        const kiss_fft_scalar f0i = KF_FIXDIV_S(i0[k], 3);
        const kiss_fft_scalar f1r = KF_FIXDIV_S(r1[k], 3);
        const kiss_fft_scalar f1i = KF_FIXDIV_S(i1[k], 3);
        const kiss_fft_scalar f2r = KF_FIXDIV_S(r2[k], 3);
        const kiss_fft_scalar f2i = KF_FIXDIV_S(i2[k], 3);
        const kiss_fft_scalar s1r = KF_CMUL_R(f1r, f1i, tw1_r[k], tw1_i[k]);
        const kiss_fft_scalar s1i = KF_CMUL_I(f1r, f1i, tw1_r[k], tw1_i[k]);
        const kiss_fft_scalar s2r = KF_CMUL_R(f2r, f2i, tw2_r[k], tw2_i[k]);
        const kiss_fft_scalar s2i = KF_CMUL_I(f2r, f2i, tw2_r[k], tw2_i[k]);
        const kiss_fft_scalar s3r = (kiss_fft_scalar)(s1r + s2r);
        const kiss_fft_scalar s3i = (kiss_fft_scalar)(s1i + s2i);
        const kiss_fft_scalar d12r = (kiss_fft_scalar)(s1r - s2r);
        const kiss_fft_scalar d12i = (kiss_fft_scalar)(s1i - s2i);
        const kiss_fft_scalar s0r = S_MUL(d12r, epi3i);
        const kiss_fft_scalar s0i = S_MUL(d12i, epi3i);
        const kiss_fft_scalar fmr = (kiss_fft_scalar)(f0r - HALF_OF(s3r));
        const kiss_fft_scalar fmi = (kiss_fft_scalar)(f0i - HALF_OF(s3i));
        r0[k] = (kiss_fft_scalar)(f0r + s3r);
        i0[k] = (kiss_fft_scalar)(f0i + s3i);
        r1[k] = (kiss_fft_scalar)(fmr - s0i);
        i1[k] = (kiss_fft_scalar)(fmi + s0r);
        r2[k] = (kiss_fft_scalar)(fmr + s0i);
        i2[k] = (kiss_fft_scalar)(fmi - s0r);
    }
}

static inline void kf_stage_bfly3(
    kiss_fft_scalar * KF_RESTRICT re,
    kiss_fft_scalar * KF_RESTRICT im,
    const kiss_fft_scalar * KF_RESTRICT tw_r,
    const kiss_fft_scalar * KF_RESTRICT tw_i,
    kiss_fft_scalar epi3i,
    int n,
    int m)
{
    const kiss_fft_scalar *tw1_r = tw_r;
    const kiss_fft_scalar *tw1_i = tw_i;
    const kiss_fft_scalar *tw2_r = tw_r + m;
    const kiss_fft_scalar *tw2_i = tw_i + m;
    const int step = 3 * m;
    const int m2 = 2 * m;
    int b;
    for (b = 0; b < n; b += step) {
        kf_bfly3_block(
            re + b, re + b + m, re + b + m2,
            im + b, im + b + m, im + b + m2,
            tw1_r, tw1_i, tw2_r, tw2_i, epi3i, m);
    }
}

static inline void kf_bfly4_block_fwd(
    kiss_fft_scalar * KF_RESTRICT r0,
    kiss_fft_scalar * KF_RESTRICT r1,
    kiss_fft_scalar * KF_RESTRICT r2,
    kiss_fft_scalar * KF_RESTRICT r3,
    kiss_fft_scalar * KF_RESTRICT i0,
    kiss_fft_scalar * KF_RESTRICT i1,
    kiss_fft_scalar * KF_RESTRICT i2,
    kiss_fft_scalar * KF_RESTRICT i3,
    const kiss_fft_scalar * KF_RESTRICT tw1_r,
    const kiss_fft_scalar * KF_RESTRICT tw1_i,
    const kiss_fft_scalar * KF_RESTRICT tw2_r,
    const kiss_fft_scalar * KF_RESTRICT tw2_i,
    const kiss_fft_scalar * KF_RESTRICT tw3_r,
    const kiss_fft_scalar * KF_RESTRICT tw3_i,
    int m)
{
    int k;
    for (k = 0; k < m; ++k) {
        const kiss_fft_scalar f0r = KF_FIXDIV_S(r0[k], 4);
        const kiss_fft_scalar f0i = KF_FIXDIV_S(i0[k], 4);
        const kiss_fft_scalar f1r = KF_FIXDIV_S(r1[k], 4);
        const kiss_fft_scalar f1i = KF_FIXDIV_S(i1[k], 4);
        const kiss_fft_scalar f2r = KF_FIXDIV_S(r2[k], 4);
        const kiss_fft_scalar f2i = KF_FIXDIV_S(i2[k], 4);
        const kiss_fft_scalar f3r = KF_FIXDIV_S(r3[k], 4);
        const kiss_fft_scalar f3i = KF_FIXDIV_S(i3[k], 4);
        const kiss_fft_scalar s0r = KF_CMUL_R(f1r, f1i, tw1_r[k], tw1_i[k]);
        const kiss_fft_scalar s0i = KF_CMUL_I(f1r, f1i, tw1_r[k], tw1_i[k]);
        const kiss_fft_scalar s1r = KF_CMUL_R(f2r, f2i, tw2_r[k], tw2_i[k]);
        const kiss_fft_scalar s1i = KF_CMUL_I(f2r, f2i, tw2_r[k], tw2_i[k]);
        const kiss_fft_scalar s2r = KF_CMUL_R(f3r, f3i, tw3_r[k], tw3_i[k]);
        const kiss_fft_scalar s2i = KF_CMUL_I(f3r, f3i, tw3_r[k], tw3_i[k]);
        const kiss_fft_scalar s5r = (kiss_fft_scalar)(f0r - s1r);
        const kiss_fft_scalar s5i = (kiss_fft_scalar)(f0i - s1i);
        const kiss_fft_scalar fpr = (kiss_fft_scalar)(f0r + s1r);
        const kiss_fft_scalar fpi = (kiss_fft_scalar)(f0i + s1i);
        const kiss_fft_scalar s3r = (kiss_fft_scalar)(s0r + s2r);
        const kiss_fft_scalar s3i = (kiss_fft_scalar)(s0i + s2i);
        const kiss_fft_scalar s4r = (kiss_fft_scalar)(s0r - s2r);
        const kiss_fft_scalar s4i = (kiss_fft_scalar)(s0i - s2i);
        r0[k] = (kiss_fft_scalar)(fpr + s3r);
        i0[k] = (kiss_fft_scalar)(fpi + s3i);
        r2[k] = (kiss_fft_scalar)(fpr - s3r);
        i2[k] = (kiss_fft_scalar)(fpi - s3i);
        r1[k] = (kiss_fft_scalar)(s5r + s4i);
        i1[k] = (kiss_fft_scalar)(s5i - s4r);
        r3[k] = (kiss_fft_scalar)(s5r - s4i);
        i3[k] = (kiss_fft_scalar)(s5i + s4r);
    }
}

static inline void kf_bfly4_block_inv(
    kiss_fft_scalar * KF_RESTRICT r0,
    kiss_fft_scalar * KF_RESTRICT r1,
    kiss_fft_scalar * KF_RESTRICT r2,
    kiss_fft_scalar * KF_RESTRICT r3,
    kiss_fft_scalar * KF_RESTRICT i0,
    kiss_fft_scalar * KF_RESTRICT i1,
    kiss_fft_scalar * KF_RESTRICT i2,
    kiss_fft_scalar * KF_RESTRICT i3,
    const kiss_fft_scalar * KF_RESTRICT tw1_r,
    const kiss_fft_scalar * KF_RESTRICT tw1_i,
    const kiss_fft_scalar * KF_RESTRICT tw2_r,
    const kiss_fft_scalar * KF_RESTRICT tw2_i,
    const kiss_fft_scalar * KF_RESTRICT tw3_r,
    const kiss_fft_scalar * KF_RESTRICT tw3_i,
    int m)
{
    int k;
    for (k = 0; k < m; ++k) {
        const kiss_fft_scalar f0r = KF_FIXDIV_S(r0[k], 4);
        const kiss_fft_scalar f0i = KF_FIXDIV_S(i0[k], 4);
        const kiss_fft_scalar f1r = KF_FIXDIV_S(r1[k], 4);
        const kiss_fft_scalar f1i = KF_FIXDIV_S(i1[k], 4);
        const kiss_fft_scalar f2r = KF_FIXDIV_S(r2[k], 4);
        const kiss_fft_scalar f2i = KF_FIXDIV_S(i2[k], 4);
        const kiss_fft_scalar f3r = KF_FIXDIV_S(r3[k], 4);
        const kiss_fft_scalar f3i = KF_FIXDIV_S(i3[k], 4);
        const kiss_fft_scalar s0r = KF_CMUL_R(f1r, f1i, tw1_r[k], tw1_i[k]);
        const kiss_fft_scalar s0i = KF_CMUL_I(f1r, f1i, tw1_r[k], tw1_i[k]);
        const kiss_fft_scalar s1r = KF_CMUL_R(f2r, f2i, tw2_r[k], tw2_i[k]);
        const kiss_fft_scalar s1i = KF_CMUL_I(f2r, f2i, tw2_r[k], tw2_i[k]);
        const kiss_fft_scalar s2r = KF_CMUL_R(f3r, f3i, tw3_r[k], tw3_i[k]);
        const kiss_fft_scalar s2i = KF_CMUL_I(f3r, f3i, tw3_r[k], tw3_i[k]);
        const kiss_fft_scalar s5r = (kiss_fft_scalar)(f0r - s1r);
        const kiss_fft_scalar s5i = (kiss_fft_scalar)(f0i - s1i);
        const kiss_fft_scalar fpr = (kiss_fft_scalar)(f0r + s1r);
        const kiss_fft_scalar fpi = (kiss_fft_scalar)(f0i + s1i);
        const kiss_fft_scalar s3r = (kiss_fft_scalar)(s0r + s2r);
        const kiss_fft_scalar s3i = (kiss_fft_scalar)(s0i + s2i);
        const kiss_fft_scalar s4r = (kiss_fft_scalar)(s0r - s2r);
        const kiss_fft_scalar s4i = (kiss_fft_scalar)(s0i - s2i);
        r0[k] = (kiss_fft_scalar)(fpr + s3r);
        i0[k] = (kiss_fft_scalar)(fpi + s3i);
        r2[k] = (kiss_fft_scalar)(fpr - s3r);
        i2[k] = (kiss_fft_scalar)(fpi - s3i);
        r1[k] = (kiss_fft_scalar)(s5r - s4i);
        i1[k] = (kiss_fft_scalar)(s5i + s4r);
        r3[k] = (kiss_fft_scalar)(s5r + s4i);
        i3[k] = (kiss_fft_scalar)(s5i - s4r);
    }
}

static inline void kf_stage_bfly4(
    kiss_fft_scalar * KF_RESTRICT re,
    kiss_fft_scalar * KF_RESTRICT im,
    const kiss_fft_scalar * KF_RESTRICT tw_r,
    const kiss_fft_scalar * KF_RESTRICT tw_i,
    int n,
    int m,
    int inverse)
{
    int b;
    if (m == 1) {
        if (inverse) {
            for (b = 0; b < n; b += 4) {
                const kiss_fft_scalar f0r = KF_FIXDIV_S(re[b], 4);
                const kiss_fft_scalar f0i = KF_FIXDIV_S(im[b], 4);
                const kiss_fft_scalar s0r = KF_MUL_TW0(KF_FIXDIV_S(re[b + 1], 4));
                const kiss_fft_scalar s0i = KF_MUL_TW0(KF_FIXDIV_S(im[b + 1], 4));
                const kiss_fft_scalar s1r = KF_MUL_TW0(KF_FIXDIV_S(re[b + 2], 4));
                const kiss_fft_scalar s1i = KF_MUL_TW0(KF_FIXDIV_S(im[b + 2], 4));
                const kiss_fft_scalar s2r = KF_MUL_TW0(KF_FIXDIV_S(re[b + 3], 4));
                const kiss_fft_scalar s2i = KF_MUL_TW0(KF_FIXDIV_S(im[b + 3], 4));
                const kiss_fft_scalar s5r = (kiss_fft_scalar)(f0r - s1r);
                const kiss_fft_scalar s5i = (kiss_fft_scalar)(f0i - s1i);
                const kiss_fft_scalar fpr = (kiss_fft_scalar)(f0r + s1r);
                const kiss_fft_scalar fpi = (kiss_fft_scalar)(f0i + s1i);
                const kiss_fft_scalar s3r = (kiss_fft_scalar)(s0r + s2r);
                const kiss_fft_scalar s3i = (kiss_fft_scalar)(s0i + s2i);
                const kiss_fft_scalar s4r = (kiss_fft_scalar)(s0r - s2r);
                const kiss_fft_scalar s4i = (kiss_fft_scalar)(s0i - s2i);
                re[b]     = (kiss_fft_scalar)(fpr + s3r);
                im[b]     = (kiss_fft_scalar)(fpi + s3i);
                re[b + 2] = (kiss_fft_scalar)(fpr - s3r);
                im[b + 2] = (kiss_fft_scalar)(fpi - s3i);
                re[b + 1] = (kiss_fft_scalar)(s5r - s4i);
                im[b + 1] = (kiss_fft_scalar)(s5i + s4r);
                re[b + 3] = (kiss_fft_scalar)(s5r + s4i);
                im[b + 3] = (kiss_fft_scalar)(s5i - s4r);
            }
        } else {
            for (b = 0; b < n; b += 4) {
                const kiss_fft_scalar f0r = KF_FIXDIV_S(re[b], 4);
                const kiss_fft_scalar f0i = KF_FIXDIV_S(im[b], 4);
                const kiss_fft_scalar s0r = KF_MUL_TW0(KF_FIXDIV_S(re[b + 1], 4));
                const kiss_fft_scalar s0i = KF_MUL_TW0(KF_FIXDIV_S(im[b + 1], 4));
                const kiss_fft_scalar s1r = KF_MUL_TW0(KF_FIXDIV_S(re[b + 2], 4));
                const kiss_fft_scalar s1i = KF_MUL_TW0(KF_FIXDIV_S(im[b + 2], 4));
                const kiss_fft_scalar s2r = KF_MUL_TW0(KF_FIXDIV_S(re[b + 3], 4));
                const kiss_fft_scalar s2i = KF_MUL_TW0(KF_FIXDIV_S(im[b + 3], 4));
                const kiss_fft_scalar s5r = (kiss_fft_scalar)(f0r - s1r);
                const kiss_fft_scalar s5i = (kiss_fft_scalar)(f0i - s1i);
                const kiss_fft_scalar fpr = (kiss_fft_scalar)(f0r + s1r);
                const kiss_fft_scalar fpi = (kiss_fft_scalar)(f0i + s1i);
                const kiss_fft_scalar s3r = (kiss_fft_scalar)(s0r + s2r);
                const kiss_fft_scalar s3i = (kiss_fft_scalar)(s0i + s2i);
                const kiss_fft_scalar s4r = (kiss_fft_scalar)(s0r - s2r);
                const kiss_fft_scalar s4i = (kiss_fft_scalar)(s0i - s2i);
                re[b]     = (kiss_fft_scalar)(fpr + s3r);
                im[b]     = (kiss_fft_scalar)(fpi + s3i);
                re[b + 2] = (kiss_fft_scalar)(fpr - s3r);
                im[b + 2] = (kiss_fft_scalar)(fpi - s3i);
                re[b + 1] = (kiss_fft_scalar)(s5r + s4i);
                im[b + 1] = (kiss_fft_scalar)(s5i - s4r);
                re[b + 3] = (kiss_fft_scalar)(s5r - s4i);
                im[b + 3] = (kiss_fft_scalar)(s5i + s4r);
            }
        }
        return;
    }
    if (m == 4) {
        const kiss_fft_scalar *tw1_r = tw_r;
        const kiss_fft_scalar *tw1_i = tw_i;
        const kiss_fft_scalar *tw2_r = tw_r + 4;
        const kiss_fft_scalar *tw2_i = tw_i + 4;
        const kiss_fft_scalar *tw3_r = tw_r + 8;
        const kiss_fft_scalar *tw3_i = tw_i + 8;
        if (inverse) {
            for (b = 0; b < n; b += 16) {
                kf_bfly4_block_inv(
                    re + b, re + b + 4, re + b + 8, re + b + 12,
                    im + b, im + b + 4, im + b + 8, im + b + 12,
                    tw1_r, tw1_i, tw2_r, tw2_i, tw3_r, tw3_i, 4);
            }
        } else {
            for (b = 0; b < n; b += 16) {
                kf_bfly4_block_fwd(
                    re + b, re + b + 4, re + b + 8, re + b + 12,
                    im + b, im + b + 4, im + b + 8, im + b + 12,
                    tw1_r, tw1_i, tw2_r, tw2_i, tw3_r, tw3_i, 4);
            }
        }
        return;
    }
    {
        const kiss_fft_scalar *tw1_r = tw_r;
        const kiss_fft_scalar *tw1_i = tw_i;
        const kiss_fft_scalar *tw2_r = tw_r + m;
        const kiss_fft_scalar *tw2_i = tw_i + m;
        const kiss_fft_scalar *tw3_r = tw_r + 2 * m;
        const kiss_fft_scalar *tw3_i = tw_i + 2 * m;
        const int step = 4 * m;
        const int m2 = 2 * m;
        const int m3 = 3 * m;
        if (inverse) {
            for (b = 0; b < n; b += step) {
                kf_bfly4_block_inv(
                    re + b, re + b + m, re + b + m2, re + b + m3,
                    im + b, im + b + m, im + b + m2, im + b + m3,
                    tw1_r, tw1_i, tw2_r, tw2_i, tw3_r, tw3_i, m);
            }
        } else {
            for (b = 0; b < n; b += step) {
                kf_bfly4_block_fwd(
                    re + b, re + b + m, re + b + m2, re + b + m3,
                    im + b, im + b + m, im + b + m2, im + b + m3,
                    tw1_r, tw1_i, tw2_r, tw2_i, tw3_r, tw3_i, m);
            }
        }
    }
}

static inline void kf_bfly5_block(
    kiss_fft_scalar * KF_RESTRICT r0,
    kiss_fft_scalar * KF_RESTRICT r1,
    kiss_fft_scalar * KF_RESTRICT r2,
    kiss_fft_scalar * KF_RESTRICT r3,
    kiss_fft_scalar * KF_RESTRICT r4,
    kiss_fft_scalar * KF_RESTRICT i0,
    kiss_fft_scalar * KF_RESTRICT i1,
    kiss_fft_scalar * KF_RESTRICT i2,
    kiss_fft_scalar * KF_RESTRICT i3,
    kiss_fft_scalar * KF_RESTRICT i4,
    const kiss_fft_scalar * KF_RESTRICT tw1_r,
    const kiss_fft_scalar * KF_RESTRICT tw1_i,
    const kiss_fft_scalar * KF_RESTRICT tw2_r,
    const kiss_fft_scalar * KF_RESTRICT tw2_i,
    const kiss_fft_scalar * KF_RESTRICT tw3_r,
    const kiss_fft_scalar * KF_RESTRICT tw3_i,
    const kiss_fft_scalar * KF_RESTRICT tw4_r,
    const kiss_fft_scalar * KF_RESTRICT tw4_i,
    kiss_fft_scalar yar,
    kiss_fft_scalar yai,
    kiss_fft_scalar ybr,
    kiss_fft_scalar ybi,
    int m)
{
    int k;
    for (k = 0; k < m; ++k) {
        const kiss_fft_scalar f0r = KF_FIXDIV_S(r0[k], 5);
        const kiss_fft_scalar f0i = KF_FIXDIV_S(i0[k], 5);
        const kiss_fft_scalar f1r = KF_FIXDIV_S(r1[k], 5);
        const kiss_fft_scalar f1i = KF_FIXDIV_S(i1[k], 5);
        const kiss_fft_scalar f2r = KF_FIXDIV_S(r2[k], 5);
        const kiss_fft_scalar f2i = KF_FIXDIV_S(i2[k], 5);
        const kiss_fft_scalar f3r = KF_FIXDIV_S(r3[k], 5);
        const kiss_fft_scalar f3i = KF_FIXDIV_S(i3[k], 5);
        const kiss_fft_scalar f4r = KF_FIXDIV_S(r4[k], 5);
        const kiss_fft_scalar f4i = KF_FIXDIV_S(i4[k], 5);

        const kiss_fft_scalar s1r = KF_CMUL_R(f1r, f1i, tw1_r[k], tw1_i[k]);
        const kiss_fft_scalar s1i = KF_CMUL_I(f1r, f1i, tw1_r[k], tw1_i[k]);
        const kiss_fft_scalar s2r = KF_CMUL_R(f2r, f2i, tw2_r[k], tw2_i[k]);
        const kiss_fft_scalar s2i = KF_CMUL_I(f2r, f2i, tw2_r[k], tw2_i[k]);
        const kiss_fft_scalar s3r = KF_CMUL_R(f3r, f3i, tw3_r[k], tw3_i[k]);
        const kiss_fft_scalar s3i = KF_CMUL_I(f3r, f3i, tw3_r[k], tw3_i[k]);
        const kiss_fft_scalar s4r = KF_CMUL_R(f4r, f4i, tw4_r[k], tw4_i[k]);
        const kiss_fft_scalar s4i = KF_CMUL_I(f4r, f4i, tw4_r[k], tw4_i[k]);

        const kiss_fft_scalar s7r  = (kiss_fft_scalar)(s1r + s4r);
        const kiss_fft_scalar s7i  = (kiss_fft_scalar)(s1i + s4i);
        const kiss_fft_scalar s10r = (kiss_fft_scalar)(s1r - s4r);
        const kiss_fft_scalar s10i = (kiss_fft_scalar)(s1i - s4i);
        const kiss_fft_scalar s8r  = (kiss_fft_scalar)(s2r + s3r);
        const kiss_fft_scalar s8i  = (kiss_fft_scalar)(s2i + s3i);
        const kiss_fft_scalar s9r  = (kiss_fft_scalar)(s2r - s3r);
        const kiss_fft_scalar s9i  = (kiss_fft_scalar)(s2i - s3i);

        r0[k] = (kiss_fft_scalar)(f0r + (kiss_fft_scalar)(s7r + s8r));
        i0[k] = (kiss_fft_scalar)(f0i + (kiss_fft_scalar)(s7i + s8i));

        {
            const kiss_fft_scalar s5r = (kiss_fft_scalar)((kiss_fft_scalar)(f0r + S_MUL(s7r, yar)) + S_MUL(s8r, ybr));
            const kiss_fft_scalar s5i = (kiss_fft_scalar)((kiss_fft_scalar)(f0i + S_MUL(s7i, yar)) + S_MUL(s8i, ybr));
            const kiss_fft_scalar s6r = (kiss_fft_scalar)(S_MUL(s10i, yai) + S_MUL(s9i, ybi));
            const kiss_fft_scalar s6i = (kiss_fft_scalar)((kiss_fft_scalar)(-S_MUL(s10r, yai)) - S_MUL(s9r, ybi));
            r1[k] = (kiss_fft_scalar)(s5r - s6r);
            i1[k] = (kiss_fft_scalar)(s5i - s6i);
            r4[k] = (kiss_fft_scalar)(s5r + s6r);
            i4[k] = (kiss_fft_scalar)(s5i + s6i);
        }
        {
            const kiss_fft_scalar s11r = (kiss_fft_scalar)((kiss_fft_scalar)(f0r + S_MUL(s7r, ybr)) + S_MUL(s8r, yar));
            const kiss_fft_scalar s11i = (kiss_fft_scalar)((kiss_fft_scalar)(f0i + S_MUL(s7i, ybr)) + S_MUL(s8i, yar));
            const kiss_fft_scalar s12r = (kiss_fft_scalar)((kiss_fft_scalar)(-S_MUL(s10i, ybi)) + S_MUL(s9i, yai));
            const kiss_fft_scalar s12i = (kiss_fft_scalar)(S_MUL(s10r, ybi) - S_MUL(s9r, yai));
            r2[k] = (kiss_fft_scalar)(s11r + s12r);
            i2[k] = (kiss_fft_scalar)(s11i + s12i);
            r3[k] = (kiss_fft_scalar)(s11r - s12r);
            i3[k] = (kiss_fft_scalar)(s11i - s12i);
        }
    }
}

static inline void kf_stage_bfly5(
    kiss_fft_scalar * KF_RESTRICT re,
    kiss_fft_scalar * KF_RESTRICT im,
    const kiss_fft_scalar * KF_RESTRICT tw_r,
    const kiss_fft_scalar * KF_RESTRICT tw_i,
    kiss_fft_scalar yar,
    kiss_fft_scalar yai,
    kiss_fft_scalar ybr,
    kiss_fft_scalar ybi,
    int n,
    int m)
{
    const kiss_fft_scalar *tw1_r = tw_r;
    const kiss_fft_scalar *tw1_i = tw_i;
    const kiss_fft_scalar *tw2_r = tw_r + m;
    const kiss_fft_scalar *tw2_i = tw_i + m;
    const kiss_fft_scalar *tw3_r = tw_r + 2 * m;
    const kiss_fft_scalar *tw3_i = tw_i + 2 * m;
    const kiss_fft_scalar *tw4_r = tw_r + 3 * m;
    const kiss_fft_scalar *tw4_i = tw_i + 3 * m;
    const int step = 5 * m;
    const int m2 = 2 * m;
    const int m3 = 3 * m;
    const int m4 = 4 * m;
    int b;
    for (b = 0; b < n; b += step) {
        kf_bfly5_block(
            re + b, re + b + m, re + b + m2, re + b + m3, re + b + m4,
            im + b, im + b + m, im + b + m2, im + b + m3, im + b + m4,
            tw1_r, tw1_i, tw2_r, tw2_i, tw3_r, tw3_i, tw4_r, tw4_i,
            yar, yai, ybr, ybi, m);
    }
}

static inline void kf_stage_bfly_generic(
    kiss_fft_scalar * KF_RESTRICT re,
    kiss_fft_scalar * KF_RESTRICT im,
    const kiss_fft_cpx * KF_RESTRICT twiddles,
    int norig,
    int fstride,
    int m,
    int p)
{
    kiss_fft_scalar stack_r[64];
    kiss_fft_scalar stack_i[64];
    kiss_fft_scalar *scr_r = stack_r;
    kiss_fft_scalar *scr_i = stack_i;
    kiss_fft_scalar *heap_scr = NULL;
    const int step = p * m;
    int b;

    if (p > 64) {
        heap_scr = (kiss_fft_scalar *)KISS_FFT_TMP_ALLOC(sizeof(kiss_fft_scalar) * 2 * (size_t)p);
        if (heap_scr == NULL) {
            KISS_FFT_ERROR("Memory allocation failed.");
            return;
        }
        scr_r = heap_scr;
        scr_i = heap_scr + p;
    }

    for (b = 0; b < norig; b += step) {
        kiss_fft_scalar *rb = re + b;
        kiss_fft_scalar *ib = im + b;
        int u;
        for (u = 0; u < m; ++u) {
            int k = u;
            int q1;
            for (q1 = 0; q1 < p; ++q1) {
                scr_r[q1] = KF_FIXDIV_S(rb[k], p);
                scr_i[q1] = KF_FIXDIV_S(ib[k], p);
                k += m;
            }
            k = u;
            for (q1 = 0; q1 < p; ++q1) {
                int twidx = 0;
                const int dtw = fstride * k;
                kiss_fft_scalar acc_r = scr_r[0];
                kiss_fft_scalar acc_i = scr_i[0];
                int q;
                for (q = 1; q < p; ++q) {
                    twidx += dtw;
                    if (twidx >= norig)
                        twidx -= norig;
                    acc_r = (kiss_fft_scalar)(acc_r + KF_CMUL_R(scr_r[q], scr_i[q], twiddles[twidx].r, twiddles[twidx].i));
                    acc_i = (kiss_fft_scalar)(acc_i + KF_CMUL_I(scr_r[q], scr_i[q], twiddles[twidx].r, twiddles[twidx].i));
                }
                rb[k] = acc_r;
                ib[k] = acc_i;
                k += m;
            }
        }
    }

    if (heap_scr != NULL) {
        KISS_FFT_TMP_FREE(heap_scr);
    }
}

static inline void kf_opt_run_stages(
    const struct kiss_fft_state *st,
    kiss_fft_scalar * KF_RESTRICT re,
    kiss_fft_scalar * KF_RESTRICT im,
    int start_stage)
{
    const int n = st->nfft;
    const int nstages = st->nstages;
    int s;
    for (s = start_stage; s < nstages; ++s) {
        const int p = st->stage_p[s];
        const int m = st->stage_m[s];
        const int fstride = st->stage_fstride[s];
        const int off = st->stage_tw_off[s];
        switch (p) {
            case 2:
                kf_stage_bfly2(re, im, st->opt_tw_re + off, st->opt_tw_im + off, n, m);
                break;
            case 3:
                kf_stage_bfly3(re, im, st->opt_tw_re + off, st->opt_tw_im + off,
                               st->twiddles[fstride * m].i, n, m);
                break;
            case 4:
                kf_stage_bfly4(re, im, st->opt_tw_re + off, st->opt_tw_im + off,
                               n, m, st->inverse);
                break;
            case 5: {
                const kiss_fft_cpx ya = st->twiddles[fstride * m];
                const kiss_fft_cpx yb = st->twiddles[fstride * 2 * m];
                kf_stage_bfly5(re, im, st->opt_tw_re + off, st->opt_tw_im + off,
                               ya.r, ya.i, yb.r, yb.i, n, m);
                break;
            }
            default:
                kf_stage_bfly_generic(re, im, st->twiddles, n, fstride, m, p);
                break;
        }
    }
}

/* Gather permuted complex input into SoA re/im, fusing the first stage when
 * m == 1 and p is 4 or 2 for floating-point builds (where twiddle[0] == (1,0)
 * eliminates all stage-0 multiplications). Fixed-point builds keep stage 0
 * separate so its contiguous SoA loop can auto-vectorize the scaling multiplies.
 * Returns the index of the next stage to run. */
static inline int kf_opt_gather_cpx(
    const struct kiss_fft_state *st,
    const kiss_fft_cpx * KF_RESTRICT fin,
    int in_stride,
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
        if (in_stride == 1) {
            const int q = n >> 2;
            const int q2 = 2 * q;
            const int q3 = 3 * q;
            if (st->inverse) {
                for (b = 0; b < n; b += 4) {
                    const kiss_fft_cpx *base = fin + perm[b];
                    const kiss_fft_scalar f0r = base[0].r,  f0i = base[0].i;
                    const kiss_fft_scalar s0r = base[q].r,  s0i = base[q].i;
                    const kiss_fft_scalar s1r = base[q2].r, s1i = base[q2].i;
                    const kiss_fft_scalar s2r = base[q3].r, s2i = base[q3].i;
                    const kiss_fft_scalar s5r = f0r - s1r, s5i = f0i - s1i;
                    const kiss_fft_scalar fpr = f0r + s1r, fpi = f0i + s1i;
                    const kiss_fft_scalar s3r = s0r + s2r, s3i = s0i + s2i;
                    const kiss_fft_scalar s4r = s0r - s2r, s4i = s0i - s2i;
                    re[b]     = fpr + s3r; im[b]     = fpi + s3i;
                    re[b + 2] = fpr - s3r; im[b + 2] = fpi - s3i;
                    re[b + 1] = s5r - s4i; im[b + 1] = s5i + s4r;
                    re[b + 3] = s5r + s4i; im[b + 3] = s5i - s4r;
                }
            } else {
                for (b = 0; b < n; b += 4) {
                    const kiss_fft_cpx *base = fin + perm[b];
                    const kiss_fft_scalar f0r = base[0].r,  f0i = base[0].i;
                    const kiss_fft_scalar s0r = base[q].r,  s0i = base[q].i;
                    const kiss_fft_scalar s1r = base[q2].r, s1i = base[q2].i;
                    const kiss_fft_scalar s2r = base[q3].r, s2i = base[q3].i;
                    const kiss_fft_scalar s5r = f0r - s1r, s5i = f0i - s1i;
                    const kiss_fft_scalar fpr = f0r + s1r, fpi = f0i + s1i;
                    const kiss_fft_scalar s3r = s0r + s2r, s3i = s0i + s2i;
                    const kiss_fft_scalar s4r = s0r - s2r, s4i = s0i - s2i;
                    re[b]     = fpr + s3r; im[b]     = fpi + s3i;
                    re[b + 2] = fpr - s3r; im[b + 2] = fpi - s3i;
                    re[b + 1] = s5r + s4i; im[b + 1] = s5i - s4r;
                    re[b + 3] = s5r - s4i; im[b + 3] = s5i + s4r;
                }
            }
        } else {
            const ptrdiff_t q = (ptrdiff_t)(n >> 2) * (ptrdiff_t)in_stride;
            const ptrdiff_t q2 = 2 * q;
            const ptrdiff_t q3 = 3 * q;
            if (st->inverse) {
                for (b = 0; b < n; b += 4) {
                    const kiss_fft_cpx *base = fin + (ptrdiff_t)perm[b] * (ptrdiff_t)in_stride;
                    const kiss_fft_scalar f0r = base[0].r,  f0i = base[0].i;
                    const kiss_fft_scalar s0r = base[q].r,  s0i = base[q].i;
                    const kiss_fft_scalar s1r = base[q2].r, s1i = base[q2].i;
                    const kiss_fft_scalar s2r = base[q3].r, s2i = base[q3].i;
                    const kiss_fft_scalar s5r = f0r - s1r, s5i = f0i - s1i;
                    const kiss_fft_scalar fpr = f0r + s1r, fpi = f0i + s1i;
                    const kiss_fft_scalar s3r = s0r + s2r, s3i = s0i + s2i;
                    const kiss_fft_scalar s4r = s0r - s2r, s4i = s0i - s2i;
                    re[b]     = fpr + s3r; im[b]     = fpi + s3i;
                    re[b + 2] = fpr - s3r; im[b + 2] = fpi - s3i;
                    re[b + 1] = s5r - s4i; im[b + 1] = s5i + s4r;
                    re[b + 3] = s5r + s4i; im[b + 3] = s5i - s4r;
                }
            } else {
                for (b = 0; b < n; b += 4) {
                    const kiss_fft_cpx *base = fin + (ptrdiff_t)perm[b] * (ptrdiff_t)in_stride;
                    const kiss_fft_scalar f0r = base[0].r,  f0i = base[0].i;
                    const kiss_fft_scalar s0r = base[q].r,  s0i = base[q].i;
                    const kiss_fft_scalar s1r = base[q2].r, s1i = base[q2].i;
                    const kiss_fft_scalar s2r = base[q3].r, s2i = base[q3].i;
                    const kiss_fft_scalar s5r = f0r - s1r, s5i = f0i - s1i;
                    const kiss_fft_scalar fpr = f0r + s1r, fpi = f0i + s1i;
                    const kiss_fft_scalar s3r = s0r + s2r, s3i = s0i + s2i;
                    const kiss_fft_scalar s4r = s0r - s2r, s4i = s0i - s2i;
                    re[b]     = fpr + s3r; im[b]     = fpi + s3i;
                    re[b + 2] = fpr - s3r; im[b + 2] = fpi - s3i;
                    re[b + 1] = s5r + s4i; im[b + 1] = s5i - s4r;
                    re[b + 3] = s5r - s4i; im[b + 3] = s5i + s4r;
                }
            }
        }
        return 1;
    }

    if (m0 == 1 && p0 == 2) {
        if (in_stride == 1) {
            const int q = n >> 1;
            for (b = 0; b < n; b += 2) {
                const kiss_fft_cpx *base = fin + perm[b];
                const kiss_fft_scalar f0r = base[0].r, f0i = base[0].i;
                const kiss_fft_scalar tr  = base[q].r, ti  = base[q].i;
                re[b]     = f0r + tr; im[b]     = f0i + ti;
                re[b + 1] = f0r - tr; im[b + 1] = f0i - ti;
            }
        } else {
            const ptrdiff_t q = (ptrdiff_t)(n >> 1) * (ptrdiff_t)in_stride;
            for (b = 0; b < n; b += 2) {
                const kiss_fft_cpx *base = fin + (ptrdiff_t)perm[b] * (ptrdiff_t)in_stride;
                const kiss_fft_scalar f0r = base[0].r, f0i = base[0].i;
                const kiss_fft_scalar tr  = base[q].r, ti  = base[q].i;
                re[b]     = f0r + tr; im[b]     = f0i + ti;
                re[b + 1] = f0r - tr; im[b + 1] = f0i - ti;
            }
        }
        return 1;
    }
#endif

    if (in_stride == 1) {
        for (b = 0; b < n; ++b) {
            const int src = perm[b];
            re[b] = fin[src].r;
            im[b] = fin[src].i;
        }
    } else {
        for (b = 0; b < n; ++b) {
            const ptrdiff_t src = (ptrdiff_t)perm[b] * (ptrdiff_t)in_stride;
            re[b] = fin[src].r;
            im[b] = fin[src].i;
        }
    }
    return 0;
}

/* Gather permuted split-SoA input (in_r, in_i) with given stride into SoA
 * (re, im), fusing stage 0 when m == 1 and p is 4 or 2 (floating-point). */
static inline int kf_opt_gather_soa(
    const struct kiss_fft_state *st,
    const kiss_fft_scalar * KF_RESTRICT in_r,
    const kiss_fft_scalar * KF_RESTRICT in_i,
    int in_stride,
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
        const ptrdiff_t q = (ptrdiff_t)(n >> 2) * (ptrdiff_t)in_stride;
        const ptrdiff_t q2 = 2 * q;
        const ptrdiff_t q3 = 3 * q;
        if (st->inverse) {
            for (b = 0; b < n; b += 4) {
                const ptrdiff_t off = (ptrdiff_t)perm[b] * (ptrdiff_t)in_stride;
                const kiss_fft_scalar f0r = in_r[off],      f0i = in_i[off];
                const kiss_fft_scalar s0r = in_r[off + q],  s0i = in_i[off + q];
                const kiss_fft_scalar s1r = in_r[off + q2], s1i = in_i[off + q2];
                const kiss_fft_scalar s2r = in_r[off + q3], s2i = in_i[off + q3];
                const kiss_fft_scalar s5r = f0r - s1r, s5i = f0i - s1i;
                const kiss_fft_scalar fpr = f0r + s1r, fpi = f0i + s1i;
                const kiss_fft_scalar s3r = s0r + s2r, s3i = s0i + s2i;
                const kiss_fft_scalar s4r = s0r - s2r, s4i = s0i - s2i;
                re[b]     = fpr + s3r; im[b]     = fpi + s3i;
                re[b + 2] = fpr - s3r; im[b + 2] = fpi - s3i;
                re[b + 1] = s5r - s4i; im[b + 1] = s5i + s4r;
                re[b + 3] = s5r + s4i; im[b + 3] = s5i - s4r;
            }
        } else {
            for (b = 0; b < n; b += 4) {
                const ptrdiff_t off = (ptrdiff_t)perm[b] * (ptrdiff_t)in_stride;
                const kiss_fft_scalar f0r = in_r[off],      f0i = in_i[off];
                const kiss_fft_scalar s0r = in_r[off + q],  s0i = in_i[off + q];
                const kiss_fft_scalar s1r = in_r[off + q2], s1i = in_i[off + q2];
                const kiss_fft_scalar s2r = in_r[off + q3], s2i = in_i[off + q3];
                const kiss_fft_scalar s5r = f0r - s1r, s5i = f0i - s1i;
                const kiss_fft_scalar fpr = f0r + s1r, fpi = f0i + s1i;
                const kiss_fft_scalar s3r = s0r + s2r, s3i = s0i + s2i;
                const kiss_fft_scalar s4r = s0r - s2r, s4i = s0i - s2i;
                re[b]     = fpr + s3r; im[b]     = fpi + s3i;
                re[b + 2] = fpr - s3r; im[b + 2] = fpi - s3i;
                re[b + 1] = s5r + s4i; im[b + 1] = s5i - s4r;
                re[b + 3] = s5r - s4i; im[b + 3] = s5i + s4r;
            }
        }
        return 1;
    }

    if (m0 == 1 && p0 == 2) {
        const ptrdiff_t q = (ptrdiff_t)(n >> 1) * (ptrdiff_t)in_stride;
        for (b = 0; b < n; b += 2) {
            const ptrdiff_t off = (ptrdiff_t)perm[b] * (ptrdiff_t)in_stride;
            const kiss_fft_scalar f0r = in_r[off],     f0i = in_i[off];
            const kiss_fft_scalar tr  = in_r[off + q], ti  = in_i[off + q];
            re[b]     = f0r + tr; im[b]     = f0i + ti;
            re[b + 1] = f0r - tr; im[b + 1] = f0i - ti;
        }
        return 1;
    }
#endif

    if (in_stride == 1) {
        for (b = 0; b < n; ++b) {
            const int src = perm[b];
            re[b] = in_r[src];
            im[b] = in_i[src];
        }
    } else {
        for (b = 0; b < n; ++b) {
            const ptrdiff_t src = (ptrdiff_t)perm[b] * (ptrdiff_t)in_stride;
            re[b] = in_r[src];
            im[b] = in_i[src];
        }
    }
    return 0;
}

#endif /* KISS_FFT_HAVE_OPT */

#endif /* _kiss_fft_guts_h */

