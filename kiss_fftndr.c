/*
 *  Copyright (c) 2003-2004, Mark Borgerding. All rights reserved.
 *  This file is part of KISS FFT - https://github.com/mborgerding/kissfft
 *
 *  SPDX-License-Identifier: BSD-3-Clause
 *  See COPYING file for more information.
 */

#include "kiss_fftndr.h"
#include "_kiss_fft_guts.h"
#define MAX(x,y) ( ( (x)<(y) )?(y):(x) )
#define KF_NDR_TILE 8
#define KF_NDR_TILE_MIN 16384

struct kiss_fftndr_state
{
    int dimReal;
    size_t dimOther;
    size_t strip_rows;
    kiss_fftr_cfg cfg_r;
    kiss_fftnd_cfg cfg_nd;
    void * tmpbuf;
};

static size_t prod(const int *dims, int ndims)
{
    size_t x=1;
    while (ndims--) {
        if (*dims > 0 && x > (size_t)-1 / (size_t)*dims)
            return (size_t)-1; /* overflow: saturate so the size check below fails */
        x *= *dims++;
    }
    return x;
}

/* Gather cn (<= KF_NDR_TILE) adjacent columns starting at c0 from a rows x cols
 * matrix into cn contiguous rows of length rows in dst. The padded local tile
 * turns both reads and writes into unit-stride bursts and avoids 4 KB cache-set
 * aliasing on power-of-two strides. */
static void kf_ndr_gather_strip(kiss_fft_cpx *dst, const kiss_fft_cpx *src,
                                size_t rows, size_t cols, size_t c0, size_t cn)
{
    kiss_fft_cpx blk[KF_NDR_TILE][KF_NDR_TILE + 1];
    size_t r0, r, c;
    for (r0 = 0; r0 < rows; r0 += KF_NDR_TILE) {
        size_t rn = (rows - r0 < KF_NDR_TILE) ? (rows - r0) : KF_NDR_TILE;
        for (r = 0; r < rn; ++r) {
            const kiss_fft_cpx *srow = src + (r0 + r) * cols + c0;
            for (c = 0; c < cn; ++c)
                blk[c][r] = srow[c];
        }
        for (c = 0; c < cn; ++c) {
            kiss_fft_cpx *drow = dst + c * rows + r0;
            for (r = 0; r < rn; ++r)
                drow[r] = blk[c][r];
        }
    }
}

static void kf_ndr_transpose(kiss_fft_cpx *dst, const kiss_fft_cpx *src,
                             size_t rows, size_t cols)
{
    size_t c0;
    for (c0 = 0; c0 < cols; c0 += KF_NDR_TILE) {
        size_t cn = (cols - c0 < KF_NDR_TILE) ? (cols - c0) : KF_NDR_TILE;
        kf_ndr_gather_strip(dst + c0 * rows, src, rows, cols, c0, cn);
    }
}

kiss_fftndr_cfg kiss_fftndr_alloc(const int *dims,int ndims,int inverse_fft,void*mem,size_t*lenmem)
{
    KISS_FFT_ALIGN_CHECK(mem)

    kiss_fftndr_cfg st = NULL;
    size_t nr=0 , nd=0,ntmp=0;
    int dimReal = dims[ndims-1];
    size_t dimOther = prod(dims,ndims-1);
    size_t nrbins = (size_t)dimReal / 2 + 1;
    size_t strip_rows = 1;
    size_t tmp1_cpx;
    size_t memneeded;
    char * ptr = NULL;

    (void)kiss_fftr_alloc(dimReal,inverse_fft,NULL,&nr);
    if (nr == 0)
        return NULL; /* dimReal not supported by kiss_fftr (e.g. odd) */

    /* check for overflow: the buffers below need about 2*dimOther*(dimReal+2) scalars; keep a 2x margin */
    /* kiss_fftnd counts the other dimensions in an int */
    if (dimOther > INT_MAX || dimOther > (size_t)-1 / 4 / sizeof(kiss_fft_scalar) / ((size_t)dimReal + 2)) {
        if (lenmem!=NULL)
            *lenmem = (size_t)(-1);
        return NULL;
    }
    (void)kiss_fftnd_alloc(dims,ndims-1,inverse_fft,NULL,&nd);
    if (inverse_fft && dimOther > 1 && dimOther * nrbins >= KF_NDR_TILE_MIN)
        strip_rows = (dimOther < KF_NDR_TILE) ? dimOther : KF_NDR_TILE;
    tmp1_cpx = MAX(dimOther, strip_rows * nrbins);
    ntmp =
        tmp1_cpx * sizeof(kiss_fft_cpx)  // freq buffer for one pass (or strip of rows in inverse)
        + dimOther * nrbins * sizeof(kiss_fft_cpx);  // large enough to hold entire input in case of in-place

    memneeded = KISS_FFT_PACK_SIZE_UP(sizeof( struct kiss_fftndr_state )) + KISS_FFT_PACK_SIZE_UP(nr) + KISS_FFT_PACK_SIZE_UP(nd) + KISS_FFT_PACK_SIZE_UP(ntmp);

    if (lenmem==NULL) {
        ptr = (char*) KISS_FFT_MALLOC(memneeded);
    }else{
        if (*lenmem >= memneeded)
            ptr = (char *)mem;
        *lenmem = memneeded;
    }
    if (ptr==NULL)
        return NULL;

    st = (kiss_fftndr_cfg) ptr;
    memset( st , 0 , memneeded);
    ptr += KISS_FFT_PACK_SIZE_UP(sizeof(struct kiss_fftndr_state));

    st->dimReal = dimReal;
    st->dimOther = dimOther;
    st->strip_rows = strip_rows;
    st->cfg_r = kiss_fftr_alloc( dimReal,inverse_fft,ptr,&nr);
    ptr += KISS_FFT_PACK_SIZE_UP(nr);
    st->cfg_nd = kiss_fftnd_alloc(dims,ndims-1,inverse_fft, ptr,&nd);
    ptr += KISS_FFT_PACK_SIZE_UP(nd);
    st->tmpbuf = ptr;

    return st;
}

void kiss_fftndr(kiss_fftndr_cfg st,const kiss_fft_scalar *timedata,kiss_fft_cpx *freqdata)
{
    size_t k1,k2;
    size_t dimReal = (size_t)st->dimReal;
    size_t dimOther = st->dimOther;
    size_t nrbins = dimReal/2+1;

    kiss_fft_cpx * tmp1 = (kiss_fft_cpx*)st->tmpbuf;
    kiss_fft_cpx * tmp2 = tmp1 + MAX(st->strip_rows * nrbins, dimOther);

    if (dimOther == 1) {
        kiss_fftr(st->cfg_r, timedata, freqdata);
        return;
    }

    if (dimOther * nrbins >= KF_NDR_TILE_MIN) {
        /* Write real-FFT rows contiguously into tmp2 so timedata is no longer
         * read once Pass 1 finishes (safe for in-place calls), then tile-transpose
         * between tmp2 and freqdata around the contiguous outer-dimension FFTs. */
        for (k1=0;k1<dimOther;++k1)
            kiss_fftr(st->cfg_r, timedata + k1*dimReal, tmp2 + k1*nrbins);

        kf_ndr_transpose(freqdata, tmp2, dimOther, nrbins);

        for (k2=0;k2<nrbins;++k2)
            kiss_fftnd(st->cfg_nd, freqdata + k2*dimOther, tmp2 + k2*dimOther);

        kf_ndr_transpose(freqdata, tmp2, nrbins, dimOther);
        return;
    }

    // timedata is N0 x N1 x ... x Nk real

    // take a real chunk of data, fft it and place the output at correct intervals
    for (k1=0;k1<dimOther;++k1) {
        kiss_fftr( st->cfg_r, timedata + k1*dimReal , tmp1 ); // tmp1 now holds nrbins complex points
        for (k2=0;k2<nrbins;++k2)
           tmp2[ k2*dimOther+k1 ] = tmp1[k2];
    }

    for (k2=0;k2<nrbins;++k2) {
        kiss_fftnd(st->cfg_nd, tmp2+k2*dimOther, tmp1);  // tmp1 now holds dimOther complex points
        for (k1=0;k1<dimOther;++k1)
            freqdata[ k1*(nrbins) + k2] = tmp1[k1];
    }
}

void kiss_fftndri(kiss_fftndr_cfg st,const kiss_fft_cpx *freqdata,kiss_fft_scalar *timedata)
{
    size_t k1,k2;
    size_t dimReal = (size_t)st->dimReal;
    size_t dimOther = st->dimOther;
    size_t nrbins = dimReal/2+1;
    kiss_fft_cpx * tmp1 = (kiss_fft_cpx*)st->tmpbuf;
    kiss_fft_cpx * tmp2 = tmp1 + MAX(st->strip_rows * nrbins, dimOther);

    if (dimOther == 1) {
        kiss_fftri(st->cfg_r, freqdata, timedata);
        return;
    }

    if (st->strip_rows > 1) {
        kf_ndr_transpose(tmp2, freqdata, dimOther, nrbins);

        for (k2=0;k2<nrbins;++k2)
            kiss_fftnd(st->cfg_nd, tmp2 + k2*dimOther, tmp2 + k2*dimOther);

        for (k1=0;k1<dimOther;k1+=st->strip_rows) {
            size_t cn = (dimOther - k1 < st->strip_rows) ? (dimOther - k1) : st->strip_rows;
            size_t c;
            kf_ndr_gather_strip(tmp1, tmp2, nrbins, dimOther, k1, cn);
            for (c=0;c<cn;++c)
                kiss_fftri(st->cfg_r, tmp1 + c*nrbins, timedata + (k1 + c)*dimReal);
        }
        return;
    }

    for (k2=0;k2<nrbins;++k2) {
        for (k1=0;k1<dimOther;++k1)
            tmp1[k1] = freqdata[ k1*(nrbins) + k2 ];
        kiss_fftnd(st->cfg_nd, tmp1, tmp2+k2*dimOther);
    }

    for (k1=0;k1<dimOther;++k1) {
        for (k2=0;k2<nrbins;++k2)
            tmp1[k2] = tmp2[ k2*dimOther+k1 ];
        kiss_fftri( st->cfg_r,tmp1,timedata + k1*dimReal);
    }
}
