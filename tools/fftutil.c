/*
 *  Copyright (c) 2003-2004, Mark Borgerding. All rights reserved.
 *  This file is part of KISS FFT - https://github.com/mborgerding/kissfft
 *
 *  SPDX-License-Identifier: BSD-3-Clause
 *  See COPYING file for more information.
 */

#include <stdlib.h>
#include <math.h>
#include <stdio.h>
#include <string.h>
#include <unistd.h>

#include "kiss_fft.h"
#include "kiss_fftndr.h"

#define MAXDIMS 32

/* every transform needs its cfg and both buffers */
static
void check_alloc(int ok)
{
    if (!ok) {
        fprintf(stderr,"could not set up the transform: unsupported size or out of memory\n");
        exit(1);
    }
}

static
FILE * open_file(const char * name,const char * mode)
{
    FILE * f = fopen(name,mode);
    if (f == NULL) {
        perror(name);
        exit(1);
    }
    return f;
}

static
void fft_file(FILE * fin,FILE * fout,int nfft,int isinverse)
{
    kiss_fft_cfg st;
    kiss_fft_cpx * buf;
    kiss_fft_cpx * bufout;

    buf = (kiss_fft_cpx*)malloc(sizeof(kiss_fft_cpx) * nfft );
    bufout = (kiss_fft_cpx*)malloc(sizeof(kiss_fft_cpx) * nfft );
    st = kiss_fft_alloc( nfft ,isinverse ,0,0);
    check_alloc(st && buf && bufout);

    while (1) {
        size_t nread = fread(buf, sizeof(kiss_fft_cpx), nfft, fin);
        if (nread == (size_t)nfft) {
            kiss_fft( st , buf ,bufout);
            fwrite( bufout , sizeof(kiss_fft_cpx) , nfft , fout );
            continue;
        }
        if (nread != 0)
            fprintf(stderr,"short read on complex input\n");
        break;
    }
    free(st);
    free(buf);
    free(bufout);
}

static
void fft_filend(FILE * fin,FILE * fout,int *dims,int ndims,int isinverse)
{
    kiss_fftnd_cfg st;
    kiss_fft_cpx *buf;
    size_t dimprod=1;
    int i;
    for (i=0;i<ndims;++i) 
        dimprod *= dims[i];

    buf = (kiss_fft_cpx *) malloc (sizeof (kiss_fft_cpx) * dimprod);
    st = kiss_fftnd_alloc (dims, ndims, isinverse, 0, 0);
    check_alloc(st && buf);

    while (1) {
        size_t nread = fread(buf, sizeof(kiss_fft_cpx), dimprod, fin);
        if (nread == dimprod) {
            kiss_fftnd(st, buf, buf);
            fwrite(buf, sizeof(kiss_fft_cpx), dimprod, fout);
            continue;
        }
        if (nread != 0)
            fprintf(stderr,"short read on nd complex input\n");
        break;
    }
    free (st);
    free (buf);
}



static
void fft_filend_real(FILE * fin,FILE * fout,int *dims,int ndims,int isinverse)
{
    size_t dimother=1;
    int i;
    kiss_fftndr_cfg st;
    void *ibuf;
    void *obuf;
    size_t insize,outsize; // size in scalars

    for (i=0;i<ndims-1;++i) 
        dimother *= dims[i];
    size_t rdim = dims[ndims-1];
    insize = outsize = dimother*rdim;

    if (isinverse)
        insize = dimother*2*(rdim/2+1);
    else
        outsize = dimother*2*(rdim/2+1);

    ibuf = malloc(insize*sizeof(kiss_fft_scalar));
    obuf = malloc(outsize*sizeof(kiss_fft_scalar));

    st = kiss_fftndr_alloc(dims, ndims, isinverse, 0, 0);
    check_alloc(st && ibuf && obuf);

    while (1) {
        size_t nread = fread(ibuf, sizeof(kiss_fft_scalar), insize, fin);
        if (nread == insize) {
            if (isinverse) {
                kiss_fftndri(st,
                        (kiss_fft_cpx*)ibuf,
                        (kiss_fft_scalar*)obuf);
            } else {
                kiss_fftndr(st,
                        (kiss_fft_scalar*)ibuf,
                        (kiss_fft_cpx*)obuf);
            }
            fwrite(obuf, sizeof(kiss_fft_scalar), outsize, fout);
            continue;
        }
        if (nread != 0)
            fprintf(stderr,"short read on nd real input\n");
        break;
    }
    free(st);
    free(ibuf);
    free(obuf);
}

static
void fft_file_real(FILE * fin,FILE * fout,int nfft,int isinverse)
{
    kiss_fftr_cfg st;
    kiss_fft_scalar * rbuf;
    kiss_fft_cpx * cbuf;

    rbuf = (kiss_fft_scalar*)malloc(sizeof(kiss_fft_scalar) * nfft );
    cbuf = (kiss_fft_cpx*)malloc(sizeof(kiss_fft_cpx) * (nfft/2+1) );
    st = kiss_fftr_alloc( nfft ,isinverse ,0,0);
    check_alloc(st && rbuf && cbuf);

    if (isinverse==0) {
        while (1) {
            size_t nread = fread(rbuf, sizeof(kiss_fft_scalar), nfft, fin);
            if (nread == nfft) {
                kiss_fftr( st , rbuf ,cbuf);
                fwrite( cbuf , sizeof(kiss_fft_cpx) , (nfft/2 + 1) , fout );
                continue;
            }
            if (nread != 0)
                fprintf(stderr,"short read on real input\n");
            break;
        }
    }else{
        while (1) {
            size_t nread = fread(cbuf, sizeof(kiss_fft_cpx), (nfft/2+1), fin);
            if (nread == (size_t)(nfft/2+1)) {
                kiss_fftri( st , cbuf ,rbuf);
                fwrite( rbuf , sizeof(kiss_fft_scalar) , nfft , fout );
                continue;
            }
            if (nread != 0)
                fprintf(stderr,"short read on complex input\n");
            break;
        }
    }
    free(st);
    free(rbuf);
    free(cbuf);
}

static
int get_dims(char * arg,int * dims)
{
    char *p0;
    int ndims=0;

    do{
        p0 = strchr(arg,',');
        if (p0)
            *p0++ = '\0';
        if (ndims == MAXDIMS) {
            fprintf(stderr,"too many dimensions, the maximum is %d\n",MAXDIMS);
            exit(1);
        }
        dims[ndims] = atoi(arg);
        if (dims[ndims] <= 0) {
            fprintf(stderr,"bad dimension \"%s\"\n",arg);
            exit(1);
        }
        ++ndims;
//         fprintf(stderr,"dims[%d] = %d\n",ndims-1,dims[ndims-1]); 
        arg = p0;
    }while (p0);
    return ndims;
}

int main(int argc,char ** argv)
{
    int isinverse=0;
    int isreal=0;
    FILE *fin=stdin;
    FILE *fout=stdout;
    int ndims=1;
    int dims[MAXDIMS];
    dims[0] = 1024; /*default fft size*/

    while (1) {
        int c=getopt(argc,argv,"n:iR");
        if (c==-1) break;
        switch (c) {
            case 'n':
                ndims = get_dims(optarg,dims);
                break;
            case 'i':isinverse=1;break;
            case 'R':isreal=1;break;
            case '?':
                     fprintf(stderr,"usage options:\n"
                            "\t-n d1[,d2,d3...]: fft dimension(s)\n"
                            "\t-i : inverse\n"
                            "\t-R : real input samples, not complex\n");
                     exit (1);
            default:fprintf(stderr,"bad %c\n",c);break;
        }
    }

    if ( optind < argc ) {
        if (strcmp("-",argv[optind]) !=0)
            fin = open_file(argv[optind],"rb");
        ++optind;
    }

    if ( optind < argc ) {
        if ( strcmp("-",argv[optind]) !=0 ) 
            fout = open_file(argv[optind],"wb");
        ++optind;
    }

    if (ndims==1) {
        if (isreal)
            fft_file_real(fin,fout,dims[0],isinverse);
        else
            fft_file(fin,fout,dims[0],isinverse);
    }else{
        if (isreal)
            fft_filend_real(fin,fout,dims,ndims,isinverse);
        else
            fft_filend(fin,fout,dims,ndims,isinverse);
    }

    if (fout!=stdout) fclose(fout);
    if (fin!=stdin) fclose(fin);

    return 0;
}
