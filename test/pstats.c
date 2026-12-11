/*
 *  Copyright (c) 2003-2010, Mark Borgerding. All rights reserved.
 *  This file is part of KISS FFT - https://github.com/mborgerding/kissfft
 *
 *  SPDX-License-Identifier: BSD-3-Clause
 *  See COPYING file for more information.
 */
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#ifndef _MSC_VER
#include <sys/times.h>
#include <sys/types.h>
#include <unistd.h>
#endif

#include "pstats.h"

#ifndef _MSC_VER
static struct tms tms_beg;
static struct tms tms_end;
#else
static clock_t clk_beg;
#endif
static int has_times = 0;


void pstats_init(void)
{
#ifdef _MSC_VER
    clk_beg = clock();
    has_times = 1;
#else
    has_times = times(&tms_beg) != -1;
#endif
}

static void tms_report(void)
{
    double cputime;
    if (! has_times )
        return;
#ifdef _MSC_VER
    cputime = (double)(clock() - clk_beg) / CLOCKS_PER_SEC;
#else
    times(&tms_end);
    cputime = ( ((float)tms_end.tms_utime + tms_end.tms_stime + tms_end.tms_cutime + tms_end.tms_cstime ) -
                ((float)tms_beg.tms_utime + tms_beg.tms_stime + tms_beg.tms_cutime + tms_beg.tms_cstime ) )
               / sysconf(_SC_CLK_TCK);
#endif
    fprintf(stderr,"\tcputime=%.3f\n" , cputime);
}

static void ps_report(void)
{
#ifdef _MSC_VER
    return;
#endif
    char buf[1024];
#ifdef __APPLE__ /*  MAC OS X */
    sprintf(buf,"ps -o command,majflt,minflt,rss,pagein,vsz -p %d 1>&2",getpid() );
#else /* GNU/Linux */
    sprintf(buf,"ps -o comm,majflt,minflt,rss,drs,pagein,sz,trs,vsz %d 1>&2",getpid() );
#endif    
    if (system( buf )==-1) {
        perror("system call to ps failed");
    }
}

void pstats_report()
{
    ps_report();
    tms_report();
}

