/*
 *  Copyright (c) 2003-2010, Mark Borgerding. All rights reserved.
 *  This file is part of KISS FFT - https://github.com/mborgerding/kissfft
 *
 *  SPDX-License-Identifier: BSD-3-Clause
 *  See COPYING file for more information.
 */
#ifndef KISSFFT_WINCOMPAT_H
#define KISSFFT_WINCOMPAT_H

#if defined(_MSC_VER)

/* Minimal getopt() for MSVC: short options, optional grouped flags and
 * arguments either attached (-n1024) or separate (-n 1024). Stops at the
 * first non-option argument. Sufficient for the tools and benchmarks in
 * this tree, which all use simple short-option strings. */
#include <string.h>

static char *optarg = NULL;
static int optind = 1;

static int getopt(int argc, char *argv[], const char *optstring)
{
    static const char *p = NULL;
    const char *spec;
    int c;

    if (p == NULL) {
        if (optind >= argc || argv[optind][0] != '-' || argv[optind][1] == '\0')
            return -1;
        if (argv[optind][1] == '-' && argv[optind][2] == '\0') {
            ++optind;
            return -1;
        }
        p = argv[optind] + 1;
    }

    c = *p;
    spec = strchr(optstring, c);
    if (spec == NULL) {
        optarg = NULL;
        if (*++p == '\0') { p = NULL; ++optind; }
        return '?';
    }
    if (spec[1] == ':') {
        if (p[1] != '\0') {
            optarg = (char *)p + 1;
            p = NULL;
            ++optind;
        } else if (optind + 1 < argc) {
            optarg = argv[++optind];
            p = NULL;
            ++optind;
        } else {
            optarg = NULL;
            p = NULL;
            ++optind;
            return '?';
        }
    } else {
        optarg = NULL;
        if (p[1] == '\0') { p = NULL; ++optind; }
        else ++p;
    }
    return c;
}

#else
#include <unistd.h>
#endif

#endif /* KISSFFT_WINCOMPAT_H */
