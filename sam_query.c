/*  sam_query.c -- samtools query command

    Copyright (C) 2023 Genome Research Ltd.

    Author: VALENTIN GUIGON <valentin.guigon@curie.fr>

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in
all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL
THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING
FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER
DEALINGS IN THE SOFTWARE.  */

#include <config.h>

#include <stdlib.h>
#include <string.h>
#include <strings.h>
#include <stdio.h>
#include <unistd.h>
#include <math.h>
#include <inttypes.h>
#include <getopt.h>
#include <errno.h>
#include <ctype.h>
#include "htslib/sam.h"
#include "htslib/faidx.h"
#include "htslib/khash.h"
#include "htslib/thread_pool.h"
#include "htslib/hts_expr.h"
#include "samtools.h"
#include "sam_opts.h"
#include "bedidx.h"

typedef enum {
    LITERAL,
    FIELD
} print_item_type;

typedef struct {
    print_item_type type;
    char *str; // for literal
    hts_filter_t *filter; // for field
} print_item;

static print_item *parse_format_string(const char *fmt, int *n_items) {
    const char *p = fmt;
    int n = 0, m = 0;
    print_item *items = NULL;
    kstring_t ks = {0,0,0};

    while (*p) {
        if (*p == '%') {
            p++;
            if (*p == '%') {
                kputc('%', &ks);
            } else {
                if (ks.l > 0) {
                    if (n == m) {
                        m = m? m<<1 : 16;
                        items = realloc(items, m * sizeof(print_item));
                    }
                    items[n].type = LITERAL;
                    items[n].str = ks_release(&ks);
                    n++;
                }
                const char *q = p;
                while (isalnum(*q) || *q == '_' || *q == '[' || *q == ']') q++;
                char tmp = *q;
                ((char*)q)[0] = 0;
                if (n == m) {
                    m = m? m<<1 : 16;
                    items = realloc(items, m * sizeof(print_item));
                }
                items[n].type = FIELD;
                items[n].filter = hts_filter_init(p);
                if (!items[n].filter) {
                    print_error("query", "Could not compile expression \"%s\"", p);
                    // FIXME: memory leak
                    return NULL;
                }
                n++;
                ((char*)q)[0] = tmp;
                p = q;
                continue;
            }
        } else if (*p == '\\') {
            p++;
            switch (*p) {
            case 't': kputc('\t', &ks); break;
            case 'n': kputc('\n', &ks); break;
            case '\\': kputc('\\', &ks); break;
            default: kputc('\\', &ks); kputc(*p, &ks); break;
            }
        } else {
            kputc(*p, &ks);
        }
        p++;
    }
    if (ks.l > 0) {
        if (n == m) {
            m = m? m<<1 : 16;
            items = realloc(items, m * sizeof(print_item));
        }
        items[n].type = LITERAL;
        items[n].str = ks_release(&ks);
        n++;
    }
    *n_items = n;
    return items;
}

static void print_formatted_bam(const sam_hdr_t *h, const bam1_t *b, print_item *items, int n_items) {
    hts_expr_val_t res = HTS_EXPR_VAL_INIT;
    for (int i = 0; i < n_items; i++) {
        if (items[i].type == LITERAL) {
            printf("%s", items[i].str);
        } else {
            if (hts_filter_eval2(items[i].filter, (void *)b, NULL, &res) < 0) {
                // error
            }
            if (res.is_str) {
                printf("%s", res.s.s);
            } else {
                printf("%f", res.d);
            }
        }
    }
    hts_expr_val_free(&res);
}

int main_query(int argc, char *argv[])
{
    samFile *in = 0;
    char *fn_in = 0;
    sam_hdr_t *header = NULL;
    sam_global_args ga = SAM_GLOBAL_ARGS_INIT;
    htsThreadPool p = {NULL, 0};
    int ret = 0;
    char* fmt = NULL;
    hts_filter_t *filter = NULL;
    print_item *items = NULL;
    int n_items = 0;

    static const struct option lopts[] = {
        SAM_OPT_GLOBAL_OPTIONS('-', 0, 'O', 0, 'T', '@'),
        { NULL, 0, NULL, 0 }
    };

    int c;
    while ((c = getopt_long(argc, argv, "e:f:", lopts, NULL)) >= 0) {
        switch (c) {
        case 'e':
            if (!(filter = hts_filter_init(optarg))) {
                print_error("query", "Couldn't initialise filter");
                return 1;
            }
            break;
        case 'f':
            fmt = optarg;
            break;
        default:
            if (parse_sam_global_opt(c, optarg, lopts, &ga) != 0)
                return 1;
            break;
        }
    }

    if (argc == optind && isatty(STDIN_FILENO)) {
        return 1;
    }
    fn_in = (optind < argc)? argv[optind] : "-";

    if (fmt) {
        items = parse_format_string(fmt, &n_items);
        if (!items) return 1;
    }

    if ((in = sam_open_format(fn_in, "r", &ga.in)) == 0) {
        print_error_errno("query", "failed to open \"%s\" for reading", fn_in);
        ret = 1;
        goto query_end;
    }
    if (ga.reference) {
        if (hts_set_fai_filename(in, ga.reference) != 0) {
            fprintf(stderr, "[main_query] failed to use reference \"%s\".\n", ga.reference);
            ret = 1;
            goto query_end;
        }
    }
    if ((header = sam_hdr_read(in)) == 0) {
        fprintf(stderr, "[main_query] fail to read the header from \"%s\".\n", fn_in);
        ret = 1;
        goto query_end;
    }

    if (ga.nthreads > 1) {
        if (!(p.pool = hts_tpool_init(ga.nthreads))) {
            fprintf(stderr, "Error creating thread pool\n");
            ret = 1;
            goto query_end;
        }
        hts_set_opt(in,  HTS_OPT_THREAD_POOL, &p);
    }

    bam1_t *b = bam_init1();
    int r;
    errno = 0;
    while ((r = sam_read1(in, header, b)) >= 0) { // read one alignment from `in'
        if (filter && !sam_passes_filter(header, b, filter))
            continue;
        if (items)
            print_formatted_bam(header, b, items, n_items);
    }
    if (r < -1) {
        print_error_errno("query", "error reading file \"%s\"", fn_in);
        ret = 1;
    }
    bam_destroy1(b);

 query_end:
    if (in) check_sam_close("query", in, fn_in, "standard input", &ret);
    sam_global_args_free(&ga);
    if ( header ) sam_hdr_destroy(header);
    if (filter) hts_filter_free(filter);
    if (items) {
        for (int i = 0; i < n_items; i++) {
            if (items[i].type == LITERAL) {
                free(items[i].str);
            } else {
                hts_filter_free(items[i].filter);
            }
        }
        free(items);
    }
    if (p.pool) hts_tpool_destroy(p.pool);

    return ret;
}
