/*  sam_query.c -- main sam-query command

    Copyright (C) 2023 Genome Research Ltd.

    Author: VALERIU OHAN <vo2@sanger.ac.uk>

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

#include "samtools.h"
#include "htslib/sam.h"
#include "htslib/hts.h"
#include "htslib/kstring.h"

#include <string.h>
#include <inttypes.h>
#include <getopt.h>

static void usage(FILE *fp)
{
    fprintf(fp,
"Usage: samtools query [options] <in.bam|in.sam|in.cram>\n"
"\n"
"Options:\n"
"  -f STR      Format string (see below for details)\n"
"  -h          This help message\n"
"\n"
"Format string variables:\n"
"  %%qname     Query name\n"
"  %%qlen      Query length\n"
"  %%rlen      Reference length\n"
"  %%rname     Reference name\n"
"  %%pos       Position\n"
"  %%mapq      Mapping quality\n"
"  $CIGAR     CIGAR string\n"
"  %%seq       Sequence\n"
"  %%qual      Quality values\n"
"  %%[TAG]     Auxiliary tag value (e.g. %%[NM])\n"
"\n"
"Example:\n"
"  samtools query -f '%%qname\\t%%qlen\\t%%[NM]\\n' in.bam\n"
    );
}

static void print_formatted_bam(sam_hdr_t *h, bam1_t *b, const char *fmt, FILE *fp)
{
    const char *p = fmt;
    while (*p) {
        if (*p == '%' && *(p+1) == '%') {
            fputc('%', fp);
            p += 2;
            continue;
        }

        if (*p == '%' && *(p+1) != '%') {
            p++;
            if (strncmp(p, "qname", 5) == 0) {
                fputs(bam_get_qname(b), fp);
                p += 5;
            } else if (strncmp(p, "qlen", 4) == 0) {
                fprintf(fp, "%d", b->core.l_qseq);
                p += 4;
            } else if (strncmp(p, "rlen", 4) == 0) {
                fprintf(fp, "%"PRId64, (int64_t) bam_cigar2rlen(b->core.n_cigar, bam_get_cigar(b)));
                p += 4;
            } else if (strncmp(p, "rname", 5) == 0) {
                if (b->core.tid >= 0)
                    fputs(sam_hdr_tid2name(h, b->core.tid), fp);
                else
                    fputc('*', fp);
                p += 5;
            } else if (strncmp(p, "pos", 3) == 0) {
                fprintf(fp, "%"PRId64, (int64_t) b->core.pos + 1);
                p += 3;
            } else if (strncmp(p, "mapq", 4) == 0) {
                fprintf(fp, "%d", b->core.qual);
                p += 4;
            } else if (strncmp(p, "seq", 3) == 0) {
                uint8_t *s = bam_get_seq(b);
                int i;
                for (i = 0; i < b->core.l_qseq; i++) {
                    fputc(seq_nt16_str[bam_seqi(s, i)], fp);
                }
                p += 3;
            } else if (strncmp(p, "qual", 4) == 0) {
                uint8_t *q = bam_get_qual(b);
                int i;
                if (q[0] == 0xff) {
                    fputc('*', fp);
                } else {
                    for (i = 0; i < b->core.l_qseq; i++) {
                        fputc(q[i] + 33, fp);
                    }
                }
                p += 4;
            } else if (*p == '[') {
                char *ep = strchr(p + 1, ']');
                if (ep) {
                    char tag[3];
                    int len = ep - (p + 1);
                    if (len == 2) {
                        strncpy(tag, p + 1, 2);
                        tag[2] = '\0';
                        uint8_t *s = bam_aux_get(b, tag);
                        if (s) {
                            char type = *s;
                            if (type == 'A') {
                                fputc(bam_aux2A(s), fp);
                            } else if (type == 'c' || type == 'C' || type == 's' || type == 'S' || type == 'i' || type == 'I') {
                                fprintf(fp, "%" PRId64, bam_aux2i(s));
                            } else if (type == 'f' || type == 'd') {
                                fprintf(fp, "%g", bam_aux2f(s));
                            } else if (type == 'Z' || type == 'H') {
                                fputs(bam_aux2Z(s), fp);
                            }
                        } else {
                            fputc('.', fp);
                        }
                    } else {
                        fputc('.', fp);
                    }
                    p = ep + 1;
                } else {
                    fputc(*p, fp);
                    p++;
                }
            } else {
                fputc('%', fp);
            }
        } else if (*p == '$') {
             p++;
             if (strncmp(p, "CIGAR", 5) == 0) {
                uint32_t *cigar = bam_get_cigar(b);
                int i;
                for (i = 0; i < b->core.n_cigar; i++) {
                    fprintf(fp, "%d%c", bam_cigar_oplen(cigar[i]), bam_cigar_opchr(cigar[i]));
                }
                p += 5;
            } else {
                fputc('$', fp);
            }
        } else if (*p == '\\') {
            p++;
            switch (*p) {
                case 't': fputc('\t', fp); p++; break;
                case 'n': fputc('\n', fp); p++; break;
                default: fputc(*p++, fp); break;
            }
        } else {
            fputc(*p++, fp);
        }
    }
}


int main_query(int argc, char *argv[])
{
    char *format_string = NULL;
    int c;

    while ((c = getopt(argc, argv, "f:h")) != -1) {
        switch (c) {
            case 'f':
                format_string = optarg;
                break;
            case 'h':
                usage(stderr);
                return 1;
            case '?':
                usage(stderr);
                return 1;
            default:
                break;
        }
    }

    if (!format_string) {
        usage(stderr);
        return 1;
    }

    const char *fname = (optind < argc) ? argv[optind] : "-";
    samFile *in = sam_open(fname, "r");
    if (!in) {
        print_error_errno("query", "Cannot open input file \"%s\"", fname);
        return 1;
    }
    sam_hdr_t *h = sam_hdr_read(in);
    if (!h) {
        fprintf(stderr, "Failed to read header for \"%s\"\n", fname);
        return 1;
    }

    bam1_t *b = bam_init1();

    while (sam_read1(in, h, b) >= 0) {
        print_formatted_bam(h, b, format_string, stdout);
    }

    bam_destroy1(b);
    sam_hdr_destroy(h);
    sam_close(in);

    return 0;
}
