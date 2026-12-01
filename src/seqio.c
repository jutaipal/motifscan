//
// seqio.c — sequence input for the tss_motif library (included by tss_lib.c after the core file):
// files may be plain or gzipped (zlib reads plain files transparently) and FASTA or one sequence per line.
//
#include <zlib.h>

/* ---------------- input: plain or gzipped (zlib reads plain files transparently) ---------------- */
#ifdef __APPLE__
static int gz_read_cb(void *c, char *b, int n) { return gzread((gzFile)c, b, (unsigned)n); }
static int gz_close_cb(void *c) { return gzclose((gzFile)c) == Z_OK ? 0 : -1; }
#else
static ssize_t gz_read_cb(void *c, char *b, size_t n)
{
    int r = gzread((gzFile)c, b, (unsigned)(n > (1u << 30) ? (1u << 30) : n));
    return r < 0 ? -1 : r;
}
static int gz_close_cb(void *c) { return gzclose((gzFile)c) == Z_OK ? 0 : -1; }
#endif

/* ADDED: in-memory inputs, path "mem:NAME" (registered with tss_mem_register; the caller keeps the buffer alive) */
#define MEM_MAX 64
static struct { char name[64]; const char *buf; size_t len; } mem_in[MEM_MAX];
int tss_mem_register(const char *name, const char *buf, long len)
{
    int free_i = -1;
    for (int i = 0; i < MEM_MAX; i++) {
        if (mem_in[i].buf && strcmp(mem_in[i].name, name) == 0) { free_i = i; break; }
        if (!mem_in[i].buf && free_i < 0) free_i = i;
    }
    if (free_i < 0 || strlen(name) >= sizeof mem_in[0].name) return -1;
    snprintf(mem_in[free_i].name, sizeof mem_in[0].name, "%s", name);
    mem_in[free_i].buf = buf; mem_in[free_i].len = (size_t)len;
    return 0;
}
void tss_mem_unregister(const char *name)
{
    for (int i = 0; i < MEM_MAX; i++) if (mem_in[i].buf && strcmp(mem_in[i].name, name) == 0) mem_in[i].buf = NULL;
}

static FILE *open_text_stream(const char *path)
{
    if (strncmp(path, "mem:", 4) == 0) {      /* ADDED */
        for (int i = 0; i < MEM_MAX; i++)
            if (mem_in[i].buf && strcmp(mem_in[i].name, path + 4) == 0)
                return mem_in[i].len ? fmemopen((void *)mem_in[i].buf, mem_in[i].len, "r") : NULL;
        return NULL;
    }
    gzFile g = gzopen(path, "rb");
    if (!g) return NULL;
    gzbuffer(g, 1 << 18);
#ifdef __APPLE__
    FILE *f = funopen(g, gz_read_cb, NULL, NULL, gz_close_cb);
#else
    cookie_io_functions_t io = { gz_read_cb, NULL, NULL, gz_close_cb };
    FILE *f = fopencookie(g, "r", io);
#endif
    if (!f) gzclose(g);
    return f;
}

/* ---------------- records: FASTA (multi-line) or one sequence per line ---------------- */
typedef struct { Fasta fa; int mode; long lineno; } SeqIn;   /* mode 0 = not yet known, 1 = FASTA, 2 = lines */

static int seqin_open(SeqIn *s, const char *path)
{
    memset(s, 0, sizeof *s);
    s->fa.f = open_text_stream(path);
    return s->fa.f ? 0 : -10;
}

static void seqin_close(SeqIn *s) { if (s->fa.f) fclose(s->fa.f); free(s->fa.line); s->fa.f = NULL; s->fa.line = NULL; }

/* returns 1 if a record was read, 0 at EOF; sequence uppercased, whitespace removed (as fasta_next) */
static int seqin_next(SeqIn *s, char **hdr, size_t *hcap, char **seq, size_t *scap, size_t *slen)
{
    if (s->mode == 0) {                       /* first non-whitespace character decides the format */
        int c;
        while ((c = getc(s->fa.f)) != EOF && isspace(c)) if (c == '\n') s->lineno++;
        if (c == EOF) return 0;
        ungetc(c, s->fa.f);
        s->mode = c == '>' ? 1 : 2;
    }
    if (s->mode == 1) return fasta_next(&s->fa, hdr, hcap, seq, scap, slen);
    ssize_t n;
    while ((n = getline(&s->fa.line, &s->fa.lcap, s->fa.f)) != -1) {
        s->lineno++;
        ensure_cap(seq, scap, (size_t)n + 1);
        *slen = 0;
        for (ssize_t i = 0; i < n; i++) {
            unsigned char c = (unsigned char)s->fa.line[i];
            if (isspace(c)) continue;
            (*seq)[(*slen)++] = (char)(seq_softmask && islower(c) ? 'N' : toupper(c));
        }
        (*seq)[*slen] = '\0';
        if (*slen == 0) continue;             /* empty lines are skipped */
        ensure_cap(hdr, hcap, 32);
        snprintf(*hdr, *hcap, "line%ld", s->lineno);
        return 1;
    }
    return 0;
}

