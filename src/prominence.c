/* Topographical prominence of k-mer local maxima.

   A peak's prominence is its height above the highest col joining it to any higher peak. The graph is
   flooded from its highest node downwards with a union-find: a node joins the components of its already
   flooded neighbours, and when two components meet, the one whose peak is lower is closed there, its
   prominence being that peak's height minus this node's height.

   Equal heights are ordered by index, which makes the order total: a node on a plateau is absorbed into the
   component of the plateau member that came first and is not a peak of its own. Nodes that are never closed
   are not peaks, and are returned as NaN; the single summit is returned separately.

   Nodes are (layer, kmer) with layer a gap configuration. Edges join k-mers differing by one substitution
   within a layer, and the same k-mer in the layers listed as adjacent. */

typedef struct { double h; int64_t idx; } PromNode;

static int prom_cmp(const void *a, const void *b)
{
    const PromNode *x = a, *y = b;
    if (x->h > y->h) return -1;                 /* descending height */
    if (x->h < y->h) return 1;
    return x->idx < y->idx ? -1 : (x->idx > y->idx ? 1 : 0);   /* ties by index, so the order is total */
}

static int64_t prom_find(int64_t *parent, int64_t x)
{
    int64_t r = x;
    while (parent[r] != r) r = parent[r];
    while (parent[x] != r) { int64_t n = parent[x]; parent[x] = r; x = n; }
    return r;
}

/* h: nlayer x nkmer heights. adj/adj_off: neighbour layers of each layer, adj_off has nlayer+1 entries.
   prom_out: nlayer x nkmer, NaN where the node is not a peak. Returns 0, or -1 on allocation failure. */
int tss_prominence(const double *h, int nlayer, int nkmer, int k, const int *adj, const int *adj_off,
                   double *prom_out, int64_t *summit_out)
{
    int64_t n = (int64_t)nlayer * (int64_t)nkmer;
    PromNode *ord = malloc(sizeof(PromNode) * (size_t)n);
    int64_t *parent = malloc(sizeof(int64_t) * (size_t)n);
    int64_t *peak = malloc(sizeof(int64_t) * (size_t)n);
    unsigned char *seen = calloc((size_t)n, 1);
    if (!ord || !parent || !peak || !seen) { free(ord); free(parent); free(peak); free(seen); return -1; }

    for (int64_t i = 0; i < n; i++) { ord[i].h = h[i]; ord[i].idx = i; prom_out[i] = NAN; }
    qsort(ord, (size_t)n, sizeof(PromNode), prom_cmp);
    *summit_out = n ? ord[0].idx : -1;

    int64_t nb[256];
    for (int64_t s = 0; s < n; s++) {
        int64_t idx = ord[s].idx;
        int layer = (int)(idx / nkmer);
        int64_t kmer = idx % nkmer;
        int m = 0;
        for (int p = 0; p < k && m < 240; p++) {              /* one substitution, same layer */
            int shift = 2 * (k - 1 - p);
            int cur = (int)((kmer >> shift) & 3);
            for (int b = 0; b < 4; b++)
                if (b != cur)
                    nb[m++] = (int64_t)layer * nkmer + ((kmer & ~((int64_t)3 << shift)) | ((int64_t)b << shift));
        }
        for (int a = adj_off[layer]; a < adj_off[layer + 1] && m < 256; a++)   /* same k-mer, adjacent layers */
            nb[m++] = (int64_t)adj[a] * nkmer + kmer;

        parent[idx] = idx; peak[idx] = idx; seen[idx] = 1;
        int64_t best = -1;
        for (int i = 0; i < m; i++) {
            if (!seen[nb[i]]) continue;
            int64_t r = prom_find(parent, nb[i]);
            if (r == idx) continue;
            if (best < 0) { best = r; continue; }
            if (r == best) continue;
            /* the taller peak survives; ties by index, matching the flooding order */
            int64_t rp = peak[r], bp = peak[best];
            int64_t keep, drop;
            if (h[rp] > h[bp] || (h[rp] == h[bp] && rp < bp)) { keep = r; drop = best; }
            else { keep = best; drop = r; }
            prom_out[peak[drop]] = h[peak[drop]] - h[idx];     /* closed at this col */
            parent[drop] = keep;
            best = keep;
        }
        if (best >= 0) parent[idx] = best;
    }
    free(ord); free(parent); free(peak); free(seen);
    return 0;
}
