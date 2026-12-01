/* optcount.c -- exact number of vertex orderings of minimum vertex separation.
 *
 * For a graph G on n <= 64 vertices, an ordering v_1..v_n has width
 *     w = max_i |N(S_i) \ S_i|,   S_i = {v_1..v_i},
 * and vs(G) = pw(G) is the minimum width.  This program computes pw(G) and
 *     A(G) = #{orderings of width pw(G)},
 * exactly, by a forward pass over the layers of feasible prefix sets
 *     L_i = { S : |S| = i, every prefix of some ordering of S has boundary <= k }
 * with count(S) = number of orderings of S all of whose prefixes are in L.
 * count(S u {x}) += count(S) whenever |N(S u {x}) \ (S u {x})| <= k, and
 * A = count(V).  Only two layers are kept.  Counts are exact multi-word
 * integers with enough words for n! (no modular arithmetic, no overflow).
 *
 * Reversing an ordering maps |N(S)\S| (S a prefix) to |{u in T : N(u) not in T}|
 * (T = V\S a prefix of the reversal), the frontier convention of the
 * Hamiltonian-path DP, so A(G) is the same in both conventions.
 *
 * Usage:
 *   optcount [-k K | -p P] [-v] FILE        edge list (edgelist.h format)
 *   optcount [-k K | -p P] [-v] -s A[-B]    square-sum graphs G_n, n = A..B,
 *                                           output "n a(n)" (b-file lines)
 *   -k K  count orderings of width <= K only (no minimality claim)
 *   -p P  start the pw search at P; first checks that width P-1 gives 0
 *   -l    also print pw and timing:  "n pw a(n) seconds"
 *   -v    per-layer statistics on stderr
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>
#include "edgelist.h"

typedef uint64_t u64;
static int n, W, verbose;
static u64 nin[64], full;

typedef struct { u64 *key, *nb, *cnt; size_t cap, len; } Tab;  /* key 0 = empty */

static inline size_t hsh(u64 x) { x ^= x >> 31; x *= 0x7fb5d329728ea185ULL; x ^= x >> 27;
                                  x *= 0x81dadef4bc2dd44dULL; x ^= x >> 33; return (size_t)x; }
static void tinit(Tab *t, size_t cap) {
    t->cap = cap; t->len = 0;
    t->key = calloc(cap, 8); t->nb = malloc(cap * 8); t->cnt = calloc(cap * (size_t)W, 8);
    if (!t->key || !t->nb || !t->cnt) { fprintf(stderr, "optcount: out of memory (cap %zu)\n", cap); exit(2); }
}
static void tfree(Tab *t) { free(t->key); free(t->nb); free(t->cnt); t->key = t->nb = t->cnt = 0; }
static inline void addw(u64 *a, const u64 *b) {
    unsigned __int128 c = 0;
    for (int w = 0; w < W; w++) { c += (unsigned __int128)a[w] + b[w]; a[w] = (u64)c; c >>= 64; }
    if (c) { fprintf(stderr, "optcount: count overflow (cannot happen: W covers n!)\n"); exit(3); }
}
static size_t slot(Tab *t, u64 S, u64 nb);
static void grow(Tab *t) {
    Tab o = *t; tinit(t, o.cap * 2);
    for (size_t i = 0; i < o.cap; i++) if (o.key[i]) {
        size_t j = slot(t, o.key[i], o.nb[i]);
        memcpy(t->cnt + j * W, o.cnt + i * W, (size_t)W * 8);
    }
    tfree(&o);
}
/* find or insert S; returns its slot */
static size_t slot(Tab *t, u64 S, u64 nb) {
    if (4 * (t->len + 1) > 3 * t->cap) grow(t);
    size_t m = t->cap - 1, i = hsh(S) & m;
    while (t->key[i]) { if (t->key[i] == S) return i; i = (i + 1) & m; }
    t->key[i] = S; t->nb[i] = nb; t->len++; return i;
}

static double now(void) { struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts); return ts.tv_sec + 1e-9 * ts.tv_nsec; }

/* number of orderings of width <= k, into res[W]; returns 0 if none.
   Layer 0 = {empty set} is handled explicitly (key 0 is the empty marker). */
static int count_k(int k, u64 *res, size_t *tot_out, size_t *peak_out) {
    Tab cur, nxt; size_t tot = 1, peak = 1;
    u64 one[8] = {1};
    tinit(&nxt, 1024);
    for (int x = 0; x < n; x++) {
        u64 T = 1ULL << x, nbT = nin[x];
        if (__builtin_popcountll(nbT & ~T) <= k) addw(nxt.cnt + slot(&nxt, T, nbT) * W, one);
    }
    for (int i = 1; ; i++) {
        cur = nxt; tot += cur.len; if (cur.len > peak) peak = cur.len;
        if (verbose) fprintf(stderr, "  k=%d layer %2d: %zu sets\n", k, i, cur.len);
        if (cur.len == 0 || i == n) break;
        tinit(&nxt, cur.cap);
        for (size_t j = 0; j < cur.cap; j++) if (cur.key[j]) {
            u64 S = cur.key[j], nb = cur.nb[j]; const u64 *c = cur.cnt + j * W;
            for (u64 m = full & ~S; m; m &= m - 1) {
                int x = __builtin_ctzll(m); u64 T = S | (1ULL << x), nbT = nb | nin[x];
                if (__builtin_popcountll(nbT & ~T) <= k) {
                    size_t q = slot(&nxt, T, nbT);
                    addw(nxt.cnt + q * W, c);
                }
            }
        }
        tfree(&cur);
    }
    int found = 0; memset(res, 0, (size_t)W * 8);
    if (cur.len) { size_t m = cur.cap - 1, q = hsh(full) & m;
        while (cur.key[q]) { if (cur.key[q] == full) { memcpy(res, cur.cnt + q * W, (size_t)W * 8); found = 1; break; } q = (q + 1) & m; } }
    tfree(&cur);
    if (n == 0) { res[0] = 1; found = 1; }
    if (tot_out) *tot_out = tot;
    if (peak_out) *peak_out = peak;
    return found;
}

static void print_big(FILE *f, const u64 *a) {
    u64 t[8]; memcpy(t, a, (size_t)W * 8);
    char buf[400]; int len = 0;
    const u64 B = 1000000000000000000ULL;     /* 10^18 */
    u64 parts[32]; int np = 0;
    for (;;) {
        int z = 1; for (int w = 0; w < W; w++) if (t[w]) { z = 0; break; }
        if (z) break;
        unsigned __int128 r = 0;
        for (int w = W - 1; w >= 0; w--) { r = (r << 64) | t[w]; t[w] = (u64)(r / B); r %= B; }
        parts[np++] = (u64)r;
    }
    if (np == 0) { fputs("0", f); return; }
    len += snprintf(buf + len, sizeof buf - len, "%llu", (unsigned long long)parts[np - 1]);
    for (int i = np - 2; i >= 0; i--) len += snprintf(buf + len, sizeof buf - len, "%018llu", (unsigned long long)parts[i]);
    fputs(buf, f);
}

/* solve for the current graph; prints one result line */
static int solve(const char *label, int kfix, int pstart, int longout) {
    full = (n == 64) ? ~0ULL : ((1ULL << n) - 1);
    W = 1; { double lg = 0; for (int i = 2; i <= n; i++) lg += log2((double)i); W = (int)(lg / 64) + 1; if (W > 8) W = 8; }
    u64 res[8]; size_t tot = 0, peak = 0; double t0 = now(); int k;
    if (kfix >= 0) { k = kfix; count_k(k, res, &tot, &peak); }
    else {
        k = pstart > 0 ? pstart : 0;
        if (k > 0 && count_k(k - 1, res, NULL, NULL)) {
            fprintf(stderr, "optcount: %s: width %d is achievable, so pw < %d (-p too large)\n", label, k - 1, k); return 1; }
        while (!count_k(k, res, &tot, &peak)) k++;
    }
    double dt = now() - t0;
    if (longout) { printf("%s %d ", label, k); print_big(stdout, res); printf(" %.2f\n", dt); }
    else { printf("%s ", label); print_big(stdout, res); printf("\n"); }
    fflush(stdout);
    if (verbose) fprintf(stderr, "%s: k=%d feasible=%zu peak_layer=%zu %.2fs\n", label, k, tot, peak, dt);
    return 0;
}

static void square_sum(int m) {
    n = m; memset(nin, 0, sizeof nin);
    for (int i = 1; i <= m; i++) for (int j = i + 1; j <= m; j++) {
        int s = i + j, r = (int)sqrt((double)s); while (r * r > s) r--; while ((r + 1) * (r + 1) <= s) r++;
        if (r * r == s) { nin[i - 1] |= 1ULL << (j - 1); nin[j - 1] |= 1ULL << (i - 1); }
    }
}

static void usage(void) {
    fprintf(stderr, "usage: optcount [-k K | -p P] [-l] [-v] (FILE | -s A[-B])\n"); exit(1);
}

int main(int argc, char **argv) {
    int kfix = -1, pstart = 0, longout = 0, sa = -1, sb = -1; const char *file = NULL;
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "-k") && i + 1 < argc) kfix = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-p") && i + 1 < argc) pstart = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-l")) longout = 1;
        else if (!strcmp(argv[i], "-v")) verbose = 1;
        else if (!strcmp(argv[i], "-s") && i + 1 < argc) {
            char *d; sa = (int)strtol(argv[++i], &d, 10); sb = (*d == '-') ? atoi(d + 1) : sa;
        } else if (argv[i][0] == '-' && argv[i][1]) usage();
        else file = argv[i];
    }
    if (kfix >= 0 && pstart > 0) usage();
    if (sa >= 0) {
        if (file || sa < 1 || sb < sa || sb > 64) { fprintf(stderr, "optcount: -s needs 1 <= A <= B <= 64\n"); return 1; }
        for (int m = sa; m <= sb; m++) { char lab[16]; snprintf(lab, sizeof lab, "%d", m); square_sum(m);
            if (solve(lab, kfix, m == sa ? pstart : 0, longout)) return 1; }
        return 0;
    }
    if (!file) usage();
    FILE *f = strcmp(file, "-") ? fopen(file, "r") : stdin;
    if (!f) { perror(file); return 1; }
    EdgeList el; char err[256];
    if (el_read(f, 64, &el, err, sizeof err)) { fprintf(stderr, "%s (optcount handles n <= 64)\n", err); return 1; }
    n = el.n; memset(nin, 0, sizeof nin);
    for (int e = 0; e < el.m; e++) { int u = el.e[e][0], v = el.e[e][1];
        if (u != v) { nin[u] |= 1ULL << v; nin[v] |= 1ULL << u; } }
    return solve(file, kfix, pstart, longout);
}
