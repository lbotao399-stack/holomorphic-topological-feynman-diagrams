/* y0_brute.c: exhaustive search over S / Y0 move sequences (P applied eagerly: simple quotient), memo on the
   labelled state (alive mask, sourced mask, adjacency masks); same rules as y0_lib.brute_simple.
   stdin, one query per line:  nv W y0_unsourced adj_0 ... adj_{nv-1}   (decimal masks, nv <= 32)
   stdout, one line per query:  reach nstates                           (reach: 1 iff 2 vertices reached)
   Build: cc -O2 -o y0_brute y0_brute.c  (y0_lib.brute_c compiles it into the temp directory). */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int NV, W_LEN;              /* state = alive, src, adj[0..NV-1] */
static uint32_t *table;            /* hash set of states, W_LEN words each */
static uint8_t *used;
static size_t cap, count;
static uint32_t *stack;
static size_t sp, scap;

static uint64_t hash_state(const uint32_t *s) {
    uint64_t h = 1469598103934665603ULL;
    for (int i = 0; i < W_LEN; i++) {
        h ^= s[i];
        h *= 1099511628211ULL;
        h ^= h >> 29;
    }
    return h;
}

static void rehash(void);

static int insert(const uint32_t *s) {     /* 1 if new */
    if (2 * (count + 1) > cap) rehash();
    uint64_t h = hash_state(s);
    size_t i = h & (cap - 1);
    while (used[i]) {
        if (memcmp(table + i * W_LEN, s, W_LEN * sizeof(uint32_t)) == 0) return 0;
        i = (i + 1) & (cap - 1);
    }
    used[i] = 1;
    memcpy(table + i * W_LEN, s, W_LEN * sizeof(uint32_t));
    count++;
    return 1;
}

static void rehash(void) {
    size_t oc = cap;
    uint32_t *ot = table;
    uint8_t *ou = used;
    cap = oc ? 2 * oc : 1024;
    table = malloc(cap * W_LEN * sizeof(uint32_t));
    used = calloc(cap, 1);
    if (!table || !used) { fprintf(stderr, "out of memory\n"); exit(2); }
    count = 0;
    for (size_t i = 0; i < oc; i++)
        if (ou[i]) {
            uint64_t h = hash_state(ot + i * W_LEN);
            size_t j = h & (cap - 1);
            while (used[j]) j = (j + 1) & (cap - 1);
            used[j] = 1;
            memcpy(table + j * W_LEN, ot + i * W_LEN, W_LEN * sizeof(uint32_t));
            count++;
        }
    free(ot);
    free(ou);
}

static void push(const uint32_t *s) {
    if (sp + 1 > scap) {
        scap = scap ? 2 * scap : 1024;
        stack = realloc(stack, scap * W_LEN * sizeof(uint32_t));
        if (!stack) { fprintf(stderr, "out of memory\n"); exit(2); }
    }
    memcpy(stack + sp * W_LEN, s, W_LEN * sizeof(uint32_t));
    sp++;
}

int main(void) {
    char line[4096];
    while (fgets(line, sizeof line, stdin)) {
        char *p = line;
        long nv = strtol(p, &p, 10);
        if (nv <= 0) continue;
        uint32_t W = (uint32_t)strtoul(p, &p, 10);
        int y0u = (int)strtol(p, &p, 10);
        NV = (int)nv;
        W_LEN = NV + 2;
        uint32_t s0[34], cur[34], nxt[34];
        uint32_t full = (NV == 32) ? 0xffffffffu : ((1u << NV) - 1);
        s0[0] = full;
        s0[1] = W & full;
        for (int v = 0; v < NV; v++) s0[2 + v] = (uint32_t)strtoul(p, &p, 10);
        free(table); free(used); table = NULL; used = NULL; cap = 0; count = 0; sp = 0;
        insert(s0);
        push(s0);
        int found = 0;
        while (sp && !found) {
            sp--;
            memcpy(cur, stack + sp * W_LEN, W_LEN * sizeof(uint32_t));
            uint32_t alive = cur[0], src = cur[1];
            int k = __builtin_popcount(alive);
            if (k == 2) { found = 1; break; }
            if (k < 3) continue;
            for (uint32_t a = alive; a; a &= a - 1) {
                int v = __builtin_ctz(a);
                uint32_t nb = cur[2 + v];
                int d = __builtin_popcount(nb);
                int kind;
                if (d == 2) kind = 0;
                else if (d == 3 && (!y0u || !((src >> v) & 1))) kind = 1;
                else continue;
                memcpy(nxt, cur, W_LEN * sizeof(uint32_t));
                nxt[2 + v] = 0;
                for (uint32_t b = nb; b; b &= b - 1) {
                    int u = __builtin_ctz(b);
                    nxt[2 + u] = (nxt[2 + u] & ~(1u << v)) | (nb & ~(1u << u));
                }
                uint32_t s2 = src & ~(1u << v);
                if (kind == 0 && ((src >> v) & 1)) s2 |= nb;
                nxt[0] = alive & ~(1u << v);
                nxt[1] = s2;
                if (insert(nxt)) push(nxt);
            }
        }
        printf("%d %zu\n", found, count);
        fflush(stdout);
    }
    return 0;
}
