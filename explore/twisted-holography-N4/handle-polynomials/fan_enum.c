/* Direct enumeration of the ribbon permutation model (Definition 1 of handles.tex):
   m = n+1, c(i) = i+1 mod m, sigma runs over the (m-1)! m-cycles,
   pi = sigma o c, p = m-1, L = |pi-orbit of p|,
   w(sigma) = L + sum_{d=1}^{L-1} d (-1)^{k_d} C(m,k_d),  k_d = m-1-pi^d(p),
   B_{n,h} = sum_{sigma : m - #cyc(pi) = 2h} w(sigma).
   Independent of fan_trace_handles.py (C, lexicographic next_permutation).
   usage: fan_enum n_min n_max */
#include <stdio.h>
#include <stdlib.h>

static int next_perm(int *a, int len) {
    int i = len - 2;
    while (i >= 0 && a[i] >= a[i + 1]) i--;
    if (i < 0) return 0;
    int j = len - 1;
    while (a[j] <= a[i]) j--;
    int t = a[i]; a[i] = a[j]; a[j] = t;
    for (int l = i + 1, r = len - 1; l < r; l++, r--) { t = a[l]; a[l] = a[r]; a[r] = t; }
    return 1;
}

int main(int argc, char **argv) {
    int nmin = atoi(argv[1]), nmax = atoi(argv[2]);
    for (int n = nmin; n <= nmax; n++) {
        int m = n + 1;
        long long sb[64], binom[64][64];
        for (int a = 0; a <= m; a++) { binom[a][0] = 1; for (int b = 1; b <= a; b++) binom[a][b] = binom[a-1][b-1] + (b < a ? binom[a-1][b] : 0); }
        for (int k = 0; k <= m; k++) sb[k] = (k % 2 ? -1 : 1) * binom[m][k];
        long long res[32] = {0}, cnt[32] = {0};
        int seq[64], fol[64], pi[64], vis[64];
        for (int i = 0; i < m; i++) seq[i] = i;
        do {
            for (int t = 0; t < m; t++) fol[seq[t]] = seq[(t + 1) % m];
            for (int i = 0; i < m; i++) { pi[i] = fol[(i + 1) % m]; vis[i] = 0; }
            int kappa = 0;
            for (int i = 0; i < m; i++) if (!vis[i]) { kappa++; int j = i; while (!vis[j]) { vis[j] = 1; j = pi[j]; } }
            long long w = 1; int p = m - 1, g = pi[p], d = 1;
            while (g != p) { w += 1 + (long long)d * sb[m - 1 - g]; g = pi[g]; d++; }
            int h = (m - kappa) / 2;
            res[h] += w; cnt[h]++;
        } while (next_perm(seq + 1, m - 1));
        printf("n=%d B:", n);
        for (int h = 0; 2 * h <= n; h++) printf(" %lld", res[h]);
        printf("   counts:");
        for (int h = 0; 2 * h <= n; h++) printf(" %lld", cnt[h]);
        printf("\n");
        fflush(stdout);
    }
    return 0;
}
