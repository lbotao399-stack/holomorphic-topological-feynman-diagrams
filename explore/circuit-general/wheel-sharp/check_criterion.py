"""[chk] exact convergence criterion for integer wheel monomials and the margin identity.
Criterion: I_q(W_n;alpha) converges  <=>  1 <= a_i, rho_i <= q-1,  sum_i rho_i > q,  L <= q-2,
where L = [max_i (c_i+d_i) - min_i (c_i-d_i)]/2, d_i = rho_i - 1, c_i - c_{i-1} = 2a_i + rho_{i-1} + rho_i - 2q.
Brute force: sum_{e in S} alpha_e > q h(S) for every nonempty proper edge set S (paper eq. periods:power-counting).
Margin identity: for the cyclic interval of rim vertices i+1..j (spokes i+1..j, rim edges i+1..j-1),
  2 margin = 2q + c_j - c_i - rho_i - rho_j = 2(q-1) - [(c_i+d_i) - (c_j-d_j)]."""
import itertools, sys, time
import numpy as np

def edges(n):
    return [(0, i) for i in range(1, n + 1)] + [(i, i % n + 1) for i in range(1, n + 1)]

def subsets(n):
    E = edges(n); m = 2 * n
    rows, ranks = [], []
    for mask in range(1, (1 << m) - 1):
        par = list(range(n + 1)); comp = n + 1
        def f(x):
            while par[x] != x:
                par[x] = par[par[x]]; x = par[x]
            return x
        k = 0
        for e in range(m):
            if mask >> e & 1:
                k += 1
                u, v = E[e]; ru, rv = f(u), f(v)
                if ru != rv:
                    par[ru] = rv; comp -= 1
        rows.append([(mask >> e) & 1 for e in range(m)])
        ranks.append(k - (n + 1) + comp)          # cycle rank on the full vertex set
    return np.array(rows, dtype=np.int64), np.array(ranks, dtype=np.int64)

def criterion(sp, rim, q):
    n = len(sp)
    if any(not 1 <= v <= q - 1 for v in (*sp, *rim)) or sum(rim) <= q:
        return False
    c = 0; lo = None; hi = None
    for i in range(n):
        c += 2 * sp[i] + rim[i - 1] + rim[i] - 2 * q
        d = rim[i] - 1
        lo = c - d if lo is None else min(lo, c - d)
        hi = c + d if hi is None else max(hi, c + d)
    assert c == 0
    return (hi - lo) // 2 <= q - 2

def comps(total, k, lo, hi):
    if k == 0:
        if total == 0:
            yield ()
        return
    for v in range(max(lo, total - hi * (k - 1)), min(hi, total - lo * (k - 1)) + 1):
        for r in comps(total - v, k - 1, lo, hi):
            yield (v,) + r

t0 = time.time()
plan = [(3, q) for q in range(2, 8)] + [(4, q) for q in range(2, 6)] + [(5, q) for q in range(2, 5)] + [(6, 2), (6, 3)]
for n, q in plan:
    A, H = subsets(n)
    cfgs = np.array(list(comps(n * q, 2 * n, 1, q)), dtype=np.int64)   # all alpha in [1,q]^(2n) with sum nq
    conv = np.ones(len(cfgs), dtype=bool)
    for start in range(0, len(A), 256):
        blk = A[start:start + 256]
        conv &= ((cfgs @ blk.T) > q * H[start:start + 256][None, :]).all(axis=1)
    crit = np.array([criterion(tuple(a[:n]), tuple(a[n:]), q) for a in cfgs])
    # margin identity on every configuration with all powers < q
    bad_margin = 0
    for a in cfgs:
        sp, rim = a[:n], a[n:]
        if max(a) >= q:
            continue
        cc = [0] * n; c = 0
        for i in range(n):
            c += 2 * sp[i] + rim[i - 1] + rim[i] - 2 * q
            cc[i] = c
        for i in range(n):
            for j in range(n):
                if i == j:
                    continue
                # vertices i+1..j (cyclic, 0-based rim vertex k has spoke sp[k], rim edge k joins k,k+1)
                verts = []; k = (i + 1) % n
                while True:
                    verts.append(k)
                    if k == j:
                        break
                    k = (k + 1) % n
                tot = sum(sp[k] for k in verts) + sum(rim[k] for k in verts[:-1])
                h = len(verts) - 1
                margin = tot - q * h
                rhs = 2 * (q - 1) - ((cc[i] + rim[i] - 1) - (cc[j] - (rim[j] - 1)))
                bad_margin += (2 * margin != rhs) or (2 * margin != 2 * q + cc[j] - cc[i] - rim[i] - rim[j])
    print('n=%d q=%d: monomials with alpha in [1,q] %7d, convergent %6d, criterion disagreements %d, margin-identity failures %d (%.1fs)'
          % (n, q, len(cfgs), conv.sum(), (conv != crit).sum(), bad_margin, time.time() - t0), flush=True)
