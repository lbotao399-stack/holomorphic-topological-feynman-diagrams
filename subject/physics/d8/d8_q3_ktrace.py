"""Q3, formal sl_N: trace-number filtration of H^8 at weight (2,2,2,2), all momentum structures.
Every SL_4-invariant 8-cochain is a combination of alt([I][J] T_pi) (I, J 4-subsets of 0..7, overlap allowed;
FFT for SL_4).  S_k := span{alt([I][J] T_pi) : pi fpf with <= k cycles}; F_k := (S_k cap Z^8 + B^8)/B^8.
Classes in the basis (R44, V, U, K) of d8_q3_decomp; dim F_1..F_4.  N-independent (formal trace coordinates).
Closedness via C^9 coordinates (DiffPlan, 80 points per type); every closed combination is re-checked to lie in
span(R44, V, U, K) + B."""
import itertools
import numpy as np
from d8_lib import Log, H, PRIMES, np_rank_mod, np_solve_mod, tc, c7_generators, trace_cochain

log = Log(__file__)
p = PRIMES[0]
SUCC = {'R44': (1, 2, 3, 0, 5, 6, 7, 4), 'V': (1, 0, 3, 2, 5, 6, 7, 4), 'U': (1, 0, 3, 4, 2, 6, 7, 5),
        'K': (1, 0, 3, 2, 5, 4, 7, 6)}


def pivots(M):
    """pivot column indices of M over F_p (row reduction)."""
    M = np.array(M, dtype=np.int64) % p
    nr, nc = M.shape
    r, piv = 0, []
    for c in range(nc):
        if r == nr:
            break
        nz = np.nonzero(M[r:, c])[0]
        if len(nz) == 0:
            continue
        k = r + nz[0]
        if k != r:
            M[[r, k]] = M[[k, r]]
        M[r] = M[r] * pow(int(M[r, c]), p - 2, p) % p
        f = M[:, c].copy(); f[r] = 0
        nzr = np.nonzero(f)[0]
        if len(nzr):
            M[nzr] = (M[nzr] - np.outer(f[nzr], M[r]) % p) % p
        piv.append(c); r += 1
    return piv, M[:r]


def mm(X, Y):
    """X @ Y mod p without int64 overflow (Y split into 16-bit halves)."""
    X, Y = np.asarray(X, dtype=np.int64) % p, np.asarray(Y, dtype=np.int64) % p
    lo, hi = Y & 0xFFFF, Y >> 16
    return ((mm_small(X, hi) * 65536) % p + mm_small(X, lo)) % p


def mm_small(X, Y):
    """X @ Y mod p for Y < 2^16: products < 2^47; rows of X summed in blocks of 64."""
    out = np.zeros((X.shape[0], Y.shape[1]), dtype=np.int64)
    for s in range(0, X.shape[1], 64):
        out = (out + X[:, s:s + 64] @ Y[s:s + 64]) % p
    return out


def nullspace_rows(D):
    """basis of {x : x D = 0} over F_p (D: m x c)."""
    m = D.shape[0]
    piv, R = pivots(D.T)            # R: rref of D^T (rank x m)
    free = [j for j in range(m) if j not in piv]
    out = []
    for f in free:
        x = np.zeros(m, dtype=np.int64); x[f] = 1
        for i, c in enumerate(piv):
            x[c] = (-R[i, f]) % p
        out.append(x)
    return np.array(out, dtype=np.int64).reshape(-1, m)


rng = np.random.default_rng(5)
plan8 = tc.DiffPlan(7, H, 90, rng)
plan9 = tc.DiffPlan(8, H, 80, rng)
coords = lambda om: tc.coordinates(om, plan8.pts, plan8.tabs, p)
B = np.stack([plan8.apply(g, p) for g in c7_generators()])
rB = np_rank_mod(B, p)
A = np.vstack([coords(trace_cochain(s))[None] for s in SUCC.values()] + [B]).T
TYPES = tc.fpf_types(8)
pairs = list(itertools.combinations_with_replacement(list(itertools.combinations(range(8), 4)), 2))
log('types', TYPES, ' (I,J) pairs', len(pairs), ' rank B', rB, ' C^9 coordinates',
    sum(v.shape[0] for v in plan9.pts.values()))
W, D, typ = [], [], []
for lam in TYPES:
    pi = tc.canonical(lam)
    oms, rows = [], []
    for I, J in pairs:
        om = tc.Cochain(8, H)
        om.add_term(pi, {(I, J): 1}, 1)
        if om.data:
            oms.append(om); rows.append(coords(om))
    piv, _ = pivots(np.array(rows).T)
    for i in piv:
        W.append(rows[i]); D.append(plan9.apply(oms[i], p)); typ.append(len(lam))
    log('type %-14s: %4d nonzero cochains, span dim %d' % (lam, len(oms), len(piv)))
W, D, typ = np.array(W), np.array(D), np.array(typ)
log('dim C^8 (all types) =', np_rank_mod(W, p), ' rank d on it =', np_rank_mod(D, p))
for k in (1, 2, 3, 4):
    sel = np.nonzero(typ <= k)[0]
    X = nullspace_rows(D[sel])
    assert not np.any(mm(X, D[sel])) if len(X) else True
    Z = mm(X, W[sel]) if len(X) else np.zeros((0, W.shape[1]), dtype=np.int64)
    cls = []
    for z in Z:
        ok, x, _ = np_solve_mod(A, z, p)
        assert ok, 'closed combination outside span(basis)+B'
        cls.append([int(a) for a in x[:4]])
    C = np.array(cls, dtype=np.int64).reshape(-1, 4)
    r = np_rank_mod(C, p) if len(C) else 0
    cont = [np_rank_mod(np.vstack([C, np.eye(4, dtype=np.int64)[i][None]]), p) == r if len(C) else False
            for i in range(4)]
    log('F_%d: dim S_k = %d, dim (S_k cap Z) = %d, dim F_k = %d; contains R44 %s, V %s, U %s, K %s'
        % (k, len(sel), len(Z), r, *cont))
    if k == 3 and r:
        # is F_3 = span(R44, V, U)?
        log('   F_3 == span(R44, V, U):', r == 3 and all(cont[:3]))
log.close()
