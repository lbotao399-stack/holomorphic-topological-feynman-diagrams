r"""(H,T) = (1,1) position integrand, symbolic in t (sympy), fixed sets per direction.

Definition thm:fixed of the text with c_hol = 1, c_real = c (closed convention c = 1/2):
    P_e = t_e^{-3/2} e^{-(z_e zb_e + u_e^2)/t_e} (dzb_e - zb_e/t_e dt_e) ^ (du_e - c u_e/t_e dt_e).
Directions a = 0 (hol, X = zb, z a parameter), a = 1 (real, X = u).  Fixed set F_a, X_f given, plane waves
e^{lam_v z_v} (hol) on integrated v, kappa = 0, mu = 0.  Output: Omega^pos = pref * form,
    pref = varsigma * U_0^{-1} U_1^{-1/2} exp(expo_0 + expo_1),  form = {bitmask: sympy expr},
bits: dt_e -> e,  then dX bits supplied by the caller (dzb_v, du_v of non-root fixed vertices).
Normalized measure int e^{-|z|^2} d^2z/pi = int e^{-u^2} du/sqrt(pi) = 1; fiber orientation [dX^0_b][dX^1_b] first.
"""
from math import comb

import sympy as sp


def popcount(m):
    return bin(m).count("1")


def sign_merge(ma, mb):
    s, x = 1, ma
    while x:
        lo = x & -x
        if popcount(mb & (lo - 1)) & 1:
            s = -s
        x ^= lo
    return s


def wedge(a, b):
    out = {}
    for ma, ca in a.items():
        for mb, cb in b.items():
            if ma & mb:
                continue
            k = ma | mb
            v = ca * cb * sign_merge(ma, mb)
            out[k] = out.get(k, 0) + v
    return {k: v for k, v in out.items() if v != 0}


def fadd(a, b, c=1):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, 0) + c * v
    return {k: v for k, v in out.items() if v != 0}


def pf_wick(psibar, A, idx):
    if not idx:
        return {0: sp.Integer(1)}
    r, rest = idx[0], idx[1:]
    out = wedge(psibar[r], pf_wick(psibar, A, rest))
    if A is not None:
        for j, s in enumerate(rest):
            term = wedge(A[r][s], pf_wick(psibar, A, rest[:j] + rest[j + 1:]))
            out = fadd(out, term, -1 if j & 1 else 1)
    return out


def incidence(nv, edges):
    return [[(1 if v == a else 0) - (1 if v == b else 0) for v in range(nv)] for a, b in edges]


def left_kernel_int(B, b, N):
    """integer basis of {c in Z^N: sum_e c_e B[e][v] = 0, v in b}."""
    if not b:
        return [[1 if e == j else 0 for e in range(N)] for j in range(N)]
    Mt = sp.Matrix([[B[e][v] for e in range(N)] for v in b])
    rows = []
    for vec in Mt.nullspace():
        den = sp.ilcm(*[sp.fraction(x)[1] for x in vec])
        vv = [int(x * den) for x in vec]
        g = 0
        for x in vv:
            g = sp.igcd(g, x)
        rows.append([x // g for x in vv])
    return rows


def direction(kind, nv, edges, t, F, X, src, dbits, c=1):
    """One direction.  F: fixed vertices; X: {f: value} (hol: (z_f, zb_f)); src: {v: lam_v} (hol only);
    dbits: {f: bit} for fixed vertices carrying dX_f (others dX_f = 0)."""
    N = len(edges)
    B = incidence(nv, edges)
    b = [v for v in range(nv) if v not in F]
    f = [v for v in range(nv) if v in F]
    Lam = sp.Matrix(nv, nv, lambda v, w: sum(sp.Integer(B[e][v] * B[e][w]) / t[e] for e in range(N)))
    A = Lam.extract(b, b) if b else sp.zeros(0, 0)
    Ainv = A.inv() if b else A
    Lbf = Lam.extract(b, f) if b else sp.zeros(0, len(f))
    E = -Ainv * Lbf if b else sp.zeros(0, len(f))
    S = Lam.extract(f, f) - (Lbf.T * Ainv * Lbf if b else sp.zeros(len(f), len(f)))
    if kind == "hol":
        Xb = sp.Matrix([X[v][1] for v in f])
        Xh = sp.Matrix([X[v][0] for v in f])
        sig = sp.Matrix([src.get(v, 0) for v in b])
        expo = -(Xh.T * S * Xb)[0, 0]
        if b:
            expo += (sig.T * E * Xh)[0, 0]
            potb = Ainv * sig + E * Xb
    else:
        Xb = sp.Matrix([X[v] for v in f])
        expo = -(Xb.T * S * Xb)[0, 0]
        if b:
            potb = E * Xb
    pot = {}
    for i, v in enumerate(b):
        pot[v] = potb[i, 0]
    for j, v in enumerate(f):
        pot[v] = Xb[j, 0]
    Jbar = [sum(B[e][v] * pot[v] for v in range(nv) if B[e][v]) / t[e] for e in range(N)]
    C = left_kernel_int(B, b, N)
    m = N - len(b)
    assert len(C) == m
    G = sp.Matrix([[B[e][v] for e in range(N)] for v in b] + C)
    detG = G.det()
    BtB = sp.Matrix(len(b), len(b), lambda i, j: sum(B[e][b[i]] * B[e][b[j]] for e in range(N))) if b else sp.eye(0)
    dBtB = BtB.det() if b else sp.Integer(1)
    eps = sp.Rational(dBtB, 1) / detG
    if m >= 1:
        C[0] = [x * eps for x in C[0]]
        eps = sp.Integer(1)
    prodt = sp.Integer(1)
    for x in t:
        prodt *= x
    U = sp.factor(sp.together(prodt * (A.det() if b else sp.Integer(1))))
    M = sp.Matrix(m, m, lambda r, s: sum(C[r][e] * C[s][e] * t[e] for e in range(N)))
    if m:
        assert sp.simplify(M.det() - U) == 0
    cc = sp.Integer(1) if kind == "hol" else sp.nsimplify(c)
    psib = []
    for r in range(m):
        fm = {}
        for e in range(N):
            if C[r][e]:
                fm[1 << e] = fm.get(1 << e, 0) - cc * C[r][e] * Jbar[e]
                for v in f:
                    if B[e][v] and v in dbits:
                        fm[1 << dbits[v]] = fm.get(1 << dbits[v], 0) + C[r][e] * B[e][v]
        psib.append({k: sp.together(v) for k, v in fm.items() if v != 0})
    Acov = None
    if kind == "real" and m:
        Minv = M.inv()
        K = sp.Matrix(N, N, lambda e, g: sum(C[r][e] * Minv[r, s] * C[s][g] for r in range(m) for s in range(m)))
        Acov = [[{} for _ in range(m)] for _ in range(m)]
        for r in range(m):
            for s in range(m):
                tf = {}
                for e in range(N):
                    for g in range(N):
                        if e == g or not C[r][e] or not C[s][g]:
                            continue
                        v = cc * cc * sp.Rational(-1, 2) * C[r][e] * C[s][g] * K[e, g]
                        tf = fadd(tf, wedge({1 << e: sp.Integer(1)}, {1 << g: sp.Integer(1)}), v)
                Acov[r][s] = {k: sp.together(v) for k, v in tf.items()}
    Gform = pf_wick(psib, Acov, list(range(m))) if kind == "real" else pf_wick(psib, None, list(range(m)))
    return dict(U=U, expo=sp.together(expo), G=Gform, m=m, nb=len(b), eps=eps, S=S, E=E, Jbar=Jbar, C=C, M=M)


def omega_pos(nv, edges, t, dirspec, c=sp.Rational(1, 2)):
    """dirspec: [(kind, F, X, src, dbits)] in direction order (hol first).  Returns (pref, form, data)."""
    N = len(edges)
    D = len(dirspec)
    ds = [direction(k, nv, edges, t, F, X, src, db, c) for (k, F, X, src, db) in dirspec]
    sgn = comb(N, 2) * comb(D, 2) + sum(ds[a]["m"] * ds[b]["nb"] for a in range(D) for b in range(a + 1, D))
    vs = (-1) ** (sgn & 1)
    for d in ds:
        vs *= d["eps"]
    pref = vs
    for (k, *_), d in zip(dirspec, ds):
        pref *= d["U"] ** (-1 if k == "hol" else sp.Rational(-1, 2))
    expo = sum(d["expo"] for d in ds)
    form = {0: sp.Integer(1)}
    for d in ds:
        form = wedge(form, d["G"])
    form = {k: sp.together(v) for k, v in form.items()}
    return pref, expo, form, ds
