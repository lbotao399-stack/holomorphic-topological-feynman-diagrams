#!/usr/bin/env python3
"""Operatope arXiv:2207.14321 bootstrap dimension counts: rows 39 ((84)-(85)), 46 ((95), Sec. 4.6), 54 ((113), Sec. 4.8).

Generic ansatz.  f is a polynomial in 2-vectors lambda (SU(2) vectors) and loop variables Z (SU(2) covectors),
homogeneous of Z-degree m and lambda-degree m + w (w = 2, 4, 6: 'weight' of Sec. 4).  SU(2) invariance:
Cartan weight 0 and annihilated by X+ = sum lambda^1 d/dlambda^2 - sum Z^2 d/dZ^1 ((85)); the invariant space
is the integer nullspace of X+ on weight-0 monomials (no invariant theory assumed).
Functional relations are imposed at integer sample points (exact rationals).  Sampled equations are implied by
the identities, so  dim(sampled kernel) >= dim(true kernel); a sampled kernel 0 proves uniqueness, a sampled
kernel 1 together with an exactly verified kernel vector proves dimension 1.
Pairings: a.Z = a^1 Z^1 + a^2 Z^2, (a^b) = a^1 b^2 - a^2 b^1.  htk: I^{S1} = (-1)^{n(n+1)/2} K_htk, edges lexicographic.
"""
import sys, os, random, time
sys.dont_write_bytecode = True
sys.stdout.reconfigure(line_buffering=True)
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.normpath(os.path.join(HERE, '..', '..', 'code')))
from fractions import Fraction as F
from math import comb, factorial
import itertools
import flint
import sympy as sp
from htk import Graph, sp_reduce

OK = {}
def rec(key, cond):
    OK[key] = OK.get(key, True) and bool(cond)
    return bool(cond)
T0 = time.time()

# ------------------------------------------------------------------ monomials, SU(2) invariant basis
def compositions(nv, d):
    if nv == 0:
        if d == 0:
            yield ()
        return
    if nv == 1:
        yield (d,)
        return
    for k in range(d + 1):
        for rest in compositions(nv - 1, d - k):
            yield (k,) + rest

def inv_basis(kinds, dL, dZ):
    """kinds: 'v' (vector) / 'c' (covector) per object; variables (obj,comp) -> index 2*obj+comp."""
    vv = [i for i, k in enumerate(kinds) if k == 'v']
    cc = [i for i, k in enumerate(kinds) if k == 'c']
    nvar = 2 * len(kinds)
    def wt(e):
        w = 0
        for i in vv:
            w += e[2 * i] - e[2 * i + 1]
        for i in cc:
            w += -e[2 * i] + e[2 * i + 1]
        return w
    mons = []
    for ev in compositions(2 * len(vv), dL):
        for ec in compositions(2 * len(cc), dZ):
            e = [0] * nvar
            for k, i in enumerate(vv):
                e[2 * i], e[2 * i + 1] = ev[2 * k], ev[2 * k + 1]
            for k, i in enumerate(cc):
                e[2 * i], e[2 * i + 1] = ec[2 * k], ec[2 * k + 1]
            if wt(e) == 0:
                mons.append(tuple(e))
    rows = {}
    entries = []
    for j, e in enumerate(mons):
        for i in vv:      # lambda^1 d/dlambda^2
            if e[2 * i + 1]:
                f = list(e); f[2 * i] += 1; f[2 * i + 1] -= 1
                entries.append((rows.setdefault(tuple(f), len(rows)), j, e[2 * i + 1]))
        for i in cc:      # -Z^2 d/dZ^1
            if e[2 * i]:
                f = list(e); f[2 * i] -= 1; f[2 * i + 1] += 1
                entries.append((rows.setdefault(tuple(f), len(rows)), j, -e[2 * i]))
    M = flint.fmpz_mat(max(len(rows), 1), len(mons))
    for r, j, v in entries:
        M[r, j] += v
    N, nul = M.nullspace()
    basis = flint.fmpz_mat(nul, len(mons))
    for b in range(nul):
        for j in range(len(mons)):
            basis[b, j] = N[j, b]
    return mons, basis, nul

class Space:
    def __init__(self, kinds, w, m):
        self.kinds, self.m = kinds, m
        self.mons, self.B, self.d = inv_basis(kinds, m + w, m)
    def basis_vals(self, args):
        """args: list of integer 2-vectors per object -> values of the basis polynomials"""
        comps = [int(c) for a in args for c in a]
        assert all(F(c) == x for c, x in zip(comps, [x for a in args for x in a]))
        maxe = max(max(e) for e in self.mons) if self.mons else 0
        pw = [[1] for _ in comps]
        for k, c in enumerate(comps):
            for _ in range(maxe):
                pw[k].append(pw[k][-1] * c)
        col = flint.fmpz_mat(len(self.mons), 1)
        for j, e in enumerate(self.mons):
            v = 1
            for k, ex in enumerate(e):
                if ex:
                    v *= pw[k][ex]
            col[j, 0] = v
        v = self.B * col
        return [F(int(v[i, 0])) for i in range(self.d)]
    def value(self, coeffs, args):
        return sum((c * x for c, x in zip(coeffs, self.basis_vals(args))), F(0))

def solve_system(rows, rhs, d):
    """exact: rank of the homogeneous part, consistency, unique solution if rank = d"""
    if not rows:
        return d, True, None
    A = flint.fmpq_mat(len(rows), d)
    Ab = flint.fmpq_mat(len(rows), d + 1)
    for i, (r, b) in enumerate(zip(rows, rhs)):
        for j, x in enumerate(r):
            A[i, j] = flint.fmpq(x.numerator, x.denominator)
            Ab[i, j] = A[i, j]
        Ab[i, d] = flint.fmpq(b.numerator, b.denominator)
    rk = A.rank()
    consistent = Ab.rank() == rk
    sol = None
    if rk == d and consistent:
        R, _ = Ab.rref()
        sol = [F(int(R[i, d].p), int(R[i, d].q)) for i in range(d)]
    return d - rk, consistent, sol

# ------------------------------------------------------------------ vectors, htk, f_tri series
def vadd(*vs):
    return tuple(sum(c) for c in zip(*vs))
def vneg(a):
    return tuple(-c for c in a)
def dot(a, b):
    return a[0] * b[0] + a[1] * b[1]
def wedge(a, b):
    return a[0] * b[1] - a[1] * b[0]
rng = random.Random(2207143211)
def ri(k=9):
    return (F(rng.randint(-k, k)), F(rng.randint(-k, k)))

_red = {}
def Iser(labels, edges, lam, z, N):
    key = (tuple(labels), tuple(edges))
    if key not in _red:
        idx = {v: i for i, v in enumerate(labels)}
        _red[key] = sp_reduce(Graph(len(labels), [(idx[a], idx[b]) for a, b in edges]), D=2)
    n = len(edges) - len(labels) + 1
    Ks = _red[key].taylor([[lam[v][0], lam[v][1]] for v in labels[:-1]], [list(z.get(e, (F(0), F(0)))) for e in edges], N)
    return [(-1) ** (n * (n + 1) // 2) * F(k) for k in Ks]
TRI = ([1, 2, 3], [(1, 2), (1, 3), (2, 3)])
BI = ([1, 2, 3, 4], [(1, 3), (1, 4), (2, 3), (2, 4), (3, 4)])
TT = ([1, 2, 3, 4, 5], [(1, 3), (1, 5), (2, 4), (2, 5), (3, 4), (3, 5), (4, 5)])
def ftri_htk(l1, l2, Z, N):
    return Iser(*TRI, {1: l1, 2: l2}, {(1, 2): Z}, N)
def fbi_htk(l1, l2, l3, Z1, Z2, N):
    return Iser(*BI, {1: l1, 2: l2, 3: l3}, {(3, 4): Z1, (2, 4): Z2}, N)

# polynomials in Z components: dict exps -> F
def padd(*ps):
    out = {}
    for p in ps:
        for k, v in p.items():
            out[k] = out.get(k, 0) + v
    return {k: v for k, v in out.items() if v != 0}
def pscale(c, p):
    return {k: c * v for k, v in p.items()} if c else {}
def pmul(p, q, M):
    out = {}
    for a, x in p.items():
        for b, y in q.items():
            e = tuple(i + j for i, j in zip(a, b))
            if sum(e) <= M:
                out[e] = out.get(e, 0) + x * y
    return {k: v for k, v in out.items() if v != 0}
def plin(coefs):
    nv = len(coefs)
    return {tuple(1 if j == i else 0 for j in range(nv)): F(c) for i, c in enumerate(coefs) if c != 0}
def pone(nv):
    return {(0,) * nv: F(1)}
def ppow(p, k, M, nv):
    out = pone(nv)
    for _ in range(k):
        out = pmul(out, p, M)
    return out
def pdiff(p, var, k=1):
    out = {}
    for e, v in p.items():
        if e[var] >= k:
            f = list(e); f[var] -= k
            c = v
            for i in range(k):
                c *= e[var] - i
            out[tuple(f)] = out.get(tuple(f), 0) + c
    return out
def pdeg(p, m):
    return {e: v for e, v in p.items() if sum(e) == m}
def peval(p, vals):
    tot = F(0)
    for e, v in p.items():
        t = v
        for x, k in zip(vals, e):
            if k:
                t *= x ** k
        tot += t
    return tot

def ftri_poly(a, b, Wlin, M, nv):
    """f_tri[a,b;W] = (a^b) sum_{p,q} (b.W)^p (-a.W)^q/(p+q+2)!, W linear in nv Z-variables (list of 2 linear polys)"""
    u = padd(pscale(b[0], Wlin[0]), pscale(b[1], Wlin[1]))
    v = padd(pscale(-a[0], Wlin[0]), pscale(-a[1], Wlin[1]))
    up = [ppow(u, k, M, nv) for k in range(M + 1)]
    vp = [ppow(v, k, M, nv) for k in range(M + 1)]
    out = {}
    for p in range(M + 1):
        for q in range(M + 1 - p):
            out = padd(out, pscale(F(1, factorial(p + q + 2)), pmul(up[p], vp[q], M)))
    return pscale(wedge(a, b), out)

# check the series against htk
okser = True
for _ in range(3):
    l1, l2, Z = ri(), ri(), ri()
    P = ftri_poly(l1, l2, [plin([1, 0]), plin([0, 1])], 6, 2)
    okser &= [peval(pdeg(P, m), Z) for m in range(7)] == ftri_htk(l1, l2, Z, 6)
rec('39', okser)
print("f_tri[l1,l2;Z] = (l1^l2) sum_{p,q} (l2.Z)^p (-l1.Z)^q/(p+q+2)!  [(72) relabelled 1->2->3->1] = I^S1_tri(z12 = Z) to O(Z^6):", okser)

# ================================================================== row 39: f_tri
print("== row 39: (84) + (76) + weight 2 + SU(2) (85) order by order")
MT = 6
def boot_tri(variant, MT, report=True):
    sol = {}
    dims = []
    for m in range(MT + 1):
        S = Space(['v', 'v', 'c'], 2, m)
        rows76, rows84, rhs84 = [], [], []
        for _ in range(S.d + 6):
            l1, l2, l3, Z = ri(), ri(), ri(), ri()
            a = S.basis_vals([l1, l2, Z]); b = S.basis_vals([l2, l1, vneg(Z)])
            rows76.append([x + y for x, y in zip(a, b)])
            A, Bv, C, D = (vadd(l1, l2), l3), (l1, vneg(vadd(l1, l3))), (vadd(l1, l3), l2), (l1, l2)
            vA, vB, vC, vD = (S.basis_vals([*X, Z]) for X in (A, Bv, C, D))
            sg = (-1) ** m
            if variant == 'corrected':      # third term f[l1+l3,l2;-Z]
                rows84.append([x + sg * (y + z - w) for x, y, z, w in zip(vA, vB, vC, vD)])
            else:                            # printed: third term f[l1+l3,l2;+Z]
                rows84.append([x + sg * (y - w) + z for x, y, z, w in zip(vA, vB, vC, vD)])
            rhs = F(0)
            for k in range(1, m + 1):
                Sk = sol[m - k][0]
                rhs -= F(dot(l1, Z) ** k, factorial(k)) * Sk.value(sol[m - k][1], [*A, Z])
            rhs84.append(rhs)
        k76, _, _ = solve_system(rows76, [F(0)] * len(rows76), S.d)
        kall, cons, s = solve_system(rows76 + rows84, [F(0)] * len(rows76) + rhs84, S.d)
        k84h, _, _ = solve_system(rows76 + rows84, [F(0)] * (2 * len(rows76)), S.d)
        if m == 0:
            # normalization: f_0 = I^S1_tri at z = 0
            l1, l2 = ri(), ri()
            val = S.basis_vals([l1, l2, (F(0), F(0))])
            k0, cons, s = solve_system(rows76 + rows84 + [val], [F(0)] * (2 * len(rows76)) + [ftri_htk(l1, l2, (F(0), F(0)), 0)[0]], S.d)
        dims.append((m, S.d, k76, k84h, cons))
        if s is None:
            return dims, sol, m
        sol[m] = (S, s)
    return dims, sol, None
dims, soltri, fail = boot_tri('corrected', MT)
for m, d, k76, k84, cons in dims:
    print("  m=%d: SU(2)+weight dim %d; with (76): %d; with (76)+(84) homogeneous kernel: %d; inhomogeneous system consistent: %s"
          % (m, d, k76, k84, cons))
uniq = all(k84 == (1 if m == 0 else 0) and cons for m, d, k76, k84, cons in dims) and fail is None
match = True
for _ in range(3):
    l1, l2, Z = ri(), ri(), ri()
    h = ftri_htk(l1, l2, Z, MT)
    match &= all(soltri[m][0].value(soltri[m][1], [l1, l2, Z]) == h[m] for m in range(MT + 1))
rec('39', uniq and match)
print("  (84) [third term f[l1+l3,l2;-Z], as recorded in lit_op] + (76) + SU(2) + weight 2: kernel 1 at m=0 (normalization), 0 for 1<=m<=%d;"
      " bootstrapped f_tri = I^S1_tri = (75) to O(Z^%d): %s" % (MT, MT, uniq and match))
dimsp, solp, failp = boot_tri('printed', 4)
print("  printed (84) (third term f[l1+l3,l2;+Z]) + (76) + SU(2): kernels %s; system inconsistent at m = %s"
      % ([k for _, _, _, k, _ in dimsp], failp))
rec('39', failp is not None)

# ================================================================== row 46: f_bi
print("== row 46: (95) + SU(2) + reflections (90), (91) to O(z^2)")
MB = 2
NZ = 4      # Z variables: Z1^1, Z1^2, Z2^1, Z2^2
Z1L, Z2L = [plin([1, 0, 0, 0]), plin([0, 1, 0, 0])], [plin([0, 0, 1, 0]), plin([0, 0, 0, 1])]
def source95(l1, l2, l3, l4, M):
    """f_tri[l1, l4 + d_{Z2}; Z1] f_tri[-l2-l3, l2; -Z1+Z2] as a polynomial in (Z1, Z2) to degree M"""
    G = ftri_poly(vneg(vadd(l2, l3)), l2, [padd(Z2L[0], pscale(-1, Z1L[0])), padd(Z2L[1], pscale(-1, Z1L[1]))], M + 1, NZ)
    out = {}
    # first factor: (l1 ^ mu) sum_{n,k} (mu.Z1)^n (-l1.Z1)^k/(n+k+2)!, mu = l4 + d_{Z2}
    for n in range(M + 1):
        for k in range(M + 1 - n):
            c = F(1, factorial(n + k + 2))
            mlz = ppow(padd(pscale(-l1[0], Z1L[0]), pscale(-l1[1], Z1L[1])), k, M, NZ)
            # (l1^mu)(mu.Z1)^n = sum over mu-monomials (mu1)^a (mu2)^b times Z1 polys
            for j in range(n + 1):
                zpart = pmul(pscale(comb(n, j), pmul(ppow(Z1L[0], j, M, NZ), ppow(Z1L[1], n - j, M, NZ), M)), mlz, M)
                for (a, b, cf) in ((j, n - j + 1, l1[0]), (j + 1, n - j, -l1[1])):
                    if cf == 0:
                        continue
                    opG = {}
                    for i in range(a + 1):
                        for l in range(b + 1):
                            cc = comb(a, i) * comb(b, l) * l4[0] ** (a - i) * l4[1] ** (b - l)
                            if cc:
                                opG = padd(opG, pscale(cc, pdiff(pdiff(G, 2, i), 3, l)))
                    out = padd(out, pscale(c * cf, pmul(zpart, opG, M)))
    return out
pts95 = []
for _ in range(60):
    l1, l2, l3, l4 = ri(5), ri(5), ri(5), ri(5)
    Z1, Z2 = ri(5), ri(5)
    Sp = source95(l1, l2, l3, l4, MB)
    pts95.append((l1, l2, l3, l4, Z1, Z2, [peval(pdeg(Sp, m), Z1 + Z2) for m in range(MB + 1)]))
print("  source term of (95) computed for %d sample points (%.1f s)" % (len(pts95), time.time() - T0))
solbi = {}
dimsbi = []
for m in range(MB + 1):
    S = Space(['v', 'v', 'v', 'c', 'c'], 4, m)
    rsym, rhsym, r95, rh95 = [], [], [], []
    for (l1, l2, l3, l4, Z1, Z2, Sm) in pts95:
        # (90), (91) at the bitriangle point (l1,l2,l3;Z1,Z2), l4b = -l1-l2-l3
        l4b = vneg(vadd(l1, l2, l3))
        a = S.basis_vals([l1, l2, l3, Z1, Z2])
        b90 = S.basis_vals([l2, l1, l3, vadd(Z1, vneg(Z2)), vneg(Z2)])
        b91 = S.basis_vals([l1, l2, l4b, vneg(Z1), vneg(Z2)])
        rsym.append([x - y for x, y in zip(a, b90)])
        rsym.append([x - y for x, y in zip(a, b91)])
        h90 = h91 = F(0)
        for k in range(1, m + 1):
            Sk, ck = solbi[m - k]
            h90 += F(dot(l4b, Z2) ** k, factorial(k)) * Sk.value(ck, [l2, l1, l3, vadd(Z1, vneg(Z2)), vneg(Z2)])
            h91 += F((-dot(l2, Z2)) ** k, factorial(k)) * Sk.value(ck, [l1, l2, l4b, vneg(Z1), vneg(Z2)])
        rhsym += [h90, h91]
        # (95) at the sliding-graph point (l1..l4; Z1, Z2)
        A1 = [l1, vadd(l2, l3), l4, Z1, Z2]
        A2 = [l1, l3, vadd(l2, l4), Z1, Z2]
        A3 = [l1, l2, vneg(vadd(l1, l2, l4)), vneg(Z1), vneg(Z2)]
        v1, v2, v3 = S.basis_vals(A1), S.basis_vals(A2), S.basis_vals(A3)
        r95.append([x - y - z for x, y, z in zip(v1, v2, v3)])
        E1 = dot(l4, Z1) + dot(vadd(l2, l3), Z2)
        E2 = dot(l4, Z1)
        h = Sm[m]
        for k in range(1, m + 1):
            Sk, ck = solbi[m - k]
            h -= F(E1 ** k, factorial(k)) * (Sk.value(ck, A1) - Sk.value(ck, A2)) - F(E2 ** k, factorial(k)) * Sk.value(ck, A3)
        rh95.append(h)
    ksym, _, _ = solve_system(rsym, [F(0)] * len(rsym), S.d)
    k95, _, _ = solve_system(r95, [F(0)] * len(r95), S.d)
    kall, cons, s = solve_system(rsym + r95, rhsym + rh95, S.d)
    dimsbi.append((m, S.d, ksym, k95, kall, cons, len(rsym) + len(r95)))
    print("  m=%d: SU(2)+weight dim %d; kernel with (90),(91): %d; with (95) alone: %d; with (90),(91),(95): %d; consistent: %s (%d sampled equations, %.1f s)"
          % (m, S.d, ksym, k95, kall, cons, len(rsym) + len(r95), time.time() - T0))
    if s is None:
        break
    solbi[m] = (S, s)
match = True
for _ in range(3):
    l1, l2, l3, Z1, Z2 = ri(), ri(), ri(), ri(), ri()
    h = fbi_htk(l1, l2, l3, Z1, Z2, MB)
    match &= all(solbi[m][0].value(solbi[m][1], [l1, l2, l3, Z1, Z2]) == h[m] for m in range(MB + 1))
f96 = lambda a, b, c: F(1, 24) * wedge(a, vadd(b, c, c)) * wedge(b, vadd(a, c, c))
ok96 = all(solbi[0][0].value(solbi[0][1], [a, b, c, (0, 0), (0, 0)]) == f96(a, b, c) for a, b, c in [(ri(), ri(), ri()) for _ in range(3)])
uniqb = all(kall == 0 and cons for (m, d, ks, k9, kall, cons, ne) in dimsbi) and len(solbi) == MB + 1
rec('46', uniqb and match and ok96)
print("  (95) as printed + (90) + (91) + SU(2) + weight 4: unique solution for m = 0..%d: %s; = I^S1_bi (htk, z34 = Z1, z24 = Z2) to O(z^%d): %s;"
      " m = 0 part = (96): %s" % (MB, uniqb, MB, match, ok96))

# ================================================================== row 54: f_tt at z = 0
print("== row 54: (113) at z = 0 + SU(2): free coefficients; (107); (118) at z = 0; (119)")
S6 = Space(['v', 'v', 'v', 'v'], 6, 0)
Sb0, cb0 = solbi[0]
Sb1, cb1 = solbi[1]
def fbi0_op(a, nu, c, G, nvz):
    """f_bi_0[a, nu + d, c] applied to G (poly in nvz Z-variables; d = (d_0, d_1) on the first two), at Z = 0"""
    coef = {}
    for b in range(Sb0.d):
        if cb0[b] == 0:
            continue
        for j, e in enumerate(Sb0.mons):
            bj = int(Sb0.B[b, j])
            if bj == 0:
                continue
            v = cb0[b] * bj * a[0] ** e[0] * a[1] ** e[1] * c[0] ** e[4] * c[1] ** e[5]
            coef[(e[2], e[3])] = coef.get((e[2], e[3]), 0) + v
    tot = F(0)
    for (i, j), cf in coef.items():
        if cf == 0:
            continue
        for ii in range(i + 1):
            for jj in range(j + 1):
                cc = comb(i, ii) * comb(j, jj) * nu[0] ** (i - ii) * nu[1] ** (j - jj)
                if cc == 0:
                    continue
                e = [0] * nvz; e[0] += ii; e[1] += jj
                tot += cf * cc * G.get(tuple(e), F(0)) * factorial(ii) * factorial(jj)
    return tot
def src113(l1, l2, l3, l4, l5):
    """f_bi[l2, l5 + d_{Z3}, l4; .] f_tri[l1, -l1-l3; -Z3] at all z = 0 (d acting on the triangle factor)"""
    G = ftri_poly(l1, vneg(vadd(l1, l3)), [plin([-1, 0]), plin([0, -1])], 4, 2)
    return fbi0_op(l2, l5, l4, G, 2)
def fbi1_grad(l, slot):
    """d f_bi_1 / d Z_slot (components) at lambdas l"""
    zero = (F(0), F(0))
    out = []
    for e in ((F(1), F(0)), (F(0), F(1))):
        args = [*l, e, zero] if slot == 0 else [*l, zero, e]
        out.append(Sb1.value(cb1, args))
    return tuple(out)
def ftri0_op(a, nu, grad, f0):
    """(1/2)(a ^ (nu + d)) applied: (1/2)[(a^nu) f0 + a^1 grad_2 - a^2 grad_1]"""
    return F(1, 2) * (wedge(a, nu) * f0 + a[0] * grad[1] - a[1] * grad[0])
rows113, rh113, rows107p, rows107m, rows118, rh118, rh118c, pieces = [], [], [], [], [], [], [], []
for _ in range(S6.d + 10):
    l1, l2, l3, l4, l5 = ri(5), ri(5), ri(5), ri(5), ri(5)
    l6 = vneg(vadd(l1, l2, l3, l4, l5))
    v1 = S6.basis_vals([l2, l1, l4, l5]); v2 = S6.basis_vals([l2, vadd(l1, l3), l4, l5]); v3 = S6.basis_vals([l3, l2, vadd(l1, l5), l4])
    rows113.append([x - y - z for x, y, z in zip(v1, v2, v3)])
    rh113.append(src113(l1, l2, l3, l4, l5))
    a = S6.basis_vals([l1, l2, l3, l4]); b = S6.basis_vals([l2, l1, l4, l3])
    rows107p.append([x - y for x, y in zip(a, b)])
    rows107m.append([x + y for x, y in zip(a, b)])
    # (118) at z = 0
    l134 = vadd(l1, l3, l4)
    B1 = [l1, vneg(l134), l3]
    T1 = ftri0_op(l2, vadd(l2, l6), vneg(fbi1_grad(B1, 1)), Sb0.value(cb0, [*B1, (0, 0), (0, 0)]))   # printed: mu = l26 - d
    T1c = ftri0_op(l2, vadd(l2, l6), fbi1_grad(B1, 1), Sb0.value(cb0, [*B1, (0, 0), (0, 0)]))         # mu = l26 + d
    B2 = [l134, l2, l5]
    g1, g2 = fbi1_grad(B2, 0), fbi1_grad(B2, 1)
    T2 = ftri0_op(l1, vadd(l2, l3, l5), vadd(g1, g2), Sb0.value(cb0, [*B2, (0, 0), (0, 0)]))
    w1 = S6.basis_vals([l1, l2, l3, l5]); w2 = S6.basis_vals([l1, l2, l4, l6])
    rows118.append([x - y for x, y in zip(w1, w2)])
    rh118.append(-T1 + T2)          # printed (118): 0 = T1 - T2 + f_tt[l1,l2,l3,l5] - f_tt[l1,l2,l4,l6]
    rh118c.append(-T1c - T2)        # 0 = T1(l26 + d) + T2 + f_tt[l1,l2,l3,l5] - f_tt[l1,l2,l4,l6]
    T2m = ftri0_op(l1, vadd(l2, l3, l5), vneg(vadd(g1, g2)), Sb0.value(cb0, [*B2, (0, 0), (0, 0)]))
    pieces.append(((T1, T1c), (T2, T2m)))
zero = [F(0)] * len(rows113)
k113, c113, s113 = solve_system(rows113, rh113, S6.d)
k113h, _, _ = solve_system(rows113, zero, S6.d)
k107p, c107p, _ = solve_system(rows113 + rows107p, rh113 + zero, S6.d)
k107m, c107m, _ = solve_system(rows113 + rows107m, rh113 + zero, S6.d)
k118, c118, s118 = solve_system(rows113 + rows118, rh113 + rh118, S6.d)
k118c, c118c, _ = solve_system(rows113 + rows118, rh113 + rh118c, S6.d)
kfin, cfin, sfin = solve_system(rows113 + rows107m + rows118, rh113 + zero + rh118c, S6.d)
# all sign choices (s_d in T1, s_d' in T2, overall sign of T2): which are consistent with (113)?
alt = []
for i1, d1 in ((0, '-'), (1, '+')):
    for i2, d2 in ((0, '+'), (1, '-')):
        for s3 in (1, -1):
            rh = [-P[0][i1] - s3 * P[1][i2] for P in pieces]
            kk, cc, _ = solve_system(rows113 + rows118, rh113 + rh, S6.d)
            if cc:
                alt.append("T1: l26 %s d, T2: l235 %s d, sign of T2 %+d" % (d1, d2, s3))
print("  SU(2) invariants of degree 6 in l1..l4: dim %d" % S6.d)
print("  (113) at z=0: homogeneous kernel %d, system consistent %s;  + (107) printed sign: kernel %d, consistent %s;"
      "  + (107) with the minus sign (lit_op): kernel %d, consistent %s" % (k113h, c113, k107p, c107p, k107m, c107m))
# exact kernel vector of (113)_hom: verify symbolically
hk = flint.fmpq_mat(len(rows113), S6.d)
for i, r in enumerate(rows113):
    for j, x in enumerate(r):
        hk[i, j] = flint.fmpq(x.numerator, x.denominator)
R, rk = hk.rref()
piv = []
for i in range(rk):
    for j in range(S6.d):
        if R[i, j] != 0:
            piv.append(j); break
free = [j for j in range(S6.d) if j not in piv]
kv = [F(0)] * S6.d
if len(free) == 1:
    kv[free[0]] = F(1)
    for i, j in enumerate(piv):
        kv[j] = -F(int(R[i, free[0]].p), int(R[i, free[0]].q))
L = [sp.symbols('a%d b%d' % (i, i)) for i in range(1, 6)]
def symf(coeffs, args):
    comps = [c for a in args for c in a]
    tot = 0
    for b in range(S6.d):
        if coeffs[b] == 0:
            continue
        for j, e in enumerate(S6.mons):
            if S6.B[b, j] != 0:
                tot += sp.Rational(coeffs[b].numerator, coeffs[b].denominator) * int(S6.B[b, j]) * sp.Mul(*[x ** k for x, k in zip(comps, e)])
    return tot
sadd = lambda *vs: tuple(sum(c) for c in zip(*vs))
if len(free) == 1:
    l1s, l2s, l3s, l4s, l5s = L
    ex = sp.expand(symf(kv, [l2s, l1s, l4s, l5s]) - symf(kv, [l2s, sadd(l1s, l3s), l4s, l5s]) - symf(kv, [l3s, l2s, sadd(l1s, l5s), l4s]))
    kv_exact = ex == 0
    exm = sp.expand(symf(kv, [l1s, l2s, l3s, l4s]) + symf(kv, [l2s, l1s, l4s, l3s]))
    kv_107 = exm == 0
else:
    kv_exact = kv_107 = False
rec('54', k113h == 1 and c113 and kv_exact and k107m == 1 and c107m and kv_107 and not c107p)
rec('54', not c118 and c118c and kfin == 0 and cfin and len(alt) == 1)
print("  (113)_hom kernel vector verified symbolically (degree 6 in l1..l5): %s; it obeys (107) with the minus sign identically: %s"
      " -> (107) adds no constraint" % (kv_exact, kv_107))
print("  + (118) as printed at z=0 [first term f_tri[l2, l_{2+6} - d_{Z1'}], second term with -]: kernel %d, consistent %s (no solution)" % (k118, c118))
print("  + (118) with f_tri[l2, l_{2+6} + d_{Z1'}] and + on the second term: kernel %d, consistent %s; + (107) (minus) as well: kernel %d, consistent %s"
      % (k118c, c118c, kfin, cfin))
print("  scan of the 8 sign choices (d-sign in each f_tri slot, sign of the second term): consistent with (113) only for", alt)
# compare with (119) and htk
w_ = wedge
def f119(l1, l2, l3, l4):
    a12, a13, a14, a23, a24, a34 = w_(l1, l2), w_(l1, l3), w_(l1, l4), w_(l2, l3), w_(l2, l4), w_(l3, l4)
    return (F(1, 864) * a12 ** 3 + F(1, 288) * a13 * a12 ** 2 + F(1, 288) * a14 * a12 ** 2 - F(1, 96) * a13 * a23 * a12 - F(1, 96) * a14 * a23 * a12
            - F(1, 96) * a14 * a24 * a12 + F(1, 144) * a23 * a24 * a12 - F(1, 288) * a23 * a12 ** 2 - F(1, 288) * a24 * a12 ** 2
            + F(1, 288) * a14 ** 2 * a12 + F(1, 288) * a23 ** 2 * a12 + F(7, 96) * a34 ** 2 * a12 + F(1, 144) * a13 * a14 * a12
            - F(1, 48) * a13 * a14 * a23 + F(1, 96) * a13 ** 2 * a24 - F(1, 96) * a14 ** 2 * a24 + F(1, 96) * a14 * a23 ** 2
            - F(1, 96) * a13 * a24 ** 2 - F(1, 96) * a14 ** 2 * a23 - F(1, 48) * a13 * a14 * a24 + F(1, 48) * a13 * a23 * a24
            - F(1, 48) * a13 * a23 * a34 + F(1, 16) * a14 * a23 * a34 - F(1, 48) * a14 * a24 * a34 - F(1, 96) * a13 * a24 * a12
            + F(1, 96) * a13 * a23 ** 2 + F(1, 48) * a14 * a23 * a24 - F(1, 8) * a13 * a24 * a34)
cmp = []
for _ in range(4):
    l1, l2, l3, l4 = ri(), ri(), ri(), ri()
    v = S6.value(sfin, [l1, l2, l3, l4]) if sfin else None
    h = Iser(*TT, {1: l1, 2: l2, 3: l3, 4: l4}, {}, 0)[0]
    cmp.append((v, f119(l1, l2, l3, l4), h))
eq119 = all(v == p for v, p, h in cmp)
eqm119 = all(v == -p for v, p, h in cmp)
eqhtk = all(v == h for v, p, h in cmp)
print("  unique z=0 solution of (113)+(118, signs as above)+SU(2): = printed (119): %s; = -(119): %s; = I^S1_tritri (htk, lexicographic edges of (102)): %s"
      % (eq119, eqm119, eqhtk))
rec('54', eq119)
print("  sample (solution, (119), I^S1):", [tuple(str(x) for x in c) for c in cmp[:2]])

rows = ['39', '46', '54']
print("checks: generic weight-0 monomial ansatz, X+ nullspace (flint), exact sampled equations, htk I^S1 comparisons")
print("rows PASS:", [r for r in rows if OK.get(r)], "; FAIL:", [r for r in rows if not OK.get(r)])
print("RESULT Operatope bootstrap counts: replay %s (printed (84) third term, (107) sign, (118) d-sign and second-term sign recorded)"
      % ("PASS" if all(OK.get(r) for r in rows) else "FAIL"))
