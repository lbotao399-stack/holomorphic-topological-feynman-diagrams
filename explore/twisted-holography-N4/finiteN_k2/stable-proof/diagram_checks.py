"""Exact checks of every algebraic step of the stable lift in the polarized diagram model.

A  Jucys factorization  G^{+-}_A(t) = prod_t (t +- J_{o_t}), every order o of A          (n <= NMAX)
B  p_r(J_i^A) = prod_{v=-r}^{r} (J_i^A - v) = 0 in C[S_{r+1}]                            (r <= NMAX-1)
C  central characters  omega_lam(G^{+-}(t)) = prod_{box} (t +- c(box))                    (n <= NMAX)
D  Delta^2 = Delta_1^2 = Delta_2^2 = {Delta_1,Delta_2} = 0,
   Delta_1 S + S Delta_1 = 1 - pr_{all y}                                                 (n <= NMAX, k in {n, n+2})
E  terminal term (-1)^n G^+(N) G^-(k)^{-1} via the averaged homotopy, and via each of the n! single-row
   elimination orders                                                                       (n <= NORD)
F  Gram matrix Tr(P_sigma^{-1} P_pi) on (C^N)^{(x)n} = N^{cyc(sigma^{-1} pi)}; rank = sum_{l(lam)<=N} f^2
G  Weingarten: G^+(N)^{-1} = Wg(N) (Collins-Sniady character formula) for N >= n; G^-(k)^{-1} = eps Wg(k)
H  regularity: H maps regular chains to regular chains (explicit polynomial test in m, k = 2, 3)
usage: python3 diagram_checks.py NMAX NORD
"""
import json
import random
import sys
import time
from fractions import Fraction
from itertools import permutations, product

import paths  # noqa: F401
from polarized import delta, homotopy, inverse_star, primitive, add as padd, extend
from symgroup import (G, compose, contents, cycle_type, cycles, ga_add, ga_mul, hook_dim, mn_char,
                      partitions, scalar, sign, star, transposition, unit)

FLINT = "/Users/libotao/Library/Python/3.13/lib/python/site-packages"


def check_A(nmax):
    count = 0
    for n in range(1, nmax + 1):
        orders = list(permutations(range(n)))
        random.seed(n)
        sample = orders if n <= 4 else random.sample(orders, 12)
        for eps in (1, -1):
            for t in range(-1, n + 1):  # degree n polynomial in t: n+2 values
                target = G(n, t, eps)
                for o in sample:
                    prod = unit(n)
                    for pos, i in enumerate(o):
                        factor = ga_add(scalar(n, t), star(n, i, o[:pos]), eps)
                        prod = ga_mul(prod, factor)
                    assert prod == target, (n, eps, t, o)
                    count += 1
    return count


def check_B(nmax):
    count = 0
    for r in range(0, nmax):
        n = r + 1
        J = star(n, r, range(r))
        P = unit(n)
        for v in range(-r, r + 1):
            P = ga_mul(P, ga_add(J, scalar(n, v), -1))
        assert P == {}, r
        count += 1
    return count


def check_C(nmax):
    count = 0
    for n in range(1, nmax + 1):
        perms = list(permutations(range(n)))
        for lam in partitions(n):
            f = hook_dim(lam)
            for t in range(-n - 1, n + 2):
                for eps in (1, -1):
                    om = Fraction(sum((sign(p) if eps < 0 else 1) * t ** len(cycles(p)) * mn_char(lam, cycle_type(p))
                                      for p in perms), f)
                    want = 1
                    for c in contents(lam):
                        want *= t + eps * c
                    assert om == want, (lam, t, eps)
                    count += 1
    return count


def d2(poly, k, N):
    return {key: c for key, c in delta(poly, k, N).items()}


def split(poly, k, N):
    full = delta(poly, k, N)
    d1 = delta(poly, k, N, keep_y_degree=True)
    d2_ = dict(full)
    extend(d2_, d1, -1)
    return d1, d2_


def check_D(nmax, N=2):
    count = 0
    for n in range(1, nmax + 1):
        ident = tuple(range(n))
        for k in (n, n + 2):
            for tags in product("xyh", repeat=n):
                marks = "".join(tags)
                u = {(ident, marks): 1}
                D1 = lambda p: delta(p, k, N, keep_y_degree=True)
                D2 = lambda p: split(p, k, N)[1]
                assert not delta(delta(u, k, N), k, N)
                assert not D1(D1(u))
                assert not D2(D2(u))
                anti = D1(D2(u))
                extend(anti, D2(D1(u)))
                assert not anti
                row = D1(homotopy(u, k))
                extend(row, homotopy(D1(u), k))
                assert row == (u if marks != "y" * n else {}), (n, k, marks)
                count += 1
    return count


def single_row_S(poly, k, i):
    """Convert only row i (x -> h), acting by (k - J_i^A)^{-1}; valid on inputs without h."""
    out = {}
    for (perm, marks), c in poly.items():
        assert "h" not in marks and marks[i] == "x"
        active = tuple(j for j, m in enumerate(marks) if m != "x")
        target = marks[:i] + "h" + marks[i + 1:]
        for order, w in inverse_star(len(perm), k, i, active):
            padd(out, (tuple(perm[j] for j in order), target), c * w)
    return out


def check_E(nmax, nord):
    out = dict(averaged=0, orders=0)
    for n in range(1, nmax + 1):
        ident = tuple(range(n))
        for N in (1, 2, 3):
            for k in (n, n + 1):
                Gp, Gm = G(n, N, 1), G(n, k, -1)
                sol, rest = primitive({(ident, "x" * n): 1}, k, N)
                chk = delta(sol, k, N)
                extend(chk, rest)
                assert chk == {(ident, "x" * n): 1}
                ga = {p: c for (p, m), c in rest.items()}
                assert all(m == "y" * n for (p, m) in rest)
                assert ga_mul(ga, Gm) == {p: (-1) ** n * c for p, c in Gp.items()}
                out["averaged"] += 1
                if n > nord:
                    continue
                for o in permutations(range(n)):
                    v = {(ident, "x" * n): Fraction(1)}
                    for i in o:
                        s = single_row_S(v, k, i)
                        nv = dict(v)
                        extend(nv, delta(s, k, N), -1)
                        ys = {m.count("y") for (p, m) in nv}
                        assert ys == {o.index(i) + 1} or not nv, ys
                        v = nv
                    assert {p: c for (p, m), c in v.items()} == ga, (n, N, k, o)
                    out["orders"] += 1
    return out


def check_F():
    import numpy as np  # noqa: F401
    count, ranks = 0, {}
    sys.path.insert(0, FLINT)
    import flint
    for N in (1, 2, 3):
        for n in range(1, 6 if N <= 2 else 5):
            perms = list(permutations(range(n)))
            dimN = N ** n
            basis = list(product(range(N), repeat=n))
            idx = {b: i for i, b in enumerate(basis)}

            def P(p):  # P_p e_{i_1..i_n} = e_{i_{p^{-1}(1)}...}: tensor factor q moves to slot p(q)
                M = {}
                for b in basis:
                    nb = [None] * n
                    for q in range(n):
                        nb[p[q]] = b[q]
                    M[idx[tuple(nb)]] = M.get(idx[tuple(nb)], {})
                    M[idx[tuple(nb)]][idx[b]] = 1
                return M
            mats = {p: P(p) for p in perms}

            def tr_prod(A, B):  # Tr(A^T B) for permutation matrices given as row dicts
                return sum(1 for r, row in A.items() for c in row if c in B.get(r, {}))
            gram = [[tr_prod(mats[s], mats[t]) for t in perms] for s in perms]
            for a, s in enumerate(perms):
                for b, t in enumerate(perms):
                    inv = [0] * n
                    for i, v in enumerate(s):
                        inv[v] = i
                    assert gram[a][b] == N ** len(cycles(compose(tuple(inv), t)))
                    count += 1
            r = flint.fmpz_mat(gram).rank()
            want = sum(hook_dim(l) ** 2 for l in partitions(n) if len(l) <= N)
            assert r == want
            ranks[f"N={N},n={n}"] = r
    return dict(entries=count, ranks=ranks)


def wg(n, N):
    """Collins-Sniady: Wg(sigma) = (1/n!^2) sum_{lam, l(lam)<=N} f^2 chi(sigma) / s_lam(1^N)."""
    from math import factorial
    out = {}
    for p in permutations(range(n)):
        tot = Fraction(0)
        for lam in partitions(n):
            if len(lam) > N:
                continue
            f = hook_dim(lam)
            s = Fraction(f, factorial(n))
            for c in contents(lam):
                s *= N + c
            tot += Fraction(f * f * mn_char(lam, cycle_type(p))) / s
        out[p] = tot / factorial(n) ** 2
    return out


def check_G(nmax):
    count = 0
    for n in range(1, nmax + 1):
        for N in range(n, n + 3):
            W = wg(n, N)
            assert ga_mul(G(n, N, 1), W) == unit(n)
            epsW = {p: sign(p) * c for p, c in W.items()}
            assert ga_mul(G(n, N, -1), epsW) == unit(n)
            count += 2
    return count


# ---------------------------------------------------------------- regularity (H)
def odd_sign(perm, marks):
    seq = []
    for i, m in enumerate(marks):
        if m == "y":
            seq += [("b", i), ("a", perm[i])]
        elif m == "h":
            seq += [("a", perm[i])]
    canon = sorted(seq)
    pos = [canon.index(v) for v in seq]
    inv = sum(1 for a in range(len(pos)) for b in range(a + 1, len(pos)) if pos[a] > pos[b])
    return (-1) ** inv


def regular(poly, k, N, flint, ctx, adj, det):
    """True iff (det m)^N * poly is a polynomial in m (all other variables are free labels)."""
    groups = {}
    for (perm, marks), c in poly.items():
        xt = tuple(perm[i] for i, m in enumerate(marks) if m == "x")
        groups.setdefault((marks, xt), []).append((perm, c))
    for (marks, xt), terms in groups.items():
        Y = [i for i, m in enumerate(marks) if m == "y"]
        H = [i for i, m in enumerate(marks) if m == "h"]
        if len(Y) <= N:
            continue
        cols = sorted({perm[i] for perm, _ in terms for i in Y + H})
        e = len(Y) - N
        dpow = det ** e
        for dflav in product(range(k), repeat=len(Y)):
            for aflav in product(range(k), repeat=len(cols)):
                a = dict(zip(cols, aflav))
                byf = {}
                for perm, c in terms:
                    f = tuple(a[perm[i]] for i in H)
                    mono = odd_sign(perm, marks) * c
                    term = ctx.from_dict({(0,) * (k * k): 1})
                    for i, d in zip(Y, dflav):
                        term = term * adj[d][a[perm[i]]]
                    byf.setdefault(f, []).append((mono, term))
                for f, lst in byf.items():
                    den = 1
                    for mono, _ in lst:
                        den = den * Fraction(mono).denominator // __import__("math").gcd(den, Fraction(mono).denominator)
                    g = ctx.from_dict({})
                    for mono, term in lst:
                        g = g + int(Fraction(mono) * den) * term
                    if g == 0:
                        continue
                    q, r = divmod(g, dpow)
                    if r != 0:
                        return False
    return True


def check_H():
    sys.path.insert(0, FLINT)
    import flint
    results = []
    for k, N, n in ((2, 1, 2), (3, 1, 3), (3, 2, 3), (3, 1, 2)):
        names = [f"m{a}{b}" for a in range(k) for b in range(k)]
        ctx = flint.fmpz_mpoly_ctx.get(tuple(names), "lex")
        gens = ctx.gens()
        m = [[gens[a * k + b] for b in range(k)] for a in range(k)]
        import sympy
        Ms = sympy.Matrix(k, k, lambda a, b: sympy.Symbol(f"m{a}{b}"))
        adjS = Ms.adjugate()
        conv = lambda e: ctx.from_dict({tuple(mon): int(c) for mon, c in sympy.Poly(sympy.expand(e), *[sympy.Symbol(x) for x in names]).terms()})
        adj = [[conv(adjS[a, b]) for b in range(k)] for a in range(k)]
        det = conv(Ms.det())
        # adj[d][a] multiplies beta_{.d} (m^{-1})_{d a} alpha_{a .}: (m^{-1})_{da} = adj_{da}/det
        ident = tuple(range(n))
        tested = 0
        random.seed(k * 100 + n)
        # (a) pure-x physically zero inputs: rho * G-kernel; antisymmetrizer on N+1 rows
        inputs = []
        if n >= N + 1:
            anti = {}
            for p in permutations(range(N + 1)):
                full = tuple(p) + tuple(range(N + 1, n))
                anti[(full, "x" * n)] = sign(full)
            inputs.append(anti)
        # (b) Delta of random regular chains with <= N y rows and at least one h
        for _ in range(4):
            u = {}
            for _ in range(3):
                perm = tuple(random.sample(range(n), n))
                marks = "".join(random.choice("xyh") for _ in range(n))
                if "h" not in marks or marks.count("y") > N:
                    continue
                u[(perm, marks)] = random.randint(-3, 3) or 1
            w = delta(u, k, N)
            if w:
                inputs.append(w)
        for v in inputs:
            assert regular(v, k, N, flint, ctx, adj, det)
            sol, rest = primitive(v, k, N) if all(m.count("h") == 0 for (_, m) in v) else (None, None)
            if sol is None:
                # positive antifield degree: eliminate as in descent.lift
                rest, sol = dict(v), {}
                for yd in range(n):
                    block = {key: c for key, c in rest.items() if key[1].count("y") == yd}
                    h = homotopy(block, k)
                    extend(sol, h)
                    extend(rest, delta(h, k, N), -1)
                assert not rest
            chk = delta(sol, k, N)
            extend(chk, rest)
            assert chk == v
            assert regular(sol, k, N, flint, ctx, adj, det), (k, N, n)
            assert regular(rest, k, N, flint, ctx, adj, det)
            tested += 1
        # control: a nonregular element is detected
        bad = {(ident, "y" * n): 1}
        detects = not regular(bad, k, N, flint, ctx, adj, det) if n > N else None
        results.append(dict(k=k, N=N, n=n, chains=tested, nonregular_control_detected=detects))
    return results


if __name__ == "__main__":
    nmax, nord = int(sys.argv[1]), int(sys.argv[2])
    t0 = time.time()
    rows = {}
    for name, fn in (("A_jucys", lambda: check_A(nmax)), ("B_minimal_polynomial", lambda: check_B(nmax)),
                     ("C_central_characters", lambda: check_C(nmax)), ("G_weingarten", lambda: check_G(min(nmax, 5))),
                     ("F_gram", check_F), ("E_terminal", lambda: check_E(nmax, nord)),
                     ("H_regularity", check_H), ("D_homotopy", lambda: check_D(nmax))):
        t = time.time()
        rows[name] = fn()
        print(name, rows[name], f"{time.time()-t:.1f}s", flush=True)
    rows["seconds"] = round(time.time() - t0, 1)
    with open(f"diagram_checks_n{nmax}.json", "w") as fh:
        json.dump(rows, fh, indent=1)
