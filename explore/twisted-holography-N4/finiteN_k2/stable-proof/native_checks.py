"""Polarized operators versus the native meson differential of bg_complex_k (extends stable-lift/endpoint_check.py),
the minor primitive at more (k, N), complete stable lifts of more seeds, and the vacuum integral (Cayley identity).
usage: python3 native_checks.py"""
import json
import time
from fractions import Fraction
from itertools import permutations, product

import paths  # noqa: F401
from descent import classical, collect, endpoint, lift
from endpoint_check import in_mesons
from holography.bg_complex_k import BGk
from polarized import alternating, delta, extend, minor_primitive
from primary import ALG, BETA, BETA_SIGN, FIELD_STRENGTH, GAMMA


def operator_comparisons():
    """Q and Delta on single polarized diagrams = native Q and Delta after meson expansion."""
    rows = []
    seqs = [(BETA[0], GAMMA[0], FIELD_STRENGTH), (GAMMA[1], BETA[2], BETA[1]), (GAMMA[0], GAMMA[1], GAMMA[2])]
    for k, rank in ((1, 1), (1, 2), (2, 1), (2, 2), (3, 1), (1, 3), (2, 3)):
        bg = BGk(ALG, k)
        count = 0
        for letters in seqs:
            for perm in permutations(range(3)):
                for marks in map("".join, product("xyh", repeat=3)):
                    if marks.count("y") > rank:
                        continue
                    initial = {}
                    collect(initial, letters, perm, marks, 1)
                    if not initial:
                        continue

                    def expand(poly):
                        out = {}
                        for (seq, p, m), c in poly.items():
                            extend(out, in_mesons({(p, m): c}, bg, rank, seq))
                        return out
                    native = expand(initial)
                    q, d = {}, {}
                    for mono, c in native.items():
                        extend(q, bg.Q(list(mono)), c)
                        extend(d, bg.Delta(list(mono), rank), c)
                    assert q == expand(classical(initial)), (k, rank, letters, perm, marks)
                    dd = endpoint(initial, delta, k, rank)
                    if any(m.count("y") > rank for (_, _, m) in dd):
                        continue  # target outside the cofactor expansion (more inverse entries than N)
                    assert d == expand(dd), (k, rank, letters, perm, marks)
                    count += 2
        rows.append(dict(flavours=k, physical_rank=rank, operator_identities=count))
    return rows


def minor_checks():
    rows = []
    for k, rank in ((1, 1), (2, 1), (3, 1), (1, 2), (2, 2), (1, 3), (2, 3)):
        bg = BGk(ALG, k)
        letters = (GAMMA + (BETA[0],))[: rank + 1]
        preimage = in_mesons(minor_primitive(k, rank), bg, rank, letters)
        target = in_mesons(alternating("x" * (rank + 1)), bg, rank, letters)
        result = {}
        for mono, c in preimage.items():
            extend(result, bg.Delta(list(mono), rank), c)
        assert target and result == target, (k, rank)
        rows.append(dict(flavours=k, physical_rank=rank, preimage_terms=len(preimage), residual=0))
    return rows


def antisym(letters):
    """sum_sigma sgn(sigma) rho_sigma: the rank-(n-1) multilinear identity (one odd letter: no Koszul signs)."""
    out = {}
    n = len(letters)
    for p in permutations(range(n)):
        seen, words, sgn = set(), [], 1
        for i in range(n):
            if i in seen:
                continue
            cyc, j = [], i
            while j not in seen:
                seen.add(j)
                cyc.append(letters[j])
                j = p[j]
            words.append(tuple(cyc))
            sgn *= (-1) ** (len(cyc) - 1)
        out[tuple(words)] = out.get(tuple(words), 0) + sgn
    return out


def stable_lifts():
    tests = []
    seeds = [
        (3, 1, {((BETA[2], GAMMA[2]),): 1}),
        (4, 1, {((BETA[2], BETA[0]),): 1}),
        (3, 1, {((BETA[0], GAMMA[0]),): 1}),
        (4, 1, {((BETA[1], BETA[2]),): 1}),
        (5, 1, {((FIELD_STRENGTH, GAMMA[0]),): 1}),
        (6, 1, {((BETA[1], BETA[0], BETA[0]),): BETA_SIGN[1]}),
        (6, 2, antisym((BETA[0], GAMMA[0], GAMMA[1]))),
        (7, 3, antisym((BETA[0], GAMMA[0], GAMMA[1], GAMMA[2]))),
    ]
    # control: tr(b1 b0 b0) is a rank-1 cycle but Q_0 of it is no rank-2 identity -> terminal term must be nonzero
    try:
        lift({((BETA[1], BETA[0], BETA[0]),): BETA_SIGN[1]}, 6, 2)
        raise AssertionError("control not detected")
    except ArithmeticError:
        tests.append(dict(control="tr(b1 b0 b0) at N=2, k=6", terminal_nonzero=True))
    for k, rank, seed in seeds:
        t = time.time()
        columns = lift(seed, k, rank)
        for lower, upper in zip(columns, columns[1:]):
            row = classical(lower)
            extend(row, endpoint(upper, delta, k, rank))
            assert not row
        assert not classical(columns[-1])
        tests.append(dict(flavours=k, physical_rank=rank, seed=str(seed),
                          terms_per_antifield_degree=[len(c) for c in columns], residual=0,
                          seconds=round(time.time() - t, 1)))
        print(tests[-1], flush=True)
    return tests


def cayley():
    """int (det m)^N = det(d_B)^N (det B)^N = prod_{j<k} (N+j)!/j!   (sympy, k <= 3, N <= 3)."""
    import sympy
    from math import factorial
    rows = []
    for k in (1, 2, 3):
        B = sympy.Matrix(k, k, lambda a, b: sympy.Symbol(f"B{a}{b}"))
        for N in (1, 2, 3):
            if k == 3 and N == 3:
                continue
            f = B.det() ** N
            for _ in range(N):
                g = 0
                for p in permutations(range(k)):
                    sgn = sympy.combinatorics.Permutation(list(p)).signature()
                    h = f
                    for a in range(k):
                        h = sympy.diff(h, B[a, p[a]])
                    g += sgn * h
                f = sympy.expand(g)
            want = 1
            for j in range(k):
                want *= Fraction(factorial(N + j), factorial(j))
            assert f == want, (k, N, f)
            rows.append(dict(k=k, N=N, value=int(want)))
    return rows


if __name__ == "__main__":
    import sympy.combinatorics  # noqa: F401
    t0 = time.time()
    out = {}
    for name, fn in (("cayley_vacuum", cayley), ("minor_primitive", minor_checks),
                     ("operator_comparisons", operator_comparisons), ("stable_lifts", stable_lifts)):
        t = time.time()
        out[name] = fn()
        print(name, json.dumps(out[name])[:400], f"{time.time()-t:.1f}s", flush=True)
    out["seconds"] = round(time.time() - t0, 1)
    with open("native_checks.json", "w") as fh:
        json.dump(out, fh, indent=1)
