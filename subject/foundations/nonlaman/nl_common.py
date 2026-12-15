r"""Shared helpers for subject/foundations/nonlaman (NONLAMAN.md).

Position integrand (Theorem thm:fixed / thm:unified of the text, computed by ../unified/mixed.py):
    Omega^pos(t; X_f) = int_{X_b} prod_e P_e e^{src},   P_e = t^{-sum w_a} e^{-|X_e|^2/t} prod_a (dX^a_e - c_a X^a_e/t dt_e).
mixed.py uses c_a = 1 in every direction.  d-closed convention (heat equation of e^{-u^2/t}): c_hol = 1, c_real = 1/2.
In direction a every dt_e enters only through -c_a X^a_e/t_e dt_e, so the direction factor G_a at c_a is the c_a = 1
factor with each monomial multiplied by c_a^{#dt}.  closed_form() applies this before the wedge of the directions.

Bits (mixed.assign_bits): dt_e -> e (0..N-1); dX^a_f -> N + ... in direction order, fixed vertices increasing.
"""
import os
import sys
from fractions import Fraction as Fr
from itertools import combinations, permutations, product

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "unified"))
from mixed import formula_mixed  # noqa: E402
from halfspace import QI, assign_bits, reorder_sign, combine, wedge  # noqa: E402


def popcount(m):
    return bin(m).count("1")


# ------------------------------------------------------------------ graphs
def canon(nv, edges):
    """canonical form of a multigraph (sorted multiset of unordered pairs) under vertex permutations."""
    best = None
    for p in permutations(range(nv)):
        key = tuple(sorted(tuple(sorted((p[a], p[b]))) for a, b in edges))
        if best is None or key < best:
            best = key
    return best


def is_connected(nv, edges):
    par = list(range(nv))

    def f(x):
        while par[x] != x:
            x = par[x]
        return x
    for a, b in edges:
        par[f(a)] = f(b)
    return len({f(v) for v in range(nv)}) == 1


def simple_graphs(nmax):
    out = []
    for nv in range(2, nmax + 1):
        pairs = list(combinations(range(nv), 2))
        seen = set()
        for mask in range(1, 1 << len(pairs)):
            es = [pairs[i] for i in range(len(pairs)) if mask >> i & 1]
            if not is_connected(nv, es):
                continue
            c = canon(nv, es)
            if c in seen:
                continue
            seen.add(c)
            out.append((nv, list(c)))
    return out


def multigraphs(nv, mmax, Nmax, need_multi=True):
    pairs = list(combinations(range(nv), 2))
    out, seen = [], set()
    for mult in product(range(mmax + 1), repeat=len(pairs)):
        N = sum(mult)
        if N == 0 or N > Nmax or (need_multi and max(mult) < 2):
            continue
        es = [p for p, m in zip(pairs, mult) for _ in range(m)]
        if not is_connected(nv, es):
            continue
        c = canon(nv, es)
        if c in seen:
            continue
        seen.add(c)
        out.append((nv, list(c)))
    return out


def automorphisms(nv, edges):
    key = sorted(tuple(sorted(e)) for e in edges)
    return [p for p in permutations(range(nv))
            if sorted(tuple(sorted((p[a], p[b]))) for a, b in edges) == key]


def subsets_mod_aut(nv, edges, k):
    auts = automorphisms(nv, edges)
    seen, out = set(), []
    for F in combinations(range(nv), k):
        c = min(tuple(sorted(p[v] for v in F)) for p in auts)
        if c in seen:
            continue
        seen.add(c)
        out.append(list(F))
    return out


def deficit(D, nv, N):
    """delta(Gamma) = D|V| - D - 1 - (D-1)|I|."""
    return D * nv - D - 1 - (D - 1) * N


# ------------------------------------------------------------------ forms
def closed_form(nv, edges, t, dirs, c_real=Fr(1, 2)):
    """Omega^pos with c_hol = 1, c_real = c_real.  Returns (total, per) as mixed.combine: dict key -> form."""
    N = len(edges)
    tot, per, _ = formula_mixed(nv, edges, t, dirs)
    per2 = []
    for d, pd in zip(dirs, per):
        c = Fr(1) if d["kind"] == "hol" else Fr(c_real)
        new = {}
        for key, f in pd.items():
            g = {}
            for m, v in f.items():
                j = popcount(m & ((1 << N) - 1))
                g[m] = v * (c ** j)
            new[key] = g
        per2.append(new)
    return combine(per2, reorder_sign(N, dirs, nv)), per2


def bidegree_split(form, N):
    """dict (deg_dt, deg_dX) -> number of nonzero monomials."""
    out = {}
    for m, v in form.items():
        if not v:
            continue
        a = popcount(m & ((1 << N) - 1))
        b = popcount(m >> N)
        out[(a, b)] = out.get((a, b), 0) + 1
    return out


def contract(form, bits):
    """iota_xi with xi = sum_{b in bits} d/d(dx_b) (odd derivation, canonical bit order)."""
    out = {}
    for m, v in form.items():
        for b in bits:
            if m >> b & 1:
                s = -1 if popcount(m & ((1 << b) - 1)) & 1 else 1
                k = m & ~(1 << b)
                out[k] = out.get(k, 0) + s * v
    return {k: v for k, v in out.items() if v}


def euler_contract(form, t, N):
    """iota_E, E = sum_e t_e d/dt_e."""
    out = {}
    for m, v in form.items():
        for b in range(N):
            if m >> b & 1:
                s = -1 if popcount(m & ((1 << b) - 1)) & 1 else 1
                k = m & ~(1 << b)
                out[k] = out.get(k, 0) + s * v * Fr(t[b])
    return {k: v for k, v in out.items() if v}


def single_key(tot):
    """full-line directions: one key (U tuple, exponent).  Returns (key, form) or (None, {})."""
    tot = {k: v for k, v in tot.items() if v}
    if not tot:
        return None, {}
    assert len(tot) == 1, "several keys"
    (k, f), = tot.items()
    return k, f
