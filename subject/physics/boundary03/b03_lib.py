r"""Shared helpers for subject/physics/boundary03 (B03.md): (H,T) = (0,3) on the half-space x^2 = u >= 0.

Imports subject/foundations/boundary/{check_boundary,halfspace}.py and ../defects/posspace.py unchanged.
Direction spec (BOUNDARY.md section 0): {"kind": "real", "fixed": {v: X_v}, "source": {v: kappa_v}, "eta": None | tuple}.
Directions: a = 0, 1 tangential (full line, V^a_f = {root}, X = 0); a = 2 normal (boundary, eta per edge).
Forms: dict mask -> QI; bit e = dt_e (e < N); bits >= N = dX_f.  dt-part = restriction to dX_f = 0.
"""
import sys
from fractions import Fraction as Fr
from itertools import combinations, combinations_with_replacement, permutations, product
from math import factorial
from pathlib import Path

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "subject" / "foundations" / "boundary"))
sys.path.insert(0, str(ROOT / "subject" / "foundations" / "defects"))
from check_boundary import formula_direction, formula_total  # noqa: E402,F401
from halfspace import (signed_incidence, weight, assign_bits, wedge, chi, chi_wrong, literal_top,  # noqa: E402,F401
                       route1_total, reorder_sign, combine)
from posspace import QI  # noqa: E402,F401


# ------------------------------------------------------------------ graphs
def connected(nv, E):
    par = list(range(nv))

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for a, b in E:
        par[f(a)] = f(b)
    return len({f(v) for v in range(nv)}) == 1


def ell_signed(A, E, sig, fixed):
    r"""ell^sig(A) = |A| - rk B^sig_b[A, :], columns = vertices not in `fixed` (frame-matroid rank:
    a component contributes #free vertices if it meets `fixed` or is unbalanced, else #free - 1)."""
    par, parity, unbal, hasfix = {}, {}, {}, {}

    def find(x):
        if par[x] == x:
            return x, 0
        r, p = find(par[x])
        par[x] = r
        parity[x] ^= p
        return r, parity[x]
    verts = set()
    for e in A:
        verts |= set(E[e])
    for v in verts:
        par[v], parity[v], unbal[v], hasfix[v] = v, 0, False, v in fixed
    for e in A:
        a, b = E[e]
        s = 0 if sig[e] > 0 else 1
        ra, pa = find(a)
        rb, pb = find(b)
        if ra == rb:
            if (pa ^ pb) != s:
                unbal[ra] = True
        else:
            par[ra] = rb
            parity[ra] = pa ^ pb ^ s
            unbal[rb] = unbal[rb] or unbal[ra]
            hasfix[rb] = hasfix[rb] or hasfix[ra]
    comps = {}
    for v in verts:
        comps.setdefault(find(v)[0], []).append(v)
    rk = 0
    for r, vs in comps.items():
        nf = sum(1 for v in vs if v not in fixed)
        rk += nf if (hasfix[r] or unbal[r]) else nf - 1
    return len(A) - rk


def roles(nv, root, W, rho):
    """fixed set of the normal direction: W (boundary-plane vertices) and the root if rho == 'bdry'."""
    return set(W) | ({root} if rho == "bdry" else set())


def admissible(nv, E, root, W, rho):
    r"""(MA) of Definition def:mixed: sum_a m_a = N-1 and sum_a ell^sig_a(A) <= |A|-1 for all sig in Sigma,
    empty != A proper.  Directions 0, 1: fixed {root}, sig = +; direction 2: fixed roles(...)."""
    N = len(E)
    n = N - nv + 1
    F2 = roles(nv, root, W, rho)
    m2 = N - (nv - len(F2))
    if 2 * n + m2 != N - 1:
        return False
    full = N - (nv - len(F2))
    plus = (1,) * N
    # With a fixed normal vertex the all-positive image has full rank
    # on the connected graph and minimum rank on every subset.
    sigs = [plus] if F2 else [s for s in product((1, -1), repeat=N)
                             if ell_signed(range(N), E, s, F2) == full]
    if not sigs:
        return False
    for r in range(1, N):
        for A in combinations(range(N), r):
            l01 = ell_signed(A, E, plus, {root})
            for s in sigs:
                if 2 * l01 + ell_signed(A, E, s, F2) > r - 1:
                    return False
    return True


def canon(nv, E, root, W):
    free = [v for v in range(nv) if v != root and v not in W]
    best = None
    for pw in permutations(sorted(W)):
        for pf in permutations(free):
            mp = {root: 0}
            for i, w in enumerate(pw):
                mp[w] = 1 + i
            for i, v in enumerate(pf):
                mp[v] = 1 + len(W) + i
            key = tuple(sorted(tuple(sorted((mp[a], mp[b]))) for a, b in E))
            if best is None or key < best:
                best = key
    return best


def enumerate_class(nv, N, b, rho):
    r"""all connected loopless multigraphs, nv vertices, N edges, root 0, boundary-plane vertices W = 1..b,
    degree >= 2 outside the normal fixed set (a bulk leaf violates (MA)), up to role-preserving isomorphism; returns (admissible, #candidates).
    Edges oriented low -> high (orientation is absorbed by eta: (e, eta_e) ~ (reversed e, -eta_e) up to (-1)^D)."""
    pairs = [(i, j) for i in range(nv) for j in range(i + 1, nv)]
    W = tuple(range(1, 1 + b))
    fixed = roles(nv, 0, W, rho)
    seen, out = set(), []
    for E in combinations_with_replacement(pairs, N):
        deg = [0] * nv
        for a, c in E:
            deg[a] += 1
            deg[c] += 1
        if any(deg[v] < (1 if v in fixed else 2) for v in range(nv)):
            continue
        if not connected(nv, E):
            continue
        key = canon(nv, E, 0, W)
        if key in seen:
            continue
        seen.add(key)
        if admissible(nv, list(key), 0, W, rho):
            out.append(list(key))
    return out, len(seen)


# ------------------------------------------------------------------ direction factors (thm:bdry, exact)
def dt_part(form, N):
    return {m: c for m, c in form.items() if m < (1 << N) and c}


def sigma_table(nv, E, t, d):
    r"""per sign pattern sig: (U, expo, eps * G^sig) of formula_direction (Definition def:bdry, B -> B^sig).
    Independent of eta; eta enters only through w_eta(sig)."""
    N = len(E)
    fb = assign_bits(nv, N, [d])[0]
    sigs = list(product((1, -1), repeat=N)) if d.get("eta") is not None else [(1,) * N]
    tab = {}
    for s in sigs:
        out = formula_direction(nv, signed_incidence(nv, E, s), t, d, fb)
        if out is None:
            continue
        tab[s] = (out["U"], out["expo"], {m: c * out["eps"] for m, c in out["form"].items() if c})
    return tab


def direction_factor(tab, eta, k, N, dt_only=True, wsign=1):
    r"""Theta(eta) = 2^{-k} sum_sig w_eta(sig) eps G^sig, grouped by (U, expo); wsign = -1: weight with -eta (control)."""
    acc = {}
    for s, (U, ex, f) in tab.items():
        if eta is None:
            fac = Fr(1)
        else:
            fac = Fr(weight(s, [wsign * h for h in eta]), 2 ** k)
        a = acc.setdefault((U, ex), {})
        for m, c in f.items():
            if dt_only and m >= (1 << N):
                continue
            a[m] = a.get(m, QI(0)) + c * fac
    acc = {kk: {m: c for m, c in v.items() if c} for kk, v in acc.items()}
    return {kk: v for kk, v in acc.items() if v}


def wedge_factors(A, B):
    """sum over keys of A ^ B; keys concatenated."""
    out = {}
    for ka, f in A.items():
        for kb, g in B.items():
            w = {m: c for m, c in wedge(f, g).items() if c}
            if w:
                acc = out.setdefault((ka, kb), {})
                for m, c in w.items():
                    acc[m] = acc.get(m, QI(0)) + c
    out = {k: {m: c for m, c in v.items() if c} for k, v in out.items()}
    return {k: v for k, v in out.items() if v}


def dirs03(root, W, rho, eta, uroot=Fr(0), corner_eta=None):
    """(0,3) directions: tangential 0, 1 (root fixed at 0); normal 2 (fixed: W at u = 0, root at uroot if rho != 'int').
    corner_eta: also put an image (boundary) into tangential direction 0 (control)."""
    d0 = {"kind": "real", "fixed": {root: Fr(0)}, "source": {}, "eta": corner_eta}
    d1 = {"kind": "real", "fixed": {root: Fr(0)}, "source": {}, "eta": None}
    fx = {w: Fr(0) for w in W}
    if rho != "int":
        fx[root] = uroot
    d2 = {"kind": "real", "fixed": fx, "source": {}, "eta": tuple(eta) if eta is not None else None}
    return [d0, d1, d2]


def nfree(nv, d):
    return sum(1 for v in range(nv) if v not in d["fixed"])


def form_str(F, maxterms=6):
    parts = []
    for (U, ex), f in sorted(F.items(), key=lambda kv: str(kv[0])):
        terms = []
        for m, c in sorted(f.items())[:maxterms]:
            bits = [str(e) for e in range(m.bit_length()) if m >> e & 1]
            terms.append("%s dt%s" % (c, "".join(bits)))
        more = "" if len(f) <= maxterms else " + ...(%d)" % (len(f) - maxterms)
        parts.append("U=%s exp=%s: %s%s" % (U, ex, " + ".join(terms), more))
    return "; ".join(parts) if parts else "0"


# ------------------------------------------------------------------ plain half-line integral, one integrated vertex
def halfline_plain_single(nv, E, t, d, eta_weights=True):
    r"""Literal int_{[0,inf)} du_v / sqrt(pi) of the top-[du_v] coefficient of wedge_e p_e, p_e = P(x^+) + eta_e P(x^-),
    one integrated vertex v, every neighbour fixed at u = 0, plain source (no parity projection: odd vertices allowed),
    dX_f = 0.  Returns {mask: (coefficient list over n)} with the value sum_n c_n M_n(a) prod_e t_e^{-1/2},
    M_n(a) = Gamma((n+1)/2) / (2 sqrt(pi) a^{(n+1)/2}), a = sum_{e at v} 1/t_e."""
    N = len(E)
    I = [v for v in range(nv) if v not in d["fixed"]]
    assert len(I) == 1 and all(x == 0 for x in d["fixed"].values())
    F = [v for v in range(nv) if v in d["fixed"]]
    fbit = assign_bits(nv, N, [d])[0]
    v = I[0]
    a = sum((Fr(1) / Fr(t[e]) for e, (p, q) in enumerate(E) if v in (p, q)), Fr(0))
    sigs = list(product((1, -1), repeat=N)) if d.get("eta") is not None else [(1,) * N]
    out = {}
    for s in sigs:
        w = weight(s, d["eta"]) if d.get("eta") is not None else 1
        B = signed_incidence(nv, E, s)
        top = literal_top(B, t, I, F, d["fixed"], fbit, N)
        for (mask, mono), c in top.items():
            if mask >= (1 << N):
                continue
            acc = out.setdefault(mask, {})
            acc[mono[0]] = acc.get(mono[0], QI(0)) + c * w
    out = {m: {n: c for n, c in v_.items() if c} for m, v_ in out.items()}
    return {m: v_ for m, v_ in out.items() if v_}, a


def moment_halfline(n, a):
    """M_n(a) = int_0^inf u^n e^{-a u^2} du / sqrt(pi) as a sympy number."""
    import sympy as sp
    a = sp.Rational(a.numerator, a.denominator)
    return sp.gamma(sp.Rational(n + 1, 2)) / (2 * sp.sqrt(sp.pi) * a ** sp.Rational(n + 1, 2))


def to_sympy_qi(c):
    import sympy as sp
    c = QI.of(c)
    return sp.Rational(c.re.numerator, c.re.denominator) + sp.I * sp.Rational(c.im.numerator, c.im.denominator)
