"""Polynomial reduction of Kirchhoff polynomials (Brown, CMP 287 (2009) 925, arXiv:0804.1660, Sections 4.1-4.3).

U_G = sum_{T spanning tree} prod_{e not in T} a_e   (homogeneous, variables a_0..a_{m-1}, one per edge).

simple reduction (Brown Def. 10, Section 4.1): S linear in a_r, f = g a_r + h,
    S~_(r) = {g_i, h_i, h_i g_j - g_i h_j},  S_(r) = irreducible factors of S~_(r),
    constants and monomials removed (Brown Remark 9).
Fubini sets (Brown Section 4.2): S_[r] = S_(r), S_[r_1..r_k] = intersection over i of S_[..^r_i..](r_i)
    (terms with a non-linear polynomial omitted).  S_[I] depends only on the set I.
    S_[r_1..r_k] is a subset of the simple set S_(r_1..r_k) (induction, monotonicity of (.)_(r)).
unramified (Brown Def. 16): f in S'_[r_1..r_k] (a_{r_m} = 1), f = a a_{r_{k+1}} + b,
    Sigma = {-b/a : a != 0},  lim_{a_{r_{m-1}}->0}(...(lim_{a_{r_{k+2}}->0} Sigma)) in {0, -1, oo};
    ramified at p-th roots (Brown Sec. 4.4): in {0, oo} u {-w : w^p = 1}.
Checked here for every integration step k = 0..m-2 (k = 0, the set S itself, included), on the sets of the
certificate (Fubini sets, class Fubini; compatibility-graph sets, class CGFubini).

vertex width (Brown, arXiv:0910.0114, Def. 9): min over edge orders of max_k |V(E_<=k) cap V(E_>k)|.
"""
import itertools
from fractions import Fraction

import flint


def ctx_for(m):
    return flint.fmpz_mpoly_ctx.get(('a', m), 'lex')


def spanning_trees(nv, edges):
    m = len(edges)
    for T in itertools.combinations(range(m), nv - 1):
        parent = list(range(nv))

        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x
        ok = True
        for e in T:
            a, b = find(edges[e][0]), find(edges[e][1])
            if a == b:
                ok = False
                break
            parent[a] = b
        if ok:
            yield T


def kirchhoff(nv, edges, ctx):
    m = len(edges)
    d = {}
    for T in spanning_trees(nv, edges):
        Ts = set(T)
        d[tuple(0 if e in Ts else 1 for e in range(m))] = 1
    return ctx.from_dict(d)


def key(f):
    return str(f)


def normalize(f):
    return -f if f.leading_coefficient() < 0 else f


_FACTOR_CACHE = {}


def irreducible_factors(p):
    """Irreducible factors over Q, constants and monomials removed, sign-normalized (cached by str(p))."""
    if p.is_zero():
        return []
    k = (p.context().nvars(), key(p))
    if k in _FACTOR_CACHE:
        return list(_FACTOR_CACHE[k])
    out = _irreducible_factors(p)
    if len(_FACTOR_CACHE) < 5000:
        _FACTOR_CACHE[k] = tuple(out)
    return out


def _irreducible_factors(p):
    out = []
    _, facs = p.factor()
    for f, _e in facs:
        if f.is_constant():
            continue
        if len(f.to_dict()) == 1:  # monomial a_i (Brown Remark 9)
            continue
        out.append(normalize(f))
    return out


def deg_in(f, i):
    return f.degrees()[i]


def linear_in(S, i):
    return all(deg_in(f, i) <= 1 for f in S)


def reduce_step(S, i):
    """S_(i): irreducible factors of g_j, h_j, h_j g_k - g_j h_k (all f in S linear in a_i)."""
    gs, hs = [], []
    for f in S:
        g = f.derivative(i)
        h = f.subs({i: 0})
        gs.append(g)
        hs.append(h)
    cand = {}
    for p in gs + hs:
        for f in irreducible_factors(p):
            cand[key(f)] = f
    n = len(S)
    for j in range(n):
        if gs[j].is_zero():
            continue
        for k in range(j + 1, n):
            if gs[k].is_zero():
                continue  # h_j g_k: factors already present
            r = hs[j] * gs[k] - gs[j] * hs[k]
            for f in irreducible_factors(r):
                cand[key(f)] = f
    return [cand[k] for k in sorted(cand)]


def set_size(S):
    return sum(len(f.to_dict()) for f in S)


class Fubini:
    """Brown's Fubini sets S_[I] (Section 4.2), memoized on the set I of eliminated variables."""

    def __init__(self, S0, m):
        self.m = m
        self.memo = {frozenset(): list(S0)}
        self.omit = {frozenset(): 0}
        self.steps = 0

    def get(self, I):
        I = frozenset(I)
        if I in self.memo:
            return self.memo[I]
        inter, omitted = None, 0
        for i in sorted(I):
            P = self.get(I - {i})
            if P is None or not linear_in(P, i):
                omitted += 1
                continue
            self.steps += 1
            T = {key(f): f for f in reduce_step(P, i)}
            inter = T if inter is None else {k: f for k, f in inter.items() if k in T}
        res = None if inter is None else [inter[k] for k in sorted(inter)]
        self.memo[I] = res
        self.omit[I] = omitted
        return res

    def sets(self, I):
        return self.get(I)

    def omitted(self, I):
        self.get(I)
        return self.omit[frozenset(I)]


# ---------------------------------------------------------------- compatibility graphs

def cg_reduce_step(S, C, i):
    """(S, C)_(i) (Brown 0910.0114; Moore-Yeats 1708.01691 Section 2):
    labels {0,j} (factors of g_j), {j,oo} (factors of h_j; also {0,j} if h_j = f_j),
    {j,k} (factors of g_j h_k - h_j g_k, f_j f_k adjacent in C); p ~ q iff some labels meet."""
    keys = [key(f) for f in S]
    gs, hs = [], []
    for f in S:
        gs.append(f.derivative(i))
        hs.append(f.subs({i: 0}))
    polys, labels = {}, {}

    def add(p, lab):
        for f in irreducible_factors(p):
            k = key(f)
            polys[k] = f
            labels.setdefault(k, set()).add(lab)
    for j in range(len(S)):
        add(gs[j], frozenset((('z', 0), ('i', j))))
        add(hs[j], frozenset((('i', j), ('o', 0))))
        if gs[j].is_zero():
            add(hs[j], frozenset((('z', 0), ('i', j))))
    for j in range(len(S)):
        for k in range(j + 1, len(S)):
            if frozenset((keys[j], keys[k])) not in C:
                continue
            r = hs[j] * gs[k] - gs[j] * hs[k]
            add(r, frozenset((('i', j), ('i', k))))
    ks = sorted(polys)
    E = set()
    for a, b in itertools.combinations(ks, 2):
        if any(x & y for x in labels[a] for y in labels[b]):
            E.add(frozenset((a, b)))
    return [polys[k] for k in ks], E


class CGFubini:
    """Compatibility-graph sets (S_[I], C_[I]) memoized on I; undefined terms omitted (Brown 0804.1660 4.2)."""

    def __init__(self, S0, m):
        self.m = m
        ks = [key(f) for f in S0]
        self.memo = {frozenset(): (list(S0), {frozenset(p) for p in itertools.combinations(ks, 2)}, 0)}
        self.steps = 0

    def get(self, I):
        I = frozenset(I)
        if I in self.memo:
            return self.memo[I]
        interS, interE, omitted = None, None, 0
        for i in sorted(I):
            P = self.get(I - {i})
            if P is None or not linear_in(P[0], i):
                omitted += 1
                continue
            self.steps += 1
            T, E = cg_reduce_step(P[0], P[1], i)
            Td = {key(f): f for f in T}
            if interS is None:
                interS, interE = Td, E
            else:
                interS = {k: f for k, f in interS.items() if k in Td}
                interE = interE & E
        if interS is None:
            res = None
        else:
            ks = set(interS)
            res = ([interS[k] for k in sorted(interS)], {e for e in interE if e <= ks}, omitted)
        self.memo[I] = res
        return res

    def sets(self, I):
        r = self.get(I)
        return None if r is None else r[0]

    def omitted(self, I):
        return self.get(I)[2]


class Window:
    """Supersets of the Fubini sets (kind 'F') or compatibility-graph sets (kind 'C') with bounded memory.
    A(()) = (S0, complete graph); for a sequence s = (s_1..s_k):
        A(s) = cap over positions j in the last w positions of s, term defined, of (A(s without s_j))_(s_j)
    (vertex sets and edge sets intersected; a term is undefined if A(s without s_j) is undefined or nonlinear in s_j).
    Induction with the monotonicity of (.)_(r) in (S, C):  A(s) defined  =>  S_[{s}] defined and S_[{s}] subset of A(s)
    (also for the edge sets).  A certificate (linearity and limits) for the sets A(order[:k]) is one for S_[order[:k]]."""

    def __init__(self, S0, m, kind="F", w=2):
        self.m, self.kind, self.w = m, kind, w
        ks = [key(f) for f in S0]
        E0 = {frozenset(p) for p in itertools.combinations(ks, 2)} if kind == "C" else None
        self.memo = {(): (list(S0), E0, 0)}
        self.steps = 0

    MEMO_CAP = 400

    def get(self, seq):
        seq = tuple(seq)
        if seq in self.memo:
            return self.memo[seq]
        if len(self.memo) > self.MEMO_CAP:  # bounded memory: recompute on demand
            self.memo = {(): self.memo[()]}
        k = len(seq)
        interS, interE, omitted = None, None, 0
        for pos in range(max(0, k - self.w), k):
            i = seq[pos]
            P = self.get(seq[:pos] + seq[pos + 1:])
            if P is None or not linear_in(P[0], i):
                omitted += 1
                continue
            self.steps += 1
            if self.kind == "C":
                T, E = cg_reduce_step(P[0], P[1], i)
            else:
                T, E = reduce_step(P[0], i), None
            Td = {key(f): f for f in T}
            if interS is None:
                interS, interE = Td, E
            else:
                interS = {kk: f for kk, f in interS.items() if kk in Td}
                if E is not None:
                    interE = interE & E
        if interS is None:
            res = None
        else:
            ks = set(interS)
            res = ([interS[kk] for kk in sorted(interS)],
                   None if interE is None else {e for e in interE if e <= ks}, omitted)
        self.memo[seq] = res
        return res

    def sets(self, seq):
        r = self.get(seq)
        return None if r is None else r[0]

    def omitted(self, seq):
        return self.get(seq)[2]


def search_order(prov, m, allowed=(-1,), max_orders=3000, budget=60000):
    """Depth-first search over complete orders r_1..r_m: prov.sets(r_1..r_k) linear in a_{r_{k+1}} (k < m-1)
    and the root sets ramified only in allowed (unramified: allowed=(-1,)).
    Returns dict(order, sets, tested, steps) or dict(order=None, ...)."""
    dead = set()
    tested = [0]

    def rec(done):
        S = prov.sets(done)
        rem = [i for i in range(m) if i not in done]
        if len(rem) == 1 or not S:
            order = list(done) + rem
            sets = [prov.sets(order[:k]) for k in range(len(order) - 1)]
            tested[0] += 1
            ok, _ = unramified(sets, order, allowed)
            return order if ok else False
        if prov.steps >= budget or tested[0] >= max_orders:
            return None
        cands = []
        for i in rem:
            if linear_in(S, i):
                k = frozenset(list(done) + [i])
                if k in dead:
                    continue
                T = prov.sets(list(done) + [i])
                if T is None:
                    continue
                cands.append((set_size(T), len(T), i))
        cands.sort()
        linear_found = False
        for _sz, _n, i in cands:
            r = rec(list(done) + [i])
            if r is None:
                return None
            if r is False:
                linear_found = True
                continue
            if r == 'dead':
                continue
            return r
        if not linear_found:
            dead.add(frozenset(done))
            return 'dead'
        return False

    r = rec([])
    out = dict(tested=tested[0], steps=prov.steps, sets_computed=len(prov.memo))
    if isinstance(r, list):
        out.update(order=r, sets=[prov.sets(r[:k]) for k in range(len(r) - 1)])
    else:
        out.update(order=None, sets=None, end=str(r))
    return out


# ---------------------------------------------------------------- unramified check

def _ord_and_low(d, i):
    o = min(e[i] for e in d)
    low = {}
    for e, c in d.items():
        if e[i] == o:
            ee = list(e)
            ee[i] = 0
            low[tuple(ee)] = c
    return o, low


def iterated_limit(num, den, vars_in_order):
    """lim_{x_{v_last}->0}(...(lim_{x_{v_1}->0} num/den)) for dicts of exponent tuples; returns Fraction or 'oo'."""
    n, d = dict(num), dict(den)
    for v in vars_in_order:
        on, ln = _ord_and_low(n, v)
        od, ld = _ord_and_low(d, v)
        if on > od:
            return Fraction(0)
        if on < od:
            return 'oo'
        n, d = ln, ld
    # now constants
    assert all(sum(e) == 0 for e in n) and all(sum(e) == 0 for e in d), (n, d)
    cn = sum(int(c) for c in n.values())
    cd = sum(int(c) for c in d.values())
    return Fraction(cn, cd)


def unramified(sets, order, allowed=(-1,)):
    """allowed: nonzero finite limits permitted: (-1,) unramified (Def. 16); (-1, 1) ramified at 2nd roots (Sec. 4.4).
    sets[j] = simple set before integrating a_{order[j]} (j = 0..m-2); final variable order[-1] = 1."""
    last = order[-1]
    report = []
    ok = True
    for j in range(len(order) - 1):
        x = order[j]
        later = order[j + 1:-1]
        S = sets[j] if j < len(sets) else []
        vals = []
        for f in S:
            fr = f.subs({last: 1})
            a = fr.derivative(x)
            b = fr.subs({x: 0})
            if a.is_zero():
                continue
            if b.is_zero():
                vals.append(Fraction(0))
                continue
            lim = iterated_limit(b.to_dict(), a.to_dict(), later)
            lim = lim if lim == 'oo' else -lim
            vals.append(lim)
        bad = [v for v in vals if not (v == 'oo' or v == 0 or v in allowed)]
        if bad:
            ok = False
        report.append({"step": j + 1, "var": x, "n_roots": len(vals),
                       "limits": sorted(set(str(v) for v in vals)), "bad": [str(v) for v in bad]})
    return ok, report


# ---------------------------------------------------------------- vertex width

def vertex_width(nv, edges):
    m = len(edges)
    full = (1 << m) - 1
    vmask = [(1 << a) | (1 << b) for a, b in edges]
    V = [0] * (1 << m)
    for S in range(1, 1 << m):
        low = S & -S
        V[S] = V[S ^ low] | vmask[low.bit_length() - 1]
    INF = 10 ** 9
    f = [INF] * (1 << m)
    f[0] = 0
    for S in range(1, 1 << m):
        b = bin(V[S] & V[full ^ S]).count('1') if S != full else 0
        best = INF
        T = S
        while T:
            low = T & -T
            T ^= low
            v = f[S ^ low]
            if v < best:
                best = v
        f[S] = max(best, b)
    return f[full]
