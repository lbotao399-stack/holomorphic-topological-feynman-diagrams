"""Fast exact evaluator for bulk kernels K_Gamma(lam; 0), word=None (FAST.md).

evaluate_fast(edges, H, T, lam, word=None) -> {canonical label: Fraction}

Routes (FAST.md section 1):
  zero      T >= 2; T = 1, n odd; (D-1)Gamma not (D,D+1)-tight (pebble game, Cor. 9.5)
  sp        series-parallel, T = 0, H < 6: htk.spred tight plan, Dirichlet integrals, no self-check
  periods   P/U^q: T=0 one linear-minor determinant over Z[t] (block split + column-mask Laplace);
            T=1 modular Gaussian expectation + lattice interpolation (t1mod.py), or Gaussian
            polarization over Z[t] when the lattice exceeds T1_MAX_SUPPORT; maximal U-division,
            chain collapse to the core, core periods from the read-only period tables of
            htk._bulk_period_worker (in process)
"""
import math
import random
import sys
import types
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import factorial, lcm
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
if str(REPO / "code") not in sys.path:
    sys.path.insert(0, str(REPO / "code"))
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
if str(REPO / "subject/evaluator") not in sys.path:
    sys.path.insert(0, str(REPO / "subject/evaluator"))

from flint import fmpq_mat, fmpz_mat, fmpz_mpoly_ctx  # noqa: E402
from flint.utils.flint_exceptions import DomainError  # noqa: E402
from htk.graph import Graph  # noqa: E402
from htk.treeflow import tree_flow  # noqa: E402
from htk.series import series_chains  # noqa: E402
from htk.spred import sp_reduce, NotSeriesParallel  # noqa: E402
import t1mod  # noqa: E402
from evaluate import check_bulk_inputs  # noqa: E402  (input validation shared with evaluate / cost_estimate)

__all__ = ["evaluate_fast", "canonical_label", "STATS"]

T1_SYMBOLIC_MAX_EDGES = 0   # T=1: modular route first; symbolic polarization only beyond T1_MAX_SUPPORT
SP_PERIODS_MIN_H = 6        # series-parallel graphs with T = 1 or H >= 6: periods route first, spred as fallback
T1_MAX_SUPPORT = 50000      # lower-set size above which T=1 uses the symbolic polarization (Laplace dets)
T1_LOOPS = (2, 4)           # T=1 Gaussian pairing / polarization implemented (odd n: zero route)
STATS = Counter()          # route counts of the current process
LAST = {}                  # route and sizes of the last call


# ------------------------------------------------------------------ labels

def canonical_label(label):
    """Same canonical label as subject/evaluator/evaluate.py."""
    half, zetas, other = 0, [], []
    for factor in str(label).split("*"):
        if factor in ("", "1"):
            continue
        if factor.startswith("sqrtpi^"):
            half += int(factor[7:])
        elif factor.startswith("pi^"):
            half += 2 * int(factor[3:])
        elif factor.startswith("z") and factor[1:].isdigit():
            zetas.append(int(factor[1:]))
        else:
            other.append(factor)
    parts = []
    if half:
        parts.append("pi^%d" % (half // 2) if half % 2 == 0 else "sqrtpi^%d" % half)
    parts += ["z%d" % k for k in sorted(zetas)] + sorted(other)
    return "*".join(parts) if parts else "1"


def _canonical(coefficients):
    out = {}
    for k, v in coefficients.items():
        k = canonical_label(k)
        out[k] = out.get(k, Fraction(0)) + Fraction(v)
    return {k: v for k, v in out.items() if v}


# ------------------------------------------------------------------ pebble game (Cor. 9.5)

def _pebble_tight(nv, edges, k, l):
    """(k,l) pebble game; True iff every edge is accepted and l pebbles remain."""
    peb = [k] * nv
    out = [[] for _ in range(nv)]

    def gather(x, avoid):
        seen, parent, stack = {x}, {}, [x]
        while stack:
            a = stack.pop()
            for b in out[a]:
                if b in seen:
                    continue
                seen.add(b)
                parent[b] = a
                if b not in avoid and peb[b] > 0:
                    peb[b] -= 1
                    peb[x] += 1
                    w = b
                    while w != x:
                        a2 = parent[w]
                        out[a2].remove(w)
                        out[w].append(a2)
                        w = a2
                    return True
                stack.append(b)
        return False

    for a, b in edges:
        if a == b:
            return False
        while peb[a] + peb[b] < l + 1:
            if not (gather(a, {a, b}) or gather(b, {a, b})):
                return False
        if peb[a] > 0:
            peb[a] -= 1
            out[a].append(b)
        else:
            peb[b] -= 1
            out[b].append(a)
    return sum(peb) == l


def admissible(G, D):
    """(D-1)Gamma is (D,D+1)-tight (D >= 2), i.e. Gamma admissible (s09 Cor. 9.5)."""
    folded = [tuple(e) for e in G.edges for _ in range(D - 1)]
    return _pebble_tight(G.nv, folded, D, D + 1)


# ------------------------------------------------------------------ numerator: linear minor over Z[t]

_CTX = {}


def _ctx(N):
    if N not in _CTX:
        _CTX[N] = fmpz_mpoly_ctx.get(tuple("t%d" % i for i in range(N)))
    return _CTX[N]


class DeterminantBudget(RuntimeError):
    """Both Z[t] determinant routes exceeded their budgets (DET_MAX_TERMS, DET_MAX_RSS_MB)."""


DET_MAX_TERMS = 16_000_000  # Laplace: terms held by the finished and the current column-mask layer (~45 B/term)
DET_MAX_RSS_MB = 1500       # Bareiss: process RSS above this, after >= DET_MIN_GROWTH_MB growth in the call
DET_MIN_GROWTH_MB = 300


def _rss_mb():
    try:
        import psutil
    except ImportError:
        return None
    return psutil.Process().memory_info().rss / 2 ** 20


def _laplace(matrix, one):
    """det by Laplace expansion over column masks (rows in order)."""
    return _layers(matrix, one).get((1 << len(matrix[0])) - 1 if matrix else 0, 0 * one)


def _layers(matrix, one):
    """{column mask S: det matrix[:, S]} (rows in order, columns of S ascending), |S| = rows.
    DeterminantBudget when a layer and its successor hold more than DET_MAX_TERMS terms."""
    terms, held = {0: one}, 1
    for row in matrix:
        nxt, size = {}, 0
        for mask, minor in terms.items():
            for j, v in enumerate(row):
                if mask >> j & 1 or not v:
                    continue
                new = mask | (1 << j)
                sv = v * minor
                if (mask >> (j + 1)).bit_count() & 1:
                    sv = -sv
                if new in nxt:
                    old = len(nxt[new])
                    nxt[new] += sv
                    size += len(nxt[new]) - old
                else:
                    nxt[new] = sv
                    size += len(sv)
                if held + size > DET_MAX_TERMS:
                    raise DeterminantBudget("Laplace: %d terms in two column-mask layers > DET_MAX_TERMS = %d"
                                            % (held + size, DET_MAX_TERMS))
        terms, held = nxt, size
    return terms


def _perm_sign(p):
    p, s = list(p), 1
    for i in range(len(p)):
        while p[i] != i:
            j = p[i]
            p[i], p[j] = p[j], p[i]
            s = -s
    return s


def _blocks(matrix):
    """Block-triangular form (perfect matching + strongly connected components): sign, blocks; None if singular."""
    import networkx as nx
    size = len(matrix)
    support = nx.Graph()
    support.add_nodes_from(range(2 * size))
    support.add_edges_from((i, size + j) for i, row in enumerate(matrix) for j, p in enumerate(row) if p != 0)
    matching = nx.bipartite.maximum_matching(support, range(size))
    if len(matching) != 2 * size:
        return None
    perm = [matching[i] - size for i in range(size)]
    directed = nx.DiGraph()
    directed.add_nodes_from(range(size))
    directed.add_edges_from((i, matching[j]) for i in range(size) for j in support[i])
    comps = [sorted(c) for c in nx.strongly_connected_components(directed)]
    return _perm_sign(perm), [[[matrix[i][perm[j]] for j in c] for i in c] for c in comps]


def _det(matrix, one, bounds=None):
    """det over Z[t]: matching / SCC blocks (size > 6), then Laplace (widest layer <= LAPLACE_MAX_MASKS) or
    Bareiss, the other route when the first exceeds its budget.  bounds[j]: support bound of a j-minor (COST.md
    M_j); a product of block determinants above DET_MAX_TERMS terms (min(product of sizes, bounds[j])):
    DeterminantBudget before the multiplication."""
    if not matrix:
        return one
    if len(matrix) > 6:
        b = _blocks(matrix)
        if b is None:
            return 0 * one
        sign, blocks = b
        if len(blocks) > 1:
            out, done = sign * one, 0
            for blk in blocks:
                d = _det(blk, one, bounds)
                done += len(blk)
                size = len(out) * len(d)
                if bounds is not None:
                    size = min(size, bounds[done])
                if size > DET_MAX_TERMS:
                    raise DeterminantBudget("product of block determinants: up to %d terms (%d-minor of %d) > "
                                            "DET_MAX_TERMS = %d" % (size, done, len(matrix), DET_MAX_TERMS))
                out = out * d
            return out
    order = _row_order(matrix)
    rows = [matrix[i] for i in order]
    routes = ("laplace", "bareiss") if _mask_profile(rows) <= LAPLACE_MAX_MASKS else ("bareiss", "laplace")
    for k, route in enumerate(routes):
        try:
            if route == "laplace":
                return _perm_sign(order) * _laplace(rows, one)
            return _bareiss(matrix, one)
        except DeterminantBudget as err:
            # budget of the first route exceeded: the other route (memory returned to the OS first)
            STATS["det-fallback"] += 1
            if k:
                raise DeterminantBudget("%s; %s" % (first, err)) from None
            first = err
            _pressure_relief()


LAPLACE_MAX_MASKS = 3000    # widest layer of the column-mask recursion; above it: Bareiss


def _mask_profile(rows):
    """max over k of the number of column masks reachable after k rows (support pattern only)."""
    cols = [[j for j, x in enumerate(r) if x != 0] for r in rows]
    layer, widest = {0}, 1
    for c in cols:
        layer = {m | (1 << j) for m in layer for j in c if not m >> j & 1}
        widest = max(widest, len(layer))
        if widest > LAPLACE_MAX_MASKS:
            break
    return widest


def _bareiss(matrix, one):
    """Fraction-free elimination over Z[t] (exact divisions), pivot of fewest terms, then sparsest cross.
    DeterminantBudget when the process RSS exceeds DET_MAX_RSS_MB after DET_MIN_GROWTH_MB growth in this call."""
    rows = [list(r) for r in matrix]
    prev, sign = one, 1
    rss0 = _rss_mb()
    while len(rows) > 1:
        rc = [sum(1 for x in r if x != 0) for r in rows]
        cc = [sum(1 for r in rows if r[j] != 0) for j in range(len(rows))]
        cand = [(len(x), rc[i] * cc[j], i, j) for i, r in enumerate(rows) for j, x in enumerate(r) if x != 0]
        if not cand:
            return 0 * one
        _, _, i, j = min(cand)
        if i:
            rows[0], rows[i] = rows[i], rows[0]
            sign = -sign
        if j:
            for r in rows:
                r[0], r[j] = r[j], r[0]
            sign = -sign
        p, top = rows[0][0], rows[0][1:]
        new = []
        for r in rows[1:]:
            new.append([(p * x - r[0] * y) / prev for x, y in zip(r[1:], top)])
            if rss0 is not None:
                rss = _rss_mb()
                if rss > DET_MAX_RSS_MB and rss - rss0 > DET_MIN_GROWTH_MB:
                    raise DeterminantBudget("Bareiss: RSS %.0f MB > DET_MAX_RSS_MB = %d at size %d"
                                            % (rss, DET_MAX_RSS_MB, len(rows)))
        rows = new
        prev = p
    return sign * rows[0][0]


def _row_order(matrix):
    """Greedy row order for the Laplace recursion: next row = smallest union of used columns,
    then fewest nonzeros (the number of live column masks after k rows is <= C(|union|, k))."""
    cols = [frozenset(j for j, x in enumerate(r) if x != 0) for r in matrix]
    left, used, order = set(range(len(matrix))), set(), []
    while left:
        i = min(left, key=lambda i: (len(used | cols[i]), len(cols[i]), i))
        order.append(i)
        used |= cols[i]
        left.remove(i)
    return order


def linear_minor(C, sources, flow, n, N):
    matrix, scal, denom = linear_minor_matrix(C, sources, flow, n, N)
    if matrix is None:
        return _ctx(N).constant(0), 1
    return scal * _det(matrix, _ctx(N).constant(1)), denom


def linear_minor_matrix(C, sources, flow, n, N):
    """U^n-normalized oriented cofactor (explore/nonSP/verify/k4_periods/current_minor.py),
    integer sources and integer tree flow; returns an fmpz_mpoly and an integer denominator."""
    forms, scal, denom = linear_minor_forms(C, sources, flow, n, N)
    if forms is None:
        return None, 0, 1
    ctx = _ctx(N)
    return [[_linform(ctx, N, f) for f in row] for row in forms], scal, denom


def linear_minor_forms(C, sources, flow, n, N):
    """linear_minor_matrix with the entries as {edge: integer coefficient} (linear forms in t)."""
    h = len(sources[0])

    def slot(r, j):
        return n * r + j if j < n else n * n + (j - n) * n + r

    ext = [list(c) + list(y) for c, y in zip(zip(*C), flow)]
    dim = n * (n + h)
    cols = [[0] * dim for _ in range(N)]
    for e, b in enumerate(ext):
        for r in range(n):
            for j, v in enumerate(b):
                cols[e][slot(r, j)] = b[r] * v
    ech, rank = fmpq_mat(cols).rref()
    if rank != N:
        return None, 0, 1
    piv = []
    for i in range(N):
        piv.append(next(j for j in range(dim) if ech[i, j] != 0))
    pset = set(piv)
    comp = [j for j in range(dim) if j not in pset]
    detp = int(fmpz_mat([[row[j] for j in piv] for row in cols]).det())
    sign = (-1) ** (sum(j - i for i, j in enumerate(piv)) + (n * n - 1) * N)
    denom = 1
    matrix = []
    for j in comp:
        w = [Fraction(int(ech[i, j].p), int(ech[i, j].q)) for i in range(N)]
        sc = lcm(*(v.denominator for v in w))
        denom *= sc
        null = [0] * dim
        null[j] = sc
        for pos, v in zip(piv, w):
            null[pos] = -int(v * sc)
        row = []
        for r in range(n):
            con = [sum(null[slot(r, k)] * v for k, v in enumerate(b)) for b in ext]
            for s in range(n):
                if (r, s) != (n - 1, n - 1):
                    terms = {}
                    for e, b in enumerate(ext):
                        c = b[s] * con[e]
                        if c:
                            terms[e] = c
                    row.append(terms)
        matrix.append(row)
    return matrix, sign * detp, denom


# ------------------------------------------------------------------ cycle basis of the linear minor (FAST.md 1.3a)

BASIS_SEED = 20261214
BASIS_CANDIDATES = 24       # random (spanning tree, cycle order) bases scored when the default basis is not cheap
BASIS_CHEAP = 10 ** 6       # a priori coefficient products below which the default basis is kept
NUMERATOR_BASIS = {}        # basis of the last numerator(): tree, cycle order, estimates


def _kruskal(G, order):
    """Spanning tree (sorted edge indices) taking the edges in `order`."""
    parent = list(range(G.nv))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    tree = []
    for e in order:
        a, b = G.edges[e]
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb
            tree.append(int(e))
    return sorted(tree)


def _cycle_basis(G, tree, order):
    """Fundamental cycles of `tree` in the row order `order`, positively oriented (det[B^T; C] > 0)."""
    C = G.cycle_matrix(tree=tree)
    C = [list(C[i]) for i in order]
    if _perm_sign(order) < 0:
        C[0] = [-x for x in C[0]]
    return C


def _minor_bounds(G):
    """M_j (COST.md section 1 (iv)): monomials of degree j, chain sums <= n-1; support bound of a j-minor of L,
    j = 0..n^2-1."""
    n = G.loops
    top = n * n - 1
    out = [1] + [0] * top
    for ch in series_chains(G):
        l = len(ch.edges)
        f = [math.comb(i + l - 1, l - 1) for i in range(n)]
        new = [0] * (top + 1)
        for i, x in enumerate(out):
            if x:
                for j, y in enumerate(f[:top + 1 - i]):
                    new[i + j] += x * y
        out = new
    return out


def _det_estimate(sizes, Mk, stop=None):
    """A priori coefficient products of _det on the support pattern `sizes` (entry: number of terms, 0: zero),
    COST.md section 1 (iv) on the actual pattern: per block of the matching / SCC split (size > 6), Laplace
    sum_j w_j (sum of the terms of row j+1) M_j over _row_order (w_j column masks after j rows), or, widest layer
    > LAPLACE_MAX_MASKS, Bareiss sum_j (m-j)^2 (2 M_j^2 + M_{j+1} M_{j-1}).  inf once above `stop`."""
    if not sizes:
        return 0
    if len(sizes) > 6:
        b = _blocks(sizes)
        if b is None:
            return 0
        if len(b[1]) > 1:
            total = 0
            for blk in b[1]:
                total += _det_estimate(blk, Mk, None if stop is None else stop - total)
                if stop is not None and total > stop:
                    return math.inf
            return total
    m = len(sizes)
    rows = [sizes[i] for i in _row_order(sizes)]
    layer, total = {0}, 0
    for k, row in enumerate(rows):
        cols = [j for j, x in enumerate(row) if x]
        total += len(layer) * sum(row) * Mk[k]
        layer = {x | (1 << j) for x in layer for j in cols if not x >> j & 1}
        if len(layer) > LAPLACE_MAX_MASKS:
            total = sum((m - j) ** 2 * (2 * Mk[j] ** 2 + Mk[j + 1] * Mk[j - 1]) for j in range(1, m))
            break
        if stop is not None and total > stop:
            return math.inf
    return total if stop is None or total <= stop else math.inf


def _choose_basis(G, score):
    """(tree, C) for the linear minors.  score(tree, C, stop) = a priori cost (_det_estimate) of the determinants
    in that basis.  Default basis (Kruskal tree in edge order, cycles in cotree order) if its score <= BASIS_CHEAP;
    else the cheapest of the default and BASIS_CANDIDATES random bases (Kruskal tree of a random edge order,
    random cycle order, seed BASIS_SEED).  The numerator P does not depend on the basis (FAST.md 1.3a)."""
    n, N = G.loops, G.ne
    tree, order = G.spanning_tree(), list(range(n))
    C = G.cycle_matrix()
    best = (score(tree, C, None), tree, order, C)
    info = {"default_estimate": best[0], "candidates": 1}
    if best[0] > BASIS_CHEAP:
        rng = random.Random(BASIS_SEED)
        seen = {(tuple(tree), tuple(order))}
        for _ in range(BASIS_CANDIDATES):
            eo = list(range(N))
            rng.shuffle(eo)
            tr = _kruskal(G, eo)
            co = list(range(n))
            rng.shuffle(co)
            if (tuple(tr), tuple(co)) in seen:
                continue
            seen.add((tuple(tr), tuple(co)))
            Cc = _cycle_basis(G, tr, co)
            sc = score(tr, Cc, best[0])
            info["candidates"] += 1
            if sc < best[0]:
                best = (sc, tr, co, Cc)
    NUMERATOR_BASIS.clear()
    NUMERATOR_BASIS.update(tree=best[1], cycle_order=best[2], estimate=best[0], **info)
    return best[1], best[3]


def _linform(ctx, N, terms):
    d = {}
    for e, c in terms.items():
        ex = [0] * N
        ex[e] = 1
        d[tuple(ex)] = c
    return ctx.from_dict(d) if d else ctx.constant(0)


def _U(C, N):
    ctx = _ctx(N)
    t = ctx.gens()
    n = len(C)
    M = [[_linform(ctx, N, {e: C[r][e] * C[s][e] for e in range(N) if C[r][e] * C[s][e]})
          for s in range(n)] for r in range(n)]
    return _det(M, ctx.constant(1)) if n else ctx.constant(1)


def numerator(G, lam, H, T):
    """(P in Z[t], scalar Fraction c, power q): density = c P / U^q, U maximally divided out."""
    n, N = G.loops, G.ne
    scale = lcm(*(Fraction(x).denominator for row in lam for x in row)) if H else 1
    base = [[int(scale * Fraction(x)) for x in row] for row in lam]
    inc = G.incidence()

    def forms(tree, C, extra=None):
        src = [list(r) for r in base]
        if extra is not None:
            for r, v in zip(src, extra):
                r.append(int(v))
        hh = len(src[0])
        src.append([-sum(r[a] for r in src) for a in range(hh)])
        flow = [[int(x) for x in row] for row in tree_flow(G, src, tree=tree)]
        return linear_minor_forms(C, src, flow, n, N)

    # basis of least a priori determinant cost: T=0 the linear minor, T=1 the first min(N, 3) diagonal minors
    Mk = _minor_bounds(G)
    probes = [None] if T == 0 else inc[:3]

    def score(tree, C, stop):
        total = 0
        for x in probes:
            f = forms(tree, C, x)[0]
            if f is not None:
                total += _det_estimate([[len(v) for v in row] for row in f], Mk,
                                       None if stop is None else stop - total)
            if stop is not None and total > stop:
                return math.inf
        return total

    tree, C = _choose_basis(G, score)
    ctx = _ctx(N)
    one = ctx.constant(1)

    def minor(extra=None):
        f, scal, denom = forms(tree, C, extra)
        if f is None:
            return ctx.constant(0), 1
        return scal * _det([[_linform(ctx, N, v) for v in row] for row in f], one, Mk), denom

    t = ctx.gens()
    if T == 0:
        P, den = minor()
        c = Fraction(1, den * scale ** (H * n))
        power = Fraction(n + H)
    else:
        diag = [minor(row) for row in inc]
        Lc = lcm(*(d for _, d in diag))
        dg = [p * (Lc // d) for p, d in diag]
        acc = ctx.constant(0)

        def exact(poly, mono):
            try:
                return poly / mono
            except DomainError:
                raise ArithmeticError("polarization left a time denominator") from None

        if n == 2:
            # sum_e diag_e / (2 t_e)
            for e in range(N):
                acc += exact(dg[e], t[e])
            c = Fraction(1, 2 * Lc)
        elif n == 4:
            # sum_e 3 diag_e/(4 t_e^2) + sum_{e<f} mixed_ef/(8 t_e t_f), streamed with a running denominator
            for e in range(N):
                acc += 6 * exact(dg[e], t[e] ** 2)
            for e, f in combinations(range(N), 2):
                plus = [a + b for a, b in zip(inc[e], inc[f])]
                minus = [a - b for a, b in zip(inc[e], inc[f])]
                (pp, dp), (pm, dm) = minor(plus), minor(minus)
                newL = lcm(Lc, dp, dm)
                if newL != Lc:
                    r = newL // Lc
                    acc *= r
                    dg = [g * r for g in dg]
                    Lc = newL
                m = pp * (Lc // dp) + pm * (Lc // dm) - 2 * dg[e] - 2 * dg[f]
                acc += exact(m, t[e] * t[f])
            c = Fraction(1, 8 * Lc)
        else:
            raise NotImplementedError("T=1 polarization implemented for n = 2, 4 (odd n vanish)")
        P = acc * (-1) ** (H * n * n)
        c /= scale ** (H * n)
        power = Fraction(n + H) + Fraction(1, 2)
    if P == 0:
        return P, Fraction(0), Fraction(0)
    U = _U(C, N)
    while power >= 1:
        try:
            P = P / U             # exact division; DomainError at once if U does not divide P (divmod: full remainder)
        except DomainError:
            break
        power -= 1
    # content into the scalar
    g = math.gcd(*[int(x) for x in P.coeffs()])
    if g > 1:
        P = P // g
        c *= g
    return P, c, power


# ------------------------------------------------------------------ chain collapse

def collapse_dict(G, terms):
    """{exponent: Fraction} -> {alpha: sum coeff prod a_e! / (alpha_c - 1)!}, core edges."""
    chains = series_chains(G)
    anchors = sorted({ch.vertices[0] for ch in chains} | {ch.vertices[-1] for ch in chains})
    lab = {v: i for i, v in enumerate(anchors)}
    core = [(lab[ch.vertices[0]], lab[ch.vertices[-1]]) for ch in chains]
    of = [None] * G.ne
    for k, ch in enumerate(chains):
        for e in ch.edges:
            of[e] = k
    lens = [len(ch.edges) for ch in chains]
    out = {}
    for ex, co in terms.items():
        alpha = list(lens)
        w = 1
        for e, a in enumerate(ex):
            if a:
                alpha[of[e]] += a
                w *= factorial(a)
        key = tuple(alpha)
        out[key] = out.get(key, Fraction(0)) + co * w
    res = {}
    for alpha, v in out.items():
        if v:
            den = 1
            for a in alpha:
                den *= factorial(a - 1)
            res[alpha] = v / den
    return core, res, chains


def collapse(G, P, c):
    """sum_terms coeff prod a_e! / (alpha_c - 1)!  ->  {alpha: Fraction}, core edges."""
    chains = series_chains(G)
    anchors = sorted({ch.vertices[0] for ch in chains} | {ch.vertices[-1] for ch in chains})
    lab = {v: i for i, v in enumerate(anchors)}
    core = [(lab[ch.vertices[0]], lab[ch.vertices[-1]]) for ch in chains]
    of = [None] * G.ne
    for k, ch in enumerate(chains):
        for e in ch.edges:
            of[e] = k
    m = len(chains)
    lens = [len(ch.edges) for ch in chains]
    maxdeg = max(P.degrees()) if P.degrees() else 0
    fact = [factorial(i) for i in range(maxdeg + 1)]
    groups = {}
    for ex, co in zip(P.monoms(), P.coeffs()):
        alpha = list(lens)
        w = 1
        for e, a in enumerate(ex):
            if a:
                alpha[of[e]] += a
                w *= fact[a]
        key = tuple(alpha)
        v = int(co) * w
        if key in groups:
            groups[key] += v
        else:
            groups[key] = v
    out = {}
    for alpha, v in groups.items():
        if v:
            den = 1
            for a in alpha:
                den *= factorial(a - 1)
            out[alpha] = c * Fraction(v, den)
    return core, {a: v for a, v in out.items() if v}, chains


# ------------------------------------------------------------------ periods (read-only tables, in process)

_WORKER = None


def _worker():
    global _WORKER
    if _WORKER is None:
        path = REPO / "code/htk/_bulk_period_worker.py"
        src = path.read_text()
        cut = src.rindex("\nfor line in sys.stdin:")
        mod = types.ModuleType("_fast_period_worker")
        mod.__file__ = str(path)
        saved = sys.dont_write_bytecode
        sys.dont_write_bytecode = True
        try:
            exec(compile(src[:cut], str(path), "exec"), mod.__dict__)
        finally:
            sys.dont_write_bytecode = saved
        gutil = mod.gutil
        wrap = types.SimpleNamespace(**{k: getattr(gutil, k) for k in dir(gutil) if not k.startswith("__")})
        wrap.convergent = _make_convergent(gutil.subset_table)
        mod.gutil = wrap
        _WORKER = mod
    return _WORKER


def _make_convergent(subset_table):
    """gutil.convergent (sum_{e in S} a_e > q h(S) for every proper nonempty S, sum a = h q),
    same inequalities, integer form den(q) s_S > num(q) h(S), all S at once (numpy)."""
    import numpy as np
    tables = {}

    def convergent(edges, powers, q):
        edges = tuple(edges)
        q = Fraction(q)
        key = (edges, q)
        tab = tables.get(key)
        if tab is None:
            N, hs = subset_table(edges)
            full = (1 << N) - 1
            masks = np.array([[(m >> i) & 1 for i in range(N)] for m in range(1, full)], dtype=np.int64)
            thr = np.array([q.numerator * hs[m] for m in range(1, full)], dtype=np.int64)
            tab = tables[key] = (masks, thr, q.numerator * hs[full], q.denominator)
        masks, thr, total, den = tab
        if sum(powers) * den != total:
            return False
        return bool(np.all(masks.dot(np.array(powers, dtype=np.int64)) * den > thr))

    return convergent


_PERIOD_CACHE = {}
MEM_SOFT_MB = 1100          # above this RSS (before an entry) the period-table caches are released


def release_caches():
    """Drop the in-process period tables and memo caches (read_core_table, per5 reducers,
    worker parameter caches, gutil convergence cache, _PERIOD_CACHE); gc."""
    import gc
    _PERIOD_CACHE.clear()
    W = _WORKER
    if W is not None:
        W.read_core_table.cache_clear()
        W.parameter_caches.clear()
        W.last_parameter = None
    for name in ("per5", "cores", "gutil", "prop", "laurent"):
        m = sys.modules.get(name)
        if m is None:
            continue
        for k in ("_red", "_tables", "_systems", "_recog", "_conv_cache", "_LOWER_KEYS"):
            v = getattr(m, k, None)
            if isinstance(v, dict):
                v.clear()
    gc.collect()


_LIBC = []


def _pressure_relief():
    """macOS: return free malloc pages to the OS (malloc_zone_pressure_relief); no-op elsewhere."""
    if not _LIBC:
        try:
            import ctypes
            lib = ctypes.CDLL("/usr/lib/libSystem.B.dylib")
            lib.malloc_zone_pressure_relief.restype = ctypes.c_size_t
            lib.malloc_zone_pressure_relief.argtypes = [ctypes.c_void_p, ctypes.c_size_t]
            _LIBC.append(lib)
        except (OSError, AttributeError):
            _LIBC.append(None)
    if _LIBC[0] is not None:
        _LIBC[0].malloc_zone_pressure_relief(None, 0)


def _memory_check():
    try:
        import psutil
    except ImportError:
        return
    rss = psutil.Process().memory_info().rss
    if rss > MEM_SOFT_MB * 2 ** 20:
        _pressure_relief()
        STATS["relief"] += 1
        if psutil.Process().memory_info().rss > MEM_SOFT_MB * 2 ** 20:
            release_caches()
            _pressure_relief()
            STATS["released"] += 1


def periods(core, q, coefficients):
    """sum_alpha c_alpha I_core(alpha; q) by the read-only period tables, per-alpha memoized."""
    if any(a == b for a, b in core):
        if len(core) == 1 and len(coefficients) == 1:
            return {"1": next(iter(coefficients.values()))}
        raise ValueError("contracted scalar graph with a nontrivial self loop")
    W = _worker()
    key0 = (tuple(core), str(q))
    total = {}
    missing = []
    for alpha, c in coefficients.items():
        k = key0 + (alpha,)
        if k not in _PERIOD_CACHE:
            missing.append(alpha)
    if missing:
        for alpha in missing:
            ans = W.evaluate({"edges": [list(e) for e in core], "q": str(q),
                              "coefficients": [[list(alpha), "1"]]})
            if "missing" in ans or "error" in ans:
                raise ArithmeticError("period lookup: %s" % ans)
            _PERIOD_CACHE[key0 + (alpha,)] = {lab: Fraction(v) for lab, v in ans["coefficients"].items()}
    for alpha, c in coefficients.items():
        for lab, v in _PERIOD_CACHE[key0 + (alpha,)].items():
            total[lab] = total.get(lab, Fraction(0)) + c * v
    return total


# ------------------------------------------------------------------ entry point

def _graph(edges):
    if isinstance(edges, Graph):
        return edges
    edges = [tuple(map(int, e)) for e in edges]
    nv = 1 + max(max(e) for e in edges)
    return Graph(nv, edges)


def _lam_rows(G, lam, H):
    """nv-1 rows of Fractions; validation of subject/evaluator check_bulk_inputs (= evaluate, cost_estimate)."""
    return check_bulk_inputs(G, int(H), 0, lam)[0]


def _is_sp(G, D):
    try:
        return sp_reduce(G, D=D)
    except NotSeriesParallel:
        return None


def evaluate_fast(edges, H, T, lam, word=None, route=None):
    """K_Gamma(lam; 0) as {canonical label: Fraction}; labels as in subject/evaluator.

    Inputs validated by subject/evaluator check_bulk_inputs (sources, word; same exceptions as evaluate);
    a word with a slot of positive power: NotImplementedError (power-0 entries are the empty word)."""
    H, T = int(H), int(T)
    G = _graph(edges)
    lamr, w = check_bulk_inputs(G, H, T, lam, word)
    if w:
        raise NotImplementedError("evaluate_fast: word insertions are not implemented")
    n, N, D = G.loops, G.ne, H + T
    if not G.is_connected() or N != D * n + 1:
        raise ValueError("a connected tight graph with N = (H+T)n+1 is required")
    if n == 0:
        raise NotImplementedError("zero-loop graphs: use subject/evaluator")
    if T >= 2 or (T == 1 and n % 2):
        STATS["zero"] += 1
        LAST.clear(); LAST.update(route="zero")
        return {}
    if D >= 2 and not admissible(G, D):
        STATS["zero"] += 1
        LAST.clear(); LAST.update(route="zero-sparsity")
        return {}
    _memory_check()
    red = None if route in ("periods", "periods-first") else _is_sp(G, D)
    if red is not None and route != "sp" and ((T == 1 and n in T1_LOOPS) or H >= SP_PERIODS_MIN_H):
        try:
            return evaluate_fast(G, H, T, lamr, route="periods-first")
        except (ArithmeticError, NotImplementedError, DeterminantBudget):
            # period missing, t1mod failure, T=1 with n not in {2, 4}, determinant budget: spred
            STATS["sp-fallback"] += 1
    if red is not None:
        res = red.integrate(lamr, T=T, check=0)
        STATS["sp"] += 1
        LAST.clear(); LAST.update(route="sp")
        if hasattr(res, "c"):
            return _canonical({"1" if not k else "pi^%d" % k: v for k, v in res.c.items()})
        return _canonical({"1": Fraction(res)})
    if T == 1 and n not in T1_LOOPS:
        raise NotImplementedError("T=1 periods route (FAST.md 1.4, 1.5): n in {2, 4}, not n = %d" % n)
    note = {}
    if T == 1 and route != "symbolic" and N > T1_SYMBOLIC_MAX_EDGES:
        info = {}
        try:
            res = t1mod.t1_numerator(G, lamr, H, stats=info, max_support=T1_MAX_SUPPORT)
        except ArithmeticError as err:
            # degenerate sources (A_0 rank, calibration), CRT beyond the prime cap: symbolic polarization 1.5
            if route == "periods-first":
                raise
            res = None
            note = {"t1mod_error": "%s: %s" % (type(err).__name__, err)}
            STATS["t1mod-fallback"] += 1
        if res is not None:
            terms, q = res
            core, coeffs, chains = collapse_dict(G, terms)
            LAST.clear(); LAST.update(route="periods-t1mod", q=q, core=core, alphas=len(coeffs), **info)
            STATS["periods-t1mod"] += 1
            if not coeffs:
                return {}
            return _canonical(periods(core, q, coeffs))
    P, c, q = numerator(G, lamr, H, T)
    basis = dict(NUMERATOR_BASIS)
    if c == 0:
        LAST.clear(); LAST.update(route="periods", terms=0, basis=basis, **note)
        return {}
    core, coeffs, chains = collapse(G, P, c)
    LAST.clear(); LAST.update(route="periods", terms=len(P), q=q, core=core, alphas=len(coeffs), basis=basis, **note)
    STATS["periods"] += 1
    if not coeffs:
        return {}
    return _canonical(periods(core, q, coeffs))
