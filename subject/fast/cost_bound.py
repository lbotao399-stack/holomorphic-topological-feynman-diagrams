"""A priori cost of the exact non-SP routes (COST.md) and its check against measured sizes.

Bound (COST.md section 1; s08 Proposition "Cost of exact non-series--parallel evaluation", prop:nspcost), Gamma
tight, N = Dn+1 edges, chains c (maximal series paths, lengths l_c), core = Gamma with each chain one edge, m = number
of chains, columns C_c of the cycle matrix, r*(S) = rank{C_c : c in S}, cc*(S) = number of components of the vector
matroid {C_c : c in S} (code: kappa), k = U-division exponent of the route (P = P0 / U^k), |w| current slots:

  d       = n^2 - 1 - nT/2 - nk + n|w|                          total degree of P (P homogeneous)
  f(S)    = (n - k + |w|) r*(S) - cc*(S)                        sum_{e in S} a_e <= f(S) on supp P
  B       = {beta in Z^m_{>=0} : |beta| = d, sum_{c in S} beta_c <= f(S)}   chain sums of supp P
  #alpha  <= |B| <= [x^d] (1 + x + ... + x^{n-1-k+|w|})^m       period-table entries (alpha_c = l_c + beta_c)
  #supp P <= sum_{beta in B} prod_c binom(beta_c + l_c - 1, l_c - 1)
  k = 0 is the a priori worst case (injection beta -> beta + 1_{cotree}).

python3 cost_bound.py n4 K/S      shard K of S (round robin, vid order) of the 1039 C-entries n <= 4 of bench_fast:
                                  fast.evaluate_fast with instrumented collapse / determinant (results compared with
                                  the stored values) -> cost_bound_n4_K.jsonl
python3 cost_bound.py n5 VID      one stored n = 5 C-entry (bench_n5 'stored') -> appended to cost_bound_n5.jsonl
python3 cost_bound.py summary     cost_bound.log from the jsonl files
"""
import json
import sys
import time
from fractions import Fraction
from math import comb
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
if str(REPO / "code") not in sys.path:
    sys.path.insert(0, str(REPO / "code"))

LAPLACE_MAX_MASKS = 3000     # = fast.LAPLACE_MAX_MASKS (widest column-mask layer before Bareiss)
T1_MAX_SUPPORT = 50000       # = fast.T1_MAX_SUPPORT (t1mod lattice size before symbolic polarization)
MAX_PRIMES = 62              # t1mod._interpolate: <= 61 CRT primes (len(mods) > 60 raises) + 1 verification prime
ENUM_BUDGET = 2_000_000      # DP states per level for the matroid count B


# ------------------------------------------------------------------ chains and the cographic matroid of the core

def chain_structure(G):
    """chains (htk.series.series_chains), lengths l_c, cycle-matrix column C_c of each chain, core edge list."""
    from htk.series import series_chains
    chains = series_chains(G)
    C = G.cycle_matrix()
    n = G.loops
    cols = [tuple(int(C[r][ch.edges[0]]) for r in range(n)) for ch in chains]
    anchors = sorted({ch.vertices[0] for ch in chains} | {ch.vertices[-1] for ch in chains})
    lab = {v: i for i, v in enumerate(anchors)}
    core = [(lab[ch.vertices[0]], lab[ch.vertices[-1]]) for ch in chains]
    return chains, [len(ch.edges) for ch in chains], cols, core


def _rank(vecs):
    """Rank over Q of integer vectors (fraction-free elimination)."""
    rows = [list(v) for v in vecs if any(v)]
    r, ncol = 0, len(rows[0]) if rows else 0
    for col in range(ncol):
        piv = next((i for i in range(r, len(rows)) if rows[i][col]), None)
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        p = rows[r]
        for i in range(r + 1, len(rows)):
            if rows[i][col]:
                a = rows[i][col]
                rows[i] = [p[col] * x - a * y for x, y in zip(rows[i], p)]
        r += 1
        if r == len(rows):
            break
    return r


def matroid_tables(cols):
    """r*[S] and kappa*[S] for every bitmask S of chains (vector matroid of the columns C_c).
    kappa*: components = classes of the union of the fundamental circuits w.r.t. a greedy basis of S,
    b in C(x, B) iff r(B - b + x) = r(B)."""
    m = len(cols)
    full = 1 << m
    rk = [0] * full
    for S in range(1, full):
        rk[S] = _rank([cols[i] for i in range(m) if S >> i & 1])
    kap = [0] * full
    for S in range(1, full):
        elems = [i for i in range(m) if S >> i & 1]
        basis, B = [], 0
        for i in elems:
            if rk[B | 1 << i] > rk[B]:
                basis.append(i)
                B |= 1 << i
        parent = {i: i for i in elems}

        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x
        for x in elems:
            if B >> x & 1:
                continue
            for b in basis:
                if rk[(B & ~(1 << b)) | 1 << x] == rk[B]:
                    parent[find(b)] = find(x)
        kap[S] = len({find(i) for i in elems})
    return rk, kap


def rank_kappa(vecs):
    """(rank, number of components) of one vector configuration (nonzero vectors)."""
    m = len(vecs)
    basis = []
    for i in range(m):
        if _rank([vecs[j] for j in basis] + [vecs[i]]) > len(basis):
            basis.append(i)
    parent = list(range(m))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for x in range(m):
        if x in basis:
            continue
        for b in basis:
            if _rank([vecs[j] for j in basis if j != b] + [vecs[x]]) == len(basis):
                parent[find(b)] = find(x)
    return len(basis), len({find(i) for i in range(m)})


def edge_subset_slack(exps, cols_e, n, k, count, seed):
    """min over `count` random edge sets S and over supp P of (n-k) r*(S) - kappa*(S) - sum_{e in S} a_e."""
    import random
    import numpy as np
    rng = random.Random(seed)
    N = len(cols_e)
    A = np.array(exps, dtype=np.int64)
    sets = []
    for _ in range(count):
        S = [e for e in range(N) if rng.random() < 0.5] or [rng.randrange(N)]
        r, kap = rank_kappa([cols_e[e] for e in S])
        sets.append((S, (n - k) * r - kap))
    Msk = np.zeros((N, count), dtype=np.int64)
    for j, (S, _) in enumerate(sets):
        Msk[S, j] = 1
    worst = (A @ Msk).max(axis=0)
    return int(min(fS - w for (S, fS), w in zip(sets, worst)))


def subset_slack(betas, rk, kap, b, m, chunk=2048):
    """min over beta in betas and nonempty chain sets S of f(S) - sum_{c in S} beta_c, f = b r* - cc*;
    number of S attaining equality for some beta.  numpy, chunks of betas."""
    import numpy as np
    full = 1 << m
    ind = np.array([[S >> i & 1 for S in range(1, full)] for i in range(m)], dtype=np.int64)   # m x (2^m - 1)
    f = np.array([b * rk[S] - kap[S] for S in range(1, full)], dtype=np.int64)
    arr = np.array(sorted(betas), dtype=np.int64).reshape(-1, m)
    best, tight = None, np.zeros(full - 1, dtype=bool)
    for i in range(0, len(arr), chunk):
        sl = f[None, :] - arr[i:i + chunk] @ ind
        mn = int(sl.min())
        best = mn if best is None else min(best, mn)
        tight |= (sl == 0).any(axis=0)
    return best, int(tight.sum())


def subset_bounds(cols, cap_mult):
    """f[S] = cap_mult * r*(S) - kappa*(S)."""
    rk, kap = matroid_tables(cols)
    return [cap_mult * rk[S] - kap[S] if S else 0 for S in range(len(rk))], rk, kap


# ------------------------------------------------------------------ counts

def _poly_mul(a, b, top):
    out = [0] * (top + 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b[:top + 1 - i]):
                out[i + j] += x * y
    return out


def chain_counts(lengths, d, b):
    """([x^d] (sum_{j<=b} x^j)^m, [x^d] prod_c sum_{j<=b} binom(j+l_c-1, l_c-1) x^j)."""
    if d < 0 or b < 0:
        return 0, 0
    one, wt = [1], [1]
    for l in lengths:
        one = _poly_mul(one, [1] * (b + 1), d)
        wt = _poly_mul(wt, [comb(j + l - 1, l - 1) for j in range(b + 1)], d)
    return (one[d] if d < len(one) else 0), (wt[d] if d < len(wt) else 0)


def minor_terms(lengths, k, cap):
    """M_k: monomials of degree k in sum(l_c) variables with every chain sum <= cap (support bound of a k-minor of L)."""
    return chain_counts(lengths, k, cap)[1]


def connected_flats(rk, kap, m):
    """Bitmasks S with kappa*(S) = 1 and S closed (r*(S + x) > r*(S) for x not in S).  The constraints
    sum_S beta <= f(S) over these S imply the constraints over all S: f is additive over components and
    f(cl S) = f(S) for connected S."""
    out = []
    for S in range(1, 1 << m):
        if kap[S] != 1:
            continue
        if all(rk[S | 1 << x] > rk[S] for x in range(m) if not S >> x & 1):
            out.append(S)
    return out


def matroid_count(lengths, f, d, b, budget=ENUM_BUDGET, flats=None):
    """(|B|, sum_{beta in B} prod_c binom(beta_c + l_c - 1, l_c - 1)), B = {beta in Z^m: |beta| = d, 0 <= beta_c <= b,
    sum_{c in S} beta_c <= f[S]} (S over the connected flats); dynamic programme over the chains, state =
    (remaining degree, partial sums of the open constraints); None if a level exceeds budget states."""
    import numpy as np
    m = len(lengths)
    if d < 0 or d > b * m:
        return 0, 0
    full = 1 << m
    cand = flats if flats is not None else range(1, full)
    active = [S for S in cand if f[S] < min(d, b * bin(S).count("1"))]
    if any(f[S] < 0 for S in active):
        return 0, 0
    last = [max(i for i in range(m) if S >> i & 1) for S in active]
    first = [min(i for i in range(m) if S >> i & 1) for S in active]
    weights = [[comb(j + l - 1, l - 1) for j in range(b + 1)] for l in lengths]
    # state columns: rem, then the sums of the open constraints (in 'open' order)
    open_ = []
    rem = np.array([d], dtype=np.int64)
    sums = np.zeros((1, 0), dtype=np.int64)
    big = chain_counts(lengths, d, b)[1] >= 1 << 62
    dt = object if big else np.int64
    cnt = np.array([1], dtype=dt)
    mono = np.array([1], dtype=dt)
    for i in range(m):
        new_open = open_ + [j for j in range(len(active)) if first[j] == i]
        sums = np.concatenate([sums, np.zeros((len(rem), len(new_open) - len(open_)), dtype=np.int64)], axis=1)
        open_ = new_open
        inc = np.array([1 if active[j] >> i & 1 else 0 for j in open_], dtype=np.int64)
        limit = np.array([f[active[j]] for j in open_], dtype=np.int64)
        cap_after = b * (m - i - 1)
        R, S_, C_, M_ = [], [], [], []
        for x in range(b + 1):
            r2 = rem - x
            ok = (r2 >= 0) & (r2 <= cap_after)
            s2 = sums + x * inc
            if len(open_):
                ok &= np.all(s2 <= limit, axis=1)
            if not ok.any():
                continue
            R.append(r2[ok]); S_.append(s2[ok])
            C_.append(cnt[ok]); M_.append(mono[ok] * weights[i][x])
        if not R:
            return 0, 0
        rem = np.concatenate(R); sums = np.concatenate(S_); cnt = np.concatenate(C_); mono = np.concatenate(M_)
        keep = [jj for jj, j in enumerate(open_) if last[j] > i]
        open_ = [open_[jj] for jj in keep]
        sums = sums[:, keep]
        key = np.concatenate([rem[:, None], sums], axis=1)
        uniq, inv = np.unique(key, axis=0, return_inverse=True)
        inv = inv.reshape(-1)
        if len(uniq) > budget:
            return None
        c2 = np.zeros(len(uniq), dtype=dt)
        m2 = np.zeros(len(uniq), dtype=dt)
        np.add.at(c2, inv, cnt)
        np.add.at(m2, inv, mono)
        rem, sums, cnt, mono = uniq[:, 0].copy(), uniq[:, 1:].copy(), c2, m2
    tot_c = sum(int(c) for c, r in zip(cnt, rem) if r == 0)
    tot_m = sum(int(x) for x, r in zip(mono, rem) if r == 0)
    return tot_c, tot_m


def lattice_size(lengths, hom_chain, d, b):
    """t1mod lower set: a in Z^{N-1}_{>=0}, chain sums <= b (hom edge removed from its chain), |a| <= d."""
    top = d
    acc = [1]
    for i, l in enumerate(lengths):
        ll = l - 1 if i == hom_chain else l
        if ll <= 0:
            continue
        acc = _poly_mul(acc, [comb(j + ll - 1, ll - 1) for j in range(b + 1)], top)
    return sum(acc[:top + 1])


# ------------------------------------------------------------------ the a priori bound

def apriori(G, H, T, k=0, wl=0, budget=ENUM_BUDGET, tables=None):
    """Bound of the proposition for the route numerator P = P0/U^k (with |w| = wl current slots).
    k = 0 is the a priori worst case.  Returns a dict of counts (None where the enumeration exceeds budget)."""
    n, N = G.loops, G.ne
    chains, lengths, cols, core = chain_structure(G)
    m = len(chains)
    d0 = n * n - 1 - (n * T) // 2
    d = d0 - n * k + n * wl
    b = n - 1 - k + wl
    if tables is None:
        tables = matroid_tables(cols) if m <= 16 else None
    if tables is not None:
        rk, kap = tables
        f = [(n - k + wl) * rk[S] - kap[S] if S else 0 for S in range(len(rk))]
        mc = matroid_count(lengths, f, d, b, budget, connected_flats(rk, kap, m))
    else:
        mc = None
    alpha_chain, mono_chain = chain_counts(lengths, d, b)
    q_old = Fraction(H * (n + 1)) + Fraction(T * (n + 1), 2) + wl
    out = {
        "n": n, "N": N, "H": H, "T": T, "k": k, "w": wl, "chains": m, "lengths": lengths, "core": core,
        "degree": d, "chain_degree_max": b, "edge_degree_max": b,
        "f_full": f[(1 << m) - 1] if m and tables is not None else None,
        "alpha_chain": alpha_chain, "monomials_chain": mono_chain,
        "alpha_matroid": None if mc is None else mc[0], "monomials_matroid": None if mc is None else mc[1],
        "alpha_closed": comb(d + m - 1, m - 1) if m else 1, "alpha_power": max(b + 1, 1) ** m,
        "monomials_closed": comb(d + N - 1, N - 1),
        "beta_factors_per_monomial": N - m,
        "q_old": str(q_old),
        "alpha_old_s07": comb(int(q_old * n) - 1, m - 1) if m else 1,
        "monomials_old_s08": comb(int(n * q_old) - 1, N - 1),
    }
    out["alpha"] = out["alpha_matroid"] if out["alpha_matroid"] is not None else alpha_chain
    out["monomials"] = out["monomials_matroid"] if out["monomials_matroid"] is not None else mono_chain
    # determinant stage (fast.py T=0 / polarization: one (n^2-1)-matrix of linear forms in N variables)
    mL = n * n - 1
    Mk = [minor_terms(lengths, j, n - 1) for j in range(mL + 1)]
    out["det_size"] = mL
    out["laplace_steps_max"] = sum(min(comb(mL, j), LAPLACE_MAX_MASKS) * (mL - j) for j in range(mL))
    out["laplace_products_max"] = sum(min(comb(mL, j), LAPLACE_MAX_MASKS) * (mL - j) * N * Mk[j] for j in range(mL))
    out["bareiss_products_max"] = sum((mL - j) ** 2 * (2 * Mk[j] ** 2 + Mk[j + 1] * Mk[j - 1]) for j in range(1, mL))
    out["minor_terms_max"] = max(Mk)
    out["laplace_steps_full"] = mL * 2 ** (mL - 1)
    out["laplace_products_full"] = sum(comb(mL, j) * (mL - j) * N * Mk[j] for j in range(mL))
    if T == 1:
        hom = min(range(m), key=lambda i: lengths[i])
        out["lattice_code"] = lattice_size(lengths, hom, d0 - n * k, n - k)
        out["lattice_proved_cap"] = lattice_size(lengths, hom, d0 - n * k, n - 1 - k)
        out["polarization_dets"] = N * N
        out["t1_primes_max"] = MAX_PRIMES
    return out


# ------------------------------------------------------------------ measurement (instrumented fast.py)

def _beta_stats(G, exps, chains_of, m):
    """distinct chain-sum vectors, max edge degree, max chain degree, degrees."""
    betas, emax, degs = set(), 0, set()
    for ex in exps:
        bb = [0] * m
        s = 0
        for e, a in enumerate(ex):
            if a:
                bb[chains_of[e]] += a
                s += a
                if a > emax:
                    emax = a
        betas.add(tuple(bb))
        degs.add(s)
    cmax = max((max(bb) for bb in betas), default=0)
    return betas, emax, cmax, degs


class Probe:
    """Wraps fast.collapse, fast.collapse_dict, fast._laplace, fast._bareiss (same code; counters only)."""

    def __init__(self, fast):
        self.fast = fast
        self.rec = {}
        self._orig = dict(collapse=fast.collapse, collapse_dict=fast.collapse_dict, laplace=fast._laplace,
                          bareiss=fast._bareiss, U=fast._U)
        self.in_U = False
        probe = self

        def U(C, N):
            probe.in_U = True
            try:
                return probe._orig["U"](C, N)
            finally:
                probe.in_U = False

        def collapse(G, P, c):
            out = probe._orig["collapse"](G, P, c)
            probe.rec["P"] = [tuple(int(x) for x in ex) for ex in P.monoms()]
            probe.rec["alphas"] = len(out[1])
            return out

        def collapse_dict(G, terms):
            out = probe._orig["collapse_dict"](G, terms)
            probe.rec["P"] = list(terms)
            probe.rec["alphas"] = len(out[1])
            return out

        def laplace(matrix, one):
            if probe.in_U:
                return probe._orig["laplace"](matrix, one)
            # fast._laplace = fast._layers(...)[full]; counted copy of fast._layers (identical arithmetic)
            terms = {0: one}
            steps = prods = 0
            for row in matrix:
                nxt = {}
                for mask, minor in terms.items():
                    lm = len(minor)
                    for j, v in enumerate(row):
                        if mask >> j & 1 or not v:
                            continue
                        new = mask | (1 << j)
                        sv = v * minor
                        steps += 1
                        prods += len(v) * lm
                        if (mask >> (j + 1)).bit_count() & 1:
                            sv = -sv
                        if new in nxt:
                            nxt[new] += sv
                        else:
                            nxt[new] = sv
                terms = nxt
            r = probe.rec.setdefault("det", {"laplace_blocks": 0, "bareiss_blocks": 0, "steps": 0, "products": 0,
                                             "max_block": 0, "max_minor_terms": 0, "bareiss_products": 0})
            r["laplace_blocks"] += 1
            r["steps"] += steps
            r["products"] += prods
            r["max_block"] = max(r["max_block"], len(matrix))
            full = (1 << len(matrix[0])) - 1 if matrix else 0
            return terms.get(full, 0 * one)

        def bareiss(matrix, one):
            if probe.in_U:
                return probe._orig["bareiss"](matrix, one)
            r = probe.rec.setdefault("det", {"laplace_blocks": 0, "bareiss_blocks": 0, "steps": 0, "products": 0,
                                             "max_block": 0, "max_minor_terms": 0, "bareiss_products": 0})
            r["bareiss_blocks"] += 1
            r["max_block"] = max(r["max_block"], len(matrix))
            # counted copy of fast._bareiss
            rows = [list(x) for x in matrix]
            prev, sign = one, 1
            while len(rows) > 1:
                rc = [sum(1 for x in rr if x != 0) for rr in rows]
                cc = [sum(1 for rr in rows if rr[j] != 0) for j in range(len(rows))]
                cand = [(len(x), rc[i] * cc[j], i, j) for i, rr in enumerate(rows) for j, x in enumerate(rr) if x != 0]
                if not cand:
                    return 0 * one
                _, _, i, j = min(cand)
                if i:
                    rows[0], rows[i] = rows[i], rows[0]
                    sign = -sign
                if j:
                    for rr in rows:
                        rr[0], rr[j] = rr[j], rr[0]
                    sign = -sign
                p, top = rows[0][0], rows[0][1:]
                new = []
                lp, lprev = len(p), len(prev)
                for rr in rows[1:]:
                    nr = []
                    for x, y in zip(rr[1:], top):
                        q = (p * x - rr[0] * y) / prev
                        r["bareiss_products"] += lp * len(x) + len(rr[0]) * len(y) + len(q) * lprev
                        r["max_minor_terms"] = max(r["max_minor_terms"], len(q))
                        nr.append(q)
                    new.append(nr)
                rows = new
                prev = p
            return sign * rows[0][0]

        fast.collapse = collapse
        fast.collapse_dict = collapse_dict
        fast._laplace = laplace
        fast._bareiss = bareiss
        fast._U = U


def measure(e, fast, probe, tables_cache):
    """Run fast.evaluate_fast on a values_computed entry; measured sizes and the bound (k measured)."""
    from htk.series import series_chains
    G = fast._graph(e["graph"]["edges"])
    H, T = e["H"], e["T"]
    n, N = G.loops, G.ne
    probe.rec = {}
    want = fast._canonical(e["value"])
    t0 = time.perf_counter()
    got = fast.evaluate_fast(e["graph"]["edges"], H, T, e["sources"])
    wall = time.perf_counter() - t0
    last = dict(fast.LAST)
    route = last.get("route")
    row = {"vid": e["vid"], "id": e["id"], "T": T, "n": n, "H": H, "N": N, "route": route,
           "equal": got == want, "wall": round(wall, 4)}
    if route not in ("periods", "periods-t1mod") or "P" not in probe.rec:
        row["numerator"] = False
        if route in ("periods",) and last.get("terms") == 0:
            row["note"] = "zero numerator"
        return row
    q = Fraction(last["q"])
    q0 = n + H + Fraction(T, 2)
    k = q0 - q
    assert k.denominator == 1 and k >= 0
    k = int(k)
    chains = series_chains(G)
    of = [None] * N
    for ci, ch in enumerate(chains):
        for x in ch.edges:
            of[x] = ci
    m = len(chains)
    betas, emax, cmax, degs = _beta_stats(G, probe.rec["P"], of, m)
    key = tuple(tuple(int(G.cycle_matrix()[r][ch.edges[0]]) for r in range(n)) for ch in chains)
    if key not in tables_cache:
        tables_cache[key] = matroid_tables(list(key))
    rk, kap = tables_cache[key]
    bd = apriori(G, H, T, k=k, tables=(rk, kap))
    bd0 = apriori(G, H, T, k=0, tables=(rk, kap)) if k else bd
    full = 1 << m
    slack, tight_sets = subset_slack(betas, rk, kap, n - k, m)
    Cm = G.cycle_matrix()
    cols_e = [tuple(int(Cm[r][x]) for r in range(n)) for x in range(N)]
    edge_slack = edge_subset_slack(probe.rec["P"], cols_e, n, k, 64, e["vid"])
    row.update(numerator=True, k=k, edge_subset_slack=edge_slack, q=str(q), chains=m, lengths=bd["lengths"], degrees=sorted(degs),
               edge_deg=emax, chain_deg=cmax, terms=len(probe.rec["P"]), alphas=probe.rec["alphas"],
               betas=len(betas), matroid_slack_min=slack, tight_sets=tight_sets, subsets=full - 1,
               det=probe.rec.get("det"), t1=({x: last.get(x) for x in ("k", "support", "terms", "primes")}
                                             if route == "periods-t1mod" else None),
               bound=bd, bound_k0=bd0)
    return row


def _entries(kind):
    vals = json.load(open(REPO / "subject/atlas/values_computed.json"))["values"]
    if kind == "n4":
        scan = set()
        for line in open(REPO / "subject/evaluator/review_scan.jsonl"):
            scan.add(json.loads(line)["vid"])
        out = [e for e in vals if e["vid"].startswith("C") and e["vid"] in scan
               and len(e["graph"]["edges"]) - e["graph"]["nv"] + 1 <= 4]
    else:
        out = [e for e in vals if e["vid"].startswith("C") and len(e["graph"]["edges"]) - e["graph"]["nv"] + 1 == 5]
    return sorted(out, key=lambda e: e["vid"])


def run(kind, arg):
    sys.path.insert(0, str(HERE))
    import fast
    probe = Probe(fast)
    fast._worker()
    tables = {}
    if kind == "n4":
        K, S = map(int, arg.split("/"))
        todo = [e for i, e in enumerate(_entries("n4")) if i % S == K]
        if len(sys.argv) > 3:
            only = set(sys.argv[3].split(","))
            todo = [e for e in _entries("n4") if e["vid"] in only]
        out = open(HERE / ("cost_bound_n4_%d.jsonl" % K), "w")
    else:
        todo = [e for e in _entries("n5") if e["vid"] == arg]
        out = open(HERE / "cost_bound_n5.jsonl", "a")
    for e in todo:
        try:
            row = measure(e, fast, probe, tables)
        except Exception as ex:  # recorded, counted as a failure in the summary
            row = {"vid": e["vid"], "id": e["id"], "T": e["T"], "n": len(e["graph"]["edges"]) - e["graph"]["nv"] + 1,
                   "H": e["H"], "route": "error", "equal": False, "wall": 0.0, "numerator": False,
                   "error": "%s: %s" % (type(ex).__name__, str(ex)[:200])}
        out.write(json.dumps(row) + "\n")
        out.flush()
        print(e["vid"], row["route"], row.get("terms"), row.get("alphas"),
              row["bound"]["alpha"] if row.get("numerator") else "", "%.2fs" % row["wall"], flush=True)
    out.close()


# ------------------------------------------------------------------ summary

def _ratio(a, b):
    return a / b if b else float("nan")


def summary():
    rows = []
    for p in sorted(HERE.glob("cost_bound_n4_*.jsonl")) + [HERE / "cost_bound_n5.jsonl"]:
        if p.exists():
            rows += [json.loads(x) for x in p.read_text().split("\n") if x.strip()]
    seen, uniq = set(), []
    for r in rows:
        if r["vid"] not in seen:
            seen.add(r["vid"])
            uniq.append(r)
    rows = sorted(uniq, key=lambda r: r["vid"])
    num = [r for r in rows if r.get("numerator")]
    L = []
    w = L.append
    w("# cost_bound: %d entries (n<=4: %d, n=5: %d); exact numerator routes: %d; equal to stored value: %d/%d"
      % (len(rows), sum(r["n"] <= 4 for r in rows), sum(r["n"] == 5 for r in rows), len(num),
         sum(r["equal"] for r in rows), len(rows)))
    w("# routes: " + ", ".join("%s %d" % (k, sum(r["route"] == k for r in rows))
                               for k in sorted({r["route"] for r in rows})))
    w("# per entry (numerator routes): vid T n H N route k | deg/d | edge_deg chain_deg <= n-1-k | terms <= M_B (M_chain)"
      " | alpha <= |B| (chain) (s07 old) | matroid slack (>=0) tight sets | det steps <= bound, products <= bound"
      " | t1 lattice (code cap n-k / proved cap n-1-k), primes <= 62 | equal")
    checks = {"degree": 0, "edge_deg": 0, "chain_deg": 0, "terms": 0, "alphas": 0, "alphas_k0": 0, "slack": 0,
              "edge_slack": 0,
              "steps": 0, "products": 0, "terms_k0": 0, "lattice": 0, "primes": 0}
    nchk = {x: 0 for x in checks}
    for r in num:
        b, b0 = r["bound"], r["bound_k0"]
        det = r.get("det") or {}
        t1 = r.get("t1") or {}

        def ok(name, cond):
            nchk[name] += 1
            checks[name] += bool(cond)
            return "" if cond else " VIOLATION(%s)" % name
        flags = ok("degree", r["degrees"] == [b["degree"]])
        flags += ok("edge_deg", r["edge_deg"] <= b["edge_degree_max"])
        flags += ok("chain_deg", r["chain_deg"] <= b["chain_degree_max"])
        flags += ok("terms", r["terms"] <= b["monomials"])
        flags += ok("terms_k0", r["terms"] <= b0["monomials"])
        flags += ok("alphas", r["alphas"] <= b["alpha"])
        flags += ok("alphas_k0", r["alphas"] <= b0["alpha"])
        flags += ok("slack", r["matroid_slack_min"] >= 0)
        flags += ok("edge_slack", r["edge_subset_slack"] >= 0)
        dstr = ""
        if det:
            reps = 1 if r["T"] == 0 else b["polarization_dets"]
            if r["route"] == "periods":
                flags += ok("steps", det["steps"] <= reps * b["laplace_steps_max"])
                flags += ok("products", det["products"] <= reps * b["laplace_products_max"]
                            and det["bareiss_products"] <= reps * b["bareiss_products_max"])
            dstr = "laplace %d blk %d steps (<= %d) %d prod (<= %.2e); bareiss %d blk %d prod (<= %.2e)" % (
                det["laplace_blocks"], det["steps"], b["laplace_steps_max"], det["products"],
                b["laplace_products_max"], det["bareiss_blocks"], det["bareiss_products"], b["bareiss_products_max"])
        tstr = ""
        if t1:
            flags += ok("lattice", t1["support"] == lattice_check(r))
            if t1.get("primes") is not None:
                flags += ok("primes", t1["primes"] <= MAX_PRIMES)
            tstr = "lattice %s (code %d, proved cap %d) primes %s" % (t1["support"], b["lattice_code"],
                                                                     b["lattice_proved_cap"], t1.get("primes"))
        w("%s %d %d %d %d %s k=%d | %s/%d | %d %d <= %d | %d <= %d (%d) | %d <= %d (%d) (old %d) | %d %d/%d | %s | %s | %s%s"
          % (r["vid"], r["T"], r["n"], r["H"], r["N"], r["route"], r["k"], r["degrees"], b["degree"], r["edge_deg"],
             r["chain_deg"], b["chain_degree_max"], r["terms"], b["monomials"], b["monomials_chain"], r["alphas"],
             b["alpha"], b["alpha_chain"], b["alpha_old_s07"], r["matroid_slack_min"], r["tight_sets"],
             r["subsets"], dstr, tstr, "equal" if r["equal"] else "NOT EQUAL", flags))
    w("")
    w("# checks (numerator entries): " + ", ".join("%s %d/%d" % (x, checks[x], nchk[x]) for x in checks if nchk[x]))
    # class table
    cls = {}
    for r in num:
        key = (r["T"], r["n"], r["H"], r["k"], r["chains"])
        cls.setdefault(key, []).append(r)
    w("")
    w("# per class (T n H k m): entries | terms/M_B min max | alpha/|B| min max (sharp = 1) | alpha/chain min max |"
      " alpha max, |B|, chain, s07 | k=0 a priori: alpha/|B(0)| max")
    for key in sorted(cls):
        rs = cls[key]
        rt = [_ratio(r["terms"], r["bound"]["monomials"]) for r in rs]
        ra = [_ratio(r["alphas"], r["bound"]["alpha"]) for r in rs]
        rc = [_ratio(r["alphas"], r["bound"]["alpha_chain"]) for r in rs]
        r0 = [_ratio(r["alphas"], r["bound_k0"]["alpha"]) for r in rs]
        w("%s | %d | %.3f %.3f | %.3f %.3f | %.3f %.3f | %d, %s, %s, %s | %.3f" % (
            " ".join(map(str, key)), len(rs), min(rt), max(rt), min(ra), max(ra), min(rc), max(rc),
            max(r["alphas"] for r in rs), sorted({r["bound"]["alpha"] for r in rs}),
            sorted({r["bound"]["alpha_chain"] for r in rs}), sorted({r["bound"]["alpha_old_s07"] for r in rs}),
            max(r0)))
    sharp = sum(r["alphas"] == r["bound"]["alpha"] for r in num)
    w("")
    w("# alpha = |B| (bound attained): %d/%d entries" % (sharp, len(num)))
    text = "\n".join(L) + "\n"
    (HERE / "cost_bound.log").write_text(text)
    print("\n".join(L[-40:]))


def lattice_check(r):
    """t1mod lattice size recomputed from the bound formula at the measured k (code cap n - k)."""
    b = r["bound"]
    lengths = b["lengths"]
    hom = min(range(len(lengths)), key=lambda i: lengths[i])
    n, T, H = r["n"], r["T"], r["H"]
    d0 = n * n - 1 - (n * T) // 2
    return lattice_size(lengths, hom, d0 - n * r["t1"]["k"], n - r["t1"]["k"])


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    if sys.argv[1] in ("n4", "n5"):
        run(sys.argv[1], sys.argv[2])
    elif sys.argv[1] == "summary":
        summary()
    else:
        raise SystemExit(__doc__)
