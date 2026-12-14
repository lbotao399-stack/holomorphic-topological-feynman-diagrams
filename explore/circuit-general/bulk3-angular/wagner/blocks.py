"""Completed seven-vertex periods. All shifts are checked over the rationals."""

from collections import Counter, defaultdict
from functools import cache, lru_cache
from itertools import product, combinations
from pathlib import Path
import json
from flint import fmpq as Q, fmpq_mat as Matrix, nmod_mat as Mod

# Anchor-pair indices. The three other vertices carry charge lists a,b,c.
pairs = tuple(combinations(range(4), 2))


def check(test, detail):
    if not test:
        raise ArithmeticError(detail)


def perm(t, r):
    return tuple(t[i] for i in r)


@cache
def indices(rho):
    return tuple(pairs.index(tuple(sorted((rho[i], rho[j])))) for i, j in pairs)


def valid(a, b, c, d, h):
    """Strict pair and triple tests on the completed graph."""
    if not 0 <= h <= 7:
        return False
    if any(
        a[i] + b[i] + c[i] + sum(v for p, v in zip(pairs, d) if i in p) != 16
        for i in range(4)
    ):
        return False
    if any(sum(t) + r != 16 for t, r in ((a, h), (b, h), (c, 0))):
        return False
    if max(a + b + c + d) >= 8 or max(u + v + h for u, v in zip(a, b)) >= 16:
        return False
    return all(
        max(a[i] + a[j], b[i] + b[j], c[i] + c[j]) + w < 16
        for (i, j), w in zip(pairs, d)
    )


def signblock(a, b, c, d, h):
    if min(b) < 0:
        a, b = b, a
    neg = min(a) < 0
    n = tuple(i + j for i, j in zip(a, b))
    rho = tuple(sorted(range(4), key=lambda i: (a[i] >= 0, n[i], c[i])))
    a, b, n, c, d = (
        perm(v, r)
        for v, r in ((a, rho), (b, rho), (n, rho), (c, rho), (d, indices(rho)))
    )
    check(
        min(n) >= -2 and min(a[1:] + b[1:]) > 0 and (b[0] > 0 or b[0] == a[0] == -1),
        (a, b, n),
    )
    if (not neg or a[0] == b[0] == -1) and a > b:
        a, b = b, a
    return (neg, h, n, d), c, a


def keys(neg, h, n):
    # At n[0] = -2 the paired entries range from (-9,7) to (-1,-1).
    # The latter permits swapping both four-tuples for a canonical order.
    for a in product(
        *(
            (
                range(-9, 0)
                if neg and i == 0 and s == -2
                else range(max(-8 if neg and i == 0 else 0, s - 7), min(7, s) + 1)
            )
            for i, s in enumerate(n)
        )
    ):
        if sum(a) != 16 - h:
            continue
        b = tuple(s - i for s, i in zip(n, a))
        if neg and a[0] > 0 or (not neg or a[0] == b[0] == -1) and a > b:
            continue
        yield a, b


def adjust(d, k, l=-1):
    if k < 0:
        return d
    return d[:k] + (d[k] + l,) + d[k + 1 :]


def coeffs(a, b, h):
    """Divergence at X or Y after moving anchor j to infinity.
    The key k=-1 means unchanged h. Otherwise decrease h and d[k] by one.
    """
    for inv in (False, True):
        if inv:
            a, b = b, a
        for j in range(4):
            if b[j] == 7 or any(u == 7 and i != j for i, u in enumerate(a)):
                continue
            eq = Counter({(a, b, -1): a[j] - h})
            for i in range(4):
                if i == j or a[i] == 0:
                    continue
                p = list(a)
                r = list(b)
                p[i] += 1
                r[j] += 1
                eq[tuple(p), tuple(r), pairs.index(tuple(sorted((i, j))))] -= a[i]
                p[j] -= 1
                r[i] -= 1
                eq[tuple(p), tuple(r), -1] += a[i]
            if inv:
                eq = {(r, p, i): v for (p, r, i), v in eq.items()}
            yield {key: v for key, v in eq.items() if v}


def classify(neg, a, b, h):
    if not h or 0 in a + b:
        return 0
    if neg:
        if a[0] < 0 and min(a[1:] + b[1:]) > 0 and (b[0] > 0 or b[0] == a[0] == -1):
            return 1
        if min(a + b) > 0:
            return 0
    elif min(a + b) > 0:
        return 1
    return -1


def canon(neg, a, b):
    return min(a, b) if not neg or a[0] == b[0] == -1 else a


def limits(a, b, k):
    return tuple(
        (15 + (k == j)) - max(a[u] + a[v], b[u] + b[v])
        for j, (u, v) in enumerate(pairs)
    )


def fits(l, d):
    return all(a <= b for a, b in zip(d, l))


@cache
def rows(neg, h, n, boundary=False):
    """All equations at fixed anchor sums, before applying exterior cuts.
    Each threshold list tests start and every nonzero term in that row.
    """
    targets = {}
    result = []
    for a, b in keys(neg, h, n):
        if classify(neg, a, b, h) == 1:
            targets[a] = limits(a, b, -1)
        elif not boundary:
            continue
        inlim = limits(a, b, -1)
        for eq in coeffs(a, b, h):
            conn = Counter()
            out = []
            all_limits = [inlim]
            for (u, v, k), w in eq.items():
                kind = classify(neg, u, v, h - (k >= 0))
                if kind < 0:
                    break
                all_limits.append(limits(u, v, k))
                if not kind or k >= 0:
                    out.append((u, v, k, w))
                else:
                    conn[canon(neg, u, v)] += w
            else:
                conn = {k: x for k, x in conn.items() if x}
                if conn or boundary:
                    result.append((conn, tuple(out), tuple(map(min, zip(*all_limits)))))
    result.sort(key=lambda t: (len(t[0]), len(t[1])))
    return targets, result


def sparse_add(dst, key, v):
    val = dst.get(key, 0) + v
    if val:
        dst[key] = val
    elif key in dst:
        del dst[key]


class Elimination:
    """Sparse elimination with an exact certificate in the original rows."""

    def __init__(self, matrix, full):
        self.original = matrix
        pivots = {}
        for i, row in enumerate(matrix):
            x = dict(row)
            ops = []
            while x:
                p = min(x)
                if p not in pivots:
                    scale = Q(1) / x[p]
                    pivots[p] = (
                        i,
                        ops,
                        scale,
                        {k: w * scale for k, w in x.items() if k != p},
                    )
                    break
                y, _, factor, lower = pivots[p]
                w = x.pop(p)
                ops.append((y, w))
                for k, v in lower.items():
                    sparse_add(x, k, -w * v)
            if len(pivots) == full:
                break
        self.pivots = sorted(pivots.items())
        self.back = sorted(pivots.values(), key=lambda v: v[0], reverse=True)

    def solve(self, rhs):
        w = dict(rhs)
        comb = {}
        for p, (i, _, _, lower) in self.pivots:
            if p not in w:
                continue
            v = w.pop(p)
            comb[i] = v
            for k, u in lower.items():
                sparse_add(w, k, -v * u)
        for i, ops, scale, _ in self.back:
            if i not in comb:
                continue
            v = comb[i]
            comb[i] = v * scale
            for j, u in ops:
                sparse_add(comb, j, -comb[i] * u)
        check_linear(self.original, rhs, w, comb)
        return w, comb


@lru_cache(1200)
def factor(neg, h, n, d):
    T, r = rows(neg, h, n)
    targets = [k for k, v in T.items() if fits(v, d)]
    active = [(conn, out) for conn, out, l in r if fits(l, d)]
    solver = Elimination([u for u, _ in active], len(targets))
    return active, solver, len(targets) - len(solver.pivots)


def transmit(active, coeff):
    out = {}
    for i, w in coeff.items():
        for u, v, k, y in active[i][1]:
            sparse_add(out, (u, v, k), -y * w)
    return out


def check_linear(matrix, rhs, rest, comb):
    rem = dict(rhs)
    for k, w in rest.items():
        sparse_add(rem, k, -w)
    for j, w in comb.items():
        for k, y in matrix[j].items():
            sparse_add(rem, k, -y * w)
    check(not rem, "Rational identity failure")


class Flow:
    def __init__(self):
        self.levels = [defaultdict(lambda: defaultdict(dict)) for i in range(8)]
        self.final = Counter()
        self.stuck = Counter()
        self.log = []

    def add(self, z, w):
        if not w:
            return
        a, b, c, d, h = z
        if h == 0 or 0 in a + b:
            self.final[z] += w
            return
        key, tag, p = signblock(*z)
        sparse_add(self.levels[h][key][tag], p, w)

    def load(self, source):
        for z, w in source:
            check(valid(*z), z)
            self.add(z, w)

    def high(self):
        for h in range(7, 0, -1):
            lev = self.levels[h]
            if not lev:
                continue
            nn = 0
            fail = 0
            miss = 0
            for key, group in lev.items():
                neg, h, n, d = key
                rows, solver, defect = factor(neg, h, n, d)
                for c, rhs in group.items():
                    check(c == exterior(n, d), "Anchor charges")
                    rest, comb = solver.solve(rhs)
                    if rest:
                        fail += 1
                        miss += len(rest)
                    for a, w in rest.items():
                        b = tuple(s - u for s, u in zip(n, a))
                        self.stuck[a, b, c, d, h] += w
                    for (a, b, k), w in transmit(rows, comb).items():
                        self.add((a, b, c, adjust(d, k), h - (k >= 0)), w)
                    nn += 1
            self.log.append(
                dict(
                    h=h,
                    blocks=len(lev),
                    systems=nn,
                    residual_blocks=fail,
                    residual_terms=miss,
                )
            )
            check(h == 1 or not miss, ("Unsupported higher block", h, fail))
            lev.clear()


def exterior(n, d):
    return tuple(
        16 - i - sum(w for p, w in zip(pairs, d) if j in p) for j, i in enumerate(n)
    )


# The handoff between h=1 systems. These hints only order the pivots.
DB = {
    (bool(flag), tuple(n)): (stage, tuple(parent))
    for flag, n, stage, parent in json.loads(
        Path(__file__).with_name("order.json").read_text()
    )
}


def update(n, k, sgn):
    i, j = pairs[k]
    return tuple(t + sgn * int(x in (i, j)) for x, t in enumerate(n))


def admissible(n, d, neg, minimum=0):
    c = exterior(n, d)
    return (
        max(n) < 14
        and min(n) >= (minimum if neg else 1)
        and min(n[1:]) >= 1
        and max(d) < 8
        and all(c[i] + c[j] + w < 16 for (i, j), w in zip(pairs, d))
    )


def options(neg, n, d):
    def score(k):
        N = update(n, k, -1)
        return len(rows(neg, 2, N)[0])

    # A negative sum may be preserved but cannot be decreased.
    # In particular older blocks cannot use the new negative sectors.
    minimum = min(0, n[0])
    for k in sorted(
        (
            k
            for k in range(6)
            if admissible(update(n, k, -1), adjust(d, k, 1), neg, minimum)
        ),
        key=score,
    ):
        yield k


def order(neg, n):
    return (n[0], *sorted(n[1:])) if neg else tuple(sorted(n))


def phase(neg, n):
    if neg and n[0] == -2:
        return 10 if sorted(n[1:]) == [10, 11, 11] else 9
    if neg and n[0] == -1:
        return 8 if sorted(n[1:]) == [10, 10, 11] else 7
    return DB.get((neg, order(neg, n)), (-1, None))[0]


def field_solve(eqs, rhs):
    """Select a minor modulo a prime, solve over Q, check every coordinate."""
    keys = {j: i for i, j in enumerate(sorted(set().union(*(e for e, _ in eqs))))}
    if not set(rhs) <= keys.keys():
        return
    rows = len(keys)
    cols = len(eqs)
    M = Mod(rows, cols, 1000003)
    for j, (eq, _) in enumerate(eqs):
        for k, v in eq.items():
            M[keys[k], j] = v
    A, r = M.rref()
    piv = []
    j = 0
    for i in range(r):
        while not A[i, j]:
            j += 1
        piv.append(j)
        j += 1
    reduced = [eqs[j][0] for j in piv]
    if r == rows:
        ids = keys
    else:
        A = Mod(r, rows, 1000003)
        for i, eq in enumerate(reduced):
            for k, w in eq.items():
                A[i, keys[k]] = w
        R, rank = A.rref()
        pick = []
        j = 0
        for i in range(r):
            while not R[i, j]:
                j += 1
            pick.append(j)
            j += 1
        vs = list(keys)
        ids = {vs[j]: i for i, j in enumerate(pick)}
    L = Matrix(r, r)
    B = Matrix(r, 1)
    for j, eq in enumerate(reduced):
        for k, w in eq.items():
            if k in ids:
                L[ids[k], j] = w
    for k, w in rhs.items():
        if k in ids:
            B[ids[k], 0] = w
    sol = L.solve(B)
    comb = {p: sol[j, 0] for j, p in enumerate(piv) if sol[j, 0]}
    rem = dict(rhs)
    for j, w in comb.items():
        for k, y in eqs[j][0].items():
            sparse_add(rem, k, -y * w)
    if rem:
        return
    return comb


def condensed(neg, n, d, k, stage):
    """Auxiliary h=2 equations and h=1 daughters still active at this stage."""
    dn = update(n, k, -1)
    dd = adjust(d, k, 1)
    if not admissible(dn, dd, neg, min(0, n[0])):
        return
    _, aux = rows(neg, 2, dn, True)
    columns = set()
    base = []
    ds = [adjust(dd, i) for i in range(6)]
    phases = [phase(neg, update(dn, i, 1)) for i in range(6)]
    for conn, out, l in aux:
        if not fits(l, dd):
            continue
        entry = Counter({(-1, a): w for a, w in conn.items()})
        output = []
        for a, b, j, w in out:
            if j < 0:
                output.append((a, b, dd, 2, w))
            elif (
                0 in a + b
                or classify(neg, a, b, 1) == 0
                or phases[j] < stage
                and j != k
            ):
                output.append((a, b, ds[j], 1, w))
            else:
                entry[6 if j == k else j, canon(neg, a, b)] += w
        if entry:
            rhs = {t: v for t, v in entry.items() if v}
            columns.update(j for j, _ in rhs if j >= 0)
            base.append((rhs, output))
    if 6 not in columns:
        return
    systems = []
    for code in sorted(columns):
        j = k if code == 6 else code
        n1 = update(dn, j, 1)
        d1 = ds[j]
        targets, sr = rows(neg, 1, n1)
        for conn, out, l in sr:
            if not fits(l, d1):
                continue
            entry = {(code, a): w for a, w in conn.items()}
            output = [(u, v, adjust(d1, p), int(p < 0), w) for u, v, p, w in out]
            systems.append((entry, output))
    base.sort(key=lambda v: len(v[0]))
    systems += base
    return systems


def lift(key, rhs):
    neg, h, n, d = key
    stage, parent = DB.get((neg, n), (-1, None))
    if neg and n[0] < 0:
        stage = phase(neg, n)
    cand = list(options(neg, n, d))
    cand.sort(key=lambda k: order(neg, update(n, k, -1)) != parent)
    counts = []
    for k in cand:
        eqs = condensed(neg, n, d, k, stage)
        if not eqs:
            continue
        x = {(6, a): w for a, w in rhs.items()}
        comb = field_solve(eqs, x)
        counts.append((k, len(eqs)))
        if comb is not None:
            ans = {}
            for j, w in comb.items():
                for a, b, d0, h0, v in eqs[j][1]:
                    sparse_add(ans, (a, b, d0, h0), -v * w)
            return counts, ans
    return counts, None


def assign(neg, n):
    return phase(neg, n) + (10 if neg else 1)


class Full(Flow):
    def __init__(self):
        super().__init__()
        self.plan = Counter()

    def low(self):
        """Send the h=1 residuals to earlier stages and to strict boundaries."""
        pending = [defaultdict(dict) for _ in range(21)]

        def queue(a, b, c, d, h, w):
            check(valid(a, b, c, d, h), (a, b, c, d, h))
            if not h or 0 in a + b:
                sparse_add(self.final, (a, b, c, d, h), w)
                return
            key, tag, p = signblock(a, b, c, d, h)
            neg, hh, n, dd = key
            q = assign(neg, n)
            check(hh == 1 and q < stage, (hh, n, q, stage))
            sparse_add(pending[q][key], p, w)

        stage = 100
        for z, w in self.stuck.items():
            queue(*z, w)
        for stage in reversed(range(len(pending))):
            groups = pending[stage]
            if not groups:
                continue
            total = 0
            for key, rhs in groups.items():
                if not rhs:
                    continue
                neg, h, n, d = key
                c = exterior(n, d)
                A, S, _ = factor(neg, h, n, d)
                rem, comb = S.solve(rhs)
                for (u, v, k), w in transmit(A, comb).items():
                    queue(u, v, c, adjust(d, k), 1 - (k >= 0), w)
                if not rem:
                    continue
                total += 1
                counts, out = lift(key, rem)
                check(out is not None, ("No lift", key, counts))
                self.plan[len(counts)] += 1
                for (a, b, dd, g), w in out.items():
                    queue(a, b, c, dd, g, w)
            self.log.append(dict(stage=stage, blocks=len(groups), lifts=total))
            groups.clear()


def reduce(source, proof):
    F = Full()
    F.load(source)
    F.high()
    F.low()
    proof["reduction"] = F.log
    proof["lift_attempts"] = sorted(F.plan.items())
    targets = {z: w for z, w in F.final.items() if w}
    check(
        all(valid(*z) and (not z[-1] or 0 in z[0] + z[1]) for z in targets),
        "Nonterminal output",
    )
    return targets
