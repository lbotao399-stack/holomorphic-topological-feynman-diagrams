"""Four-spinor one-tail terms at determinant nine, q=18. See tail.md."""

from collections import Counter, defaultdict
from functools import cache, lru_cache
from importlib.util import module_from_spec, spec_from_file_location
from itertools import combinations, combinations_with_replacement, pairwise, product
from pathlib import Path

# Private copy for the 7x7 skew block, with modified endpoint decorations.
here = Path(__file__).resolve().parent
spec = spec_from_file_location("rect", here.parent / "eleven-scalar" / "check.py")
rect = module_from_spec(spec)
spec.loader.exec_module(rect)
P = rect.P


@lru_cache(20000)
def vert(a, c, N):
    return {
        b
        for ix in combinations(range(5), c)
        if (b := tuple(x + (j in ix) for j, x in enumerate(a)))[0] <= N
        and all(x >= y for x, y in pairwise(b))
    }


@lru_cache(30000)
def hor(a, c, N):
    return {
        (z,) + b
        for b in product(*(range(y, x + 1) for x, y in pairwise(a)))
        if a[0] <= (z := sum(a) + c - sum(b)) <= N
    }


@lru_cache(10000)
def transform(a, cols, strip, N):
    if strip:
        return {
            x for b in hor(a, strip[0], N) for x in transform(b, cols, strip[1:], N)
        }
    if cols:
        return {x for b in vert(a, cols[0], N) for x in transform(b, cols[1:], (), N)}
    return {a}


# Endpoints 0,1=even; 2=third even; 3=tail
def ep(k, i, j):
    if i <= j:
        if i == j and k % 2 == (i == 3):
            return (0, 0)
        return (16 * k + 4 * i + j, 1)
    return (16 * k + 4 * j + i, (-1) ** (k + 1))


def unpack(h):
    return (h // 16, h // 4 % 4, h % 4)


def typ(h):
    k, i, j = unpack(h)
    return (k, (i == 3) + (j == 3), (i == 2) + (j == 2))


labels = defaultdict(list)
for k in range(6):
    for i in range(4):
        for j in range(i, 4):
            h, z = ep(k, i, j)
            if z:
                labels[typ(h)].append(h)
odd = tuple((k + (i == 3) + (j == 3)) % 2 for k, i, j in map(unpack, range(96)))
rect.odd = odd


def nU(t):
    return 2 - t[1] - t[2]


def cost(t):
    return t[0] - nU(t)


marks = sorted(t for t in labels if t[0] >= 2 and cost(t) > 0)


@cache
def words(e, z, start=0):
    if not e:
        return ((),)
    return tuple(
        (t,) + tail
        for i, t in enumerate(marks[start:], start)
        if t[0] - 1 <= e and t[2] <= z
        for tail in words(e - t[0] + 1, z - t[2], i)
    )


@cache
def K():
    out = defaultdict(list)
    for rows in combinations(range(7), 5):
        J = tuple(i for i in range(7) if i not in rows)
        H = sum(rows) - 10
        for z0, z1 in combinations_with_replacement(range(10), 2):
            for z2 in range(z1, 10):
                z = (z2, z2, z1, z1, z0, z0, 0)
                a = tuple(z[i] + r - i + 2 for r, i in enumerate(rows))
                if a[0] > 9 or a[-1] < 0:
                    continue
                D = sum(z[i] for i in rows) - z2 - z1 - z0
                g = tuple(z[i] + 5 + r - i for r, i in enumerate(J))
                out[H, D].append((z, rows, a, g))
    return out


def allwords(C, e, budget):
    # K3 is an odd length-zero mark. D is the open doubleton degree minus
    # the 1-to-tail chain count. For D<0 the bound e_marks+2q_c<=6 applies.
    for k3 in (0, 1):
        if C < k3:
            continue
        for R in range(2):
            for s in range(4):
                b = budget - 4 * R - 2 * s
                e0 = e - 4 * R - 2 * s + k3
                for em in range(max(6, e0) + 1):
                    d = e0 - em
                    if d < 0 and em + 8 * R + 4 * s > 6:
                        continue
                    for W in words(em, C - k3):
                        dm = sum(map(cost, W))
                        if dm > b - (10 if d < 0 else 0):
                            continue
                        Z = C - k3 - sum(t[2] for t in W)
                        for w in range(min(5, Z // 2, b - dm) + 1):
                            for vv in range(
                                max(0, Z - 2 * w - 10), min(b - dm - w, Z - 2 * w) + 1
                            ):
                                y = Z - 2 * w - vv
                                H0 = b - 5 - dm - w - vv
                                U = (
                                    ((0, 1, 1),) * k3
                                    + ((1, 0, 1),) * y
                                    + ((1, 1, 1),) * vv
                                    + W
                                )
                                for c in range(
                                    max(0, (10 if d < 0 else 0) - H0),
                                    min(5, 10 - H0) + 1,
                                ):
                                    yield R, s, c, w, U, H0 + c, d


def limit(mark):
    # max first two row occupation including permutation symmetries
    k = mark[0]
    return min(2, k)


def cap2(M):
    s = 0
    for t, r in Counter(M).items():
        if t[0] == 1 and t[1] == 0:
            s += min(r, 2 * len(labels[t]))
        elif t[0] == 2 and t[1] == 1:
            s += r + min(r, len(labels[t]))
        else:
            s += limit(t) * r
    return s


@cache
def candidates(A0, C, e0, B0, minimum_width=0):
    out = []
    for k2 in (0, 1):
        A = A0 - k2
        B = B0 + k2
        e = e0 + k2
        budget = 5 + (20 + C - A - B) // 2 + e
        for R, s, c, w, M, H, D in allwords(C, e, budget):
            if minimum_width and (R or s):  # Spectator degree is already in e0.
                continue
            G = A + H - 5 - 2 * c - D
            L = sum(map(nU, M))
            if G < 0:
                continue
            mcap = cap2(M) + 2 * (R + s) + min(c, 2) + min(w, 2)
            for z, rows, a, g in K()[H, D]:
                if G < g[1] or G > g[0] + L or G < 0:
                    continue
                if minimum_width:
                    if (
                        a[0] + bool(c) + bool(w) + len(M) - M.count((0, 1, 1))
                        < minimum_width
                    ):
                        continue
                elif a[0] + a[1] + mcap < 18:
                    continue
                delta = 2 * G - sum(g) - L
                if k2 == 0 and delta > 0 or k2 == 1 and delta < 0:
                    continue
                if abs(delta) < g[0] - g[1] - L:
                    continue
                out.append((k2, R, s, c, w, M, H, D, z, rows, a, g, G))
    return out


@cache
def observers(pat, minimum_width=0):
    _k2, R, s, c, w, M, _H, _D, _z, _rows, a, g, G = pat
    y = M.count((1, 0, 1))
    vv = M.count((1, 1, 1))
    ct = Counter(t[0] for t in M if t[0] > 1)
    L = sum(map(nU, M))
    cap2y = (
        sum(min(j, 2) * t for j, t in ct.items()) + 2 * (R + s) + min(c, 2) + min(w, 2)
    )
    res = set()
    for y1 in range(max(0, y - 5, G - g[0] - L + y), min(5, y, G - g[1]) + 1):
        if minimum_width:
            if (
                a[0] + bool(c) + bool(w) + sum(ct.values()) + bool(y1) + (y > y1) + vv
                < minimum_width
            ):
                continue
        elif a[0] + a[1] + cap2y + min(y1, 2) + min(y - y1, 2) + vv < 18:
            continue
        cols = tuple(sorted((t[0] for t in M if t[0] > 1), reverse=True)) + tuple(
            j for j in (y1, y - y1) if j
        )
        for alpha in transform(a, cols, (vv,) if vv else (), 9):
            if minimum_width:
                if bool(c) + bool(w) + alpha[0] < minimum_width:
                    continue
            elif min(2, c) + min(2, w) + 2 * (R + s) + sum(alpha[:2]) < 18:
                continue
            passive = (2,) * s + (4,) * R + tuple(j for j in (c, w) if j)
            for lam in transform(alpha, passive, (), 9):
                if lam[0] < minimum_width if minimum_width else lam[1] != 9:
                    continue
                tau = tuple(9 - k for k in reversed(lam))
                for obs in transform(tau, passive, (), 9):
                    if all(i + j <= 9 for i, j in zip(obs, reversed(a))):
                        res.add(obs)
    return sorted(res)


@cache
def listheads(M, g, G):
    z = [
        combinations_with_replacement(labels[t], r)
        for t, r in sorted(Counter(M).items())
    ]
    forheads = []
    for parts in product(*z):
        labs = tuple(sorted(sum(parts, ())))
        b = G - sum(((h // 4) % 4 == 1) + (h % 4 == 1) for h in labs)
        if g[1] <= b <= g[0]:
            forheads.append((labs, b - g[1]))
    return forheads


def colour(w, j):
    for t, a in enumerate(w):
        h, b = divmod(a, 32)
        k, u, v = unpack(h)
        for slot, r in enumerate((u, v)):
            if r == 1 - j:
                g, y = ep(k, u if slot else j, j if slot else v)
                if y:
                    z, sg = rect.replace(w, t, g, b)
                    if sg:
                        yield z, y * sg


@lru_cache(5000)
def high(k2, M, g, G, mu, tau):
    y = tuple(i - j for i, j in zip(mu, tau))
    gaps = tuple(i - j for i, j in pairwise(tau))
    B = []
    for labs, b in listheads(M, g, G):
        E = tuple(i for i in range(len(labs) - 1) if labs[i] == labs[i + 1])
        lengths = tuple(h // 16 for h in labs)
        for m in rect.place(lengths, y):
            if any(m[i] + odd[labs[i]] > m[i + 1] for i in E):
                continue
            B.append((tuple(h * 32 + z for h, z in zip(labs, m)), b))
    H = []

    def eqs():
        for w, b in B:
            Q = next(rect.highcols([w], gaps))
            A = {(i, u, b): z for (i, u), z in Q.items()}
            for x, z in colour(w, k2):
                rect.add(A, (4, x, b), z)
            rect.add(A, (4, w, b + 2 * k2 - 1), g[0] - g[1] - b if k2 else b)
            yield A

    for j, V in rect.nullspace(eqs()):
        H.append((B[j], {B[i]: c for i, c in V.items()}))
    return H


def types(z, rows):
    J = tuple(i for i in range(7) if i not in rows)
    g = tuple(z[i] + 5 + r - i for r, i in enumerate(J))
    a = tuple(z[i] + r - i + 2 for r, i in enumerate(rows))
    mu = tuple(9 - x for x in reversed(a))
    return g, mu


def highpat(p, t):
    k2, _R, _s, _c, _w, M, _H, _D, _z, _rows, a, g, G = p
    mu = tuple(9 - x for x in reversed(a))
    return high(k2, M, g, G, mu, t)


def change(w, j, i, keep_k3=False):
    for t, m in enumerate(w):
        h, b = divmod(m, 32)
        if h // 16 == 0 and not keep_k3:
            continue
        if (b >> j) & 1:
            continue
        k, u, v = unpack(h)
        for a, slot in enumerate((u, v)):
            if slot != 3:
                continue
            g, z = ep(k + 1, u if a else 1 - i, 1 - i if a else v)
            if not z:
                continue
            z *= (-1) ** ((a and u != 3) + i + (b & ((1 << j) - 1)).bit_count())
            new, sg = rect.replace(w, t, g, b + (1 << j))
            if sg:
                yield new, z * sg


def moves(z, rows, dt=1):
    for r, i in enumerate(rows):
        if not (0 <= i + dt < 7) or i + dt in rows or z[i] != z[i + dt]:
            continue
        t = i - r - (dt < 0)
        It = rows[:r] + (i + dt,) + rows[r + 1 :]
        yield It, t, r


def apply(z, rows, V, keep_k3=False):
    g, mu = types(z, rows)
    a = g[0] - g[1]
    out = {}
    for J, t, r in moves(z, rows):
        sign = (-1) ** sum(i - y for y, i in enumerate(rows[: r + 1]))
        k = 4 - r
        U = [{} for i in range(k)] + [V]
        for j in reversed(range(k)):
            sc = -pow(mu[j] - mu[k] + k - j - 1, -1, P)
            for i in range(j + 1, k + 1):
                for (w, b), o in U[i].items():
                    for w1, q in rect.spatial(w, i, j):
                        rect.add(U[j], (w1, b), sc * q * o)
        for j, M in enumerate(U):
            for (w, b), d in M.items():
                for i in range(2):
                    q = 1 if t == 0 else ((a - b if i else -b) * pow(a, -1, P)) % P
                    if q:
                        for w1, s in change(w, j, i, keep_k3):
                            rect.add(out, (J, w1, b + i - t), sign * d * q * s)
    return out


def piv(a, L):
    while a:
        i = min(a)
        if i in L:
            rect.axpy(a, L[i], -a[i])
        else:
            L[i] = {x: t * pow(a[i], -1, P) % P for x, t in a.items()}
            return True
    return False


def groups(tag, minimum_width=0):
    X = defaultdict(set)
    for pat in candidates(*tag, minimum_width):
        k2, R, s, c, w, M, _H, _D, z, _rows, _a, _g, _G = pat
        for t in observers(pat, minimum_width):
            if not highpat(pat, t):
                continue
            typ0 = tuple(sorted((cost(v), v[2]) for v in M))
            X[k2, z, t, R, s, c, w, typ0].add(pat)
    return X


def check(family, b, j, A, C):
    # A weight before K2; C before K3. B is evaluated at q18 but
    # has generator degree one larger at the common order t.
    e0 = 2 + b - j if family == "A" else 2 - b - j
    # BW keeps K3 and supplies one external D of arbitrary jet order.
    keep_k3 = family == "BW"
    minimum_width = 8 if keep_k3 else 0
    if keep_k3:
        assert b == 0
        e0 -= 2
    tag = A, C, e0, 18 + j
    stat = Counter()
    for key, terms in groups(tag, minimum_width).items():
        k2, z, t, R, s, c, w, _typ0 = key
        rank = {}
        dim = 0
        for pat in terms:
            for _, v in highpat(pat, t):
                dim += 1

                out = apply(z, pat[9], v, keep_k3)
                by_row = defaultdict(dict)
                for (J, word, h), q in out.items():
                    by_row[J][word, h] = q
                composite = {}
                for J, f in by_row.items():
                    rect.axpy(composite, apply(z, J, f, keep_k3), 1)
                assert not composite
                piv(out, rank)
        stat.update({"dim": dim, "rank": len(rank), "blocks": 1})
        if dim > len(rank):
            assert family == "A" and (b, j, R, s, c, w, k2) == (1, 0, 0, 0, 1, 1, 0)
            assert t[3:] == (2, 0) and t[2] >= 3
            print("  residual", A, C, z[::2], t, dim - len(rank))
    return stat


def low():
    for family in ("A", "B"):
        for b in range(2 if family == "A" else 3):
            tags = set()
            if family == "A":
                for j in range(5 + b):
                    for A in range(19 - 2 * b + j):
                        tags.add((j, A, 18 - 2 * b + j - A))
            else:
                for v in range(9 - b):
                    u = v + 2 * b
                    for j in range(5 - b):
                        for j2 in range(j + 1):
                            tags.add((j, 18 - v + j2, 2 + u + j - j2))
            stat = Counter()
            for j, A, C in sorted(tags):
                stat.update(check(family, b, j, A, C))
            assert stat["dim"] - stat["rank"] == (92 if (family, b) == ("A", 1) else 0)
            print(family, b, len(tags), stat["blocks"], stat["dim"], stat["rank"])


def fiber():
    # No pure singleton and one momentum strip. s and R are constant
    # currents. Treat their degree as part of the marked excess.
    count = 0
    for b in range(23):
        for j in range(5 + b):
            for k in range(3):
                m = 18 - 2 * b + j - k
                if m < 0:
                    continue
                e = 2 + b + k - j
                for em in range(max(4, e) + 1):
                    d = e - em
                    for number in range(em + 1):
                        for tails in range(2 * number + 1):
                            zmin = max(0, 2 * number - tails - em)
                            for y in range(min(m, 10) + 1):
                                H = y + d + number - tails - 8 + b - j
                                if not 0 <= H <= 10:
                                    continue
                                G = 5 - b - k + number - tails - zmin - max(0, y - 5)
                                if G < 0:
                                    continue
                                for _, _, a, g in K()[H, d]:
                                    if G < g[1]:
                                        continue
                                    V = min(9, m - y, G - g[1])
                                    count += 1
                                    assert sum(a[:4]) + em + number + V + min(8, y) < 36
    print("four rows", count, "empty")


if __name__ == "__main__":
    low()
    fiber()
