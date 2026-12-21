"""Exact ABJ(M) symbol check by adjacent exchanges and independent index loops.

X, Y, x, y denote Y^1, bar Y_2, d/dY^1, d/d(bar Y_2).
q2 is twice the transposition sum, q3 is three times the three-cycle sum,
and U removes one contracted pair and multiplies by p1.
"""

from collections import Counter
from itertools import combinations, permutations, product

from sympy import expand, symbols

N1, N2, n, q2, q3, U = symbols("N1 N2 n q2 q3 U")


def side(x):
    return int(x in "Xy")


def canonical(s):
    return tuple(
        sorted(min(t[i:] + t[:i] for i, x in enumerate(t) if side(x)) for t in s)
    )


def words(k):
    if k == 0:
        return [()]
    if k == 1:
        return [(1,)]
    if k == 2:
        return [(2,), (1, 1)]
    if k == 3:
        return [(3,)]
    raise ValueError


def symbols_all(k):
    S = set()
    for shape in words(k):
        for occ in combinations(range(2 * k), k):
            m = "".join(("YX" if i in occ else "xy")[1 - i % 2] for i in range(2 * k))
            i = 0
            ts = []
            for r in shape:
                ts.append(m[i : i + 2 * r])
                i += 2 * r
            S.add(canonical(ts))
    return sorted(S)


def cross(s, i, j):
    # derivative in the rest hits the field in the indicated pair
    t = s[i]
    m = j if t[j].isupper() else (j + 1) % len(t)
    assert t[m].isupper()
    for k, w in enumerate(s):
        for l, z in enumerate(w):
            if z != t[m].lower() or k == i and l in (j, (j + 1) % len(t)):
                continue
            rest = [s[r] for r in range(len(s)) if r != i and r != k]
            if k == i:
                a, b = sorted((m, l))
                factors = [(t[a + 1 : b], t[a]), (t[b + 1 :] + t[:a], t[b])]
            else:
                factors = [(t[m + 1 :] + t[:m] + w[l + 1 :] + w[:l], t[m])]
            coeff = 1
            for part, y in factors:
                if part:
                    rest.append(part)
                else:
                    coeff *= N2 if side(y) else N1
            yield canonical(rest), coeff


hat = {
    ("Xx",): n,
    ("Xx", "Xx"): n * (n - 1),
    ("XxXx",): q2,
    ("XxXxXx",): q3,
    ("XY", "yx"): U,
}


def neighbors(s):
    for i, t in enumerate(s):
        for j, x in enumerate(t):
            h = (j + 1) % len(t)
            if x.isupper() == t[h].isupper():
                continue
            u = list(t)
            u[j], u[h] = (
                u[j].translate(str.maketrans("XxyY", "yYXx")),
                u[h].translate(str.maketrans("XxyY", "yYXx")),
            )
            v = list(s)
            v[i] = "".join(u)

            def cr(s, i=i, j=j):
                return sum(hat[w] * c for w, c in cross(s, i, j))

            yield canonical(v), cr(v) - cr(s)


def solve():
    for k in [1, 2, 3]:
        ts = symbols_all(k)
        print("derivative order", k, "symbols", len(ts))
        for _ in range(len(ts)):
            for s in ts:
                for t, z in neighbors(s):
                    if s in hat and t in hat:
                        assert expand(hat[s] - hat[t] - z) == 0, (
                            s,
                            t,
                            hat[s],
                            hat[t],
                            z,
                        )
                    elif t in hat:
                        hat[s] = expand(hat[t] + z)
                    elif s in hat:
                        hat[t] = expand(hat[s] - z)
        assert all(s in hat for s in ts)
        for s in ts:
            print(s, hat[s])


def parts(n, maxp=None):
    if n == 0:
        yield ()
        return
    for m in range(min(n, maxp or n), 0, -1):
        for r in parts(n - m, m):
            yield (m,) + r


def action(sym, mu):
    """Contract a derivative and an insertion field, then trace the surviving slots."""
    rows = sym + tuple("XY" * m for m in mu)
    slots = "".join(rows)
    nxt = []
    ns = sum(map(len, sym))
    for row in rows:
        ix = len(nxt)
        nxt.extend(ix + (j + 1) % len(row) for j in range(len(row)))
    d = [i for t in "xy" for i, x in enumerate(slots[:ns]) if x == t]
    options = [
        permutations(
            [i + ns for i, x in enumerate(slots[ns:]) if x == t],
            slots[:ns].count(t.lower()),
        )
        for t in "XY"
    ]
    counts = Counter()
    for xs, ys in product(*options):
        r = list(range(len(slots)))
        for j, k in zip(d, xs + ys):
            for a, b in [(j, nxt[k]), (k, nxt[j])]:
                assert side(slots[a]) == side(slots[b])
                s, t = r[a], r[b]
                r = [s if v == t else v for v in r]
        crossed = set(d) | set(xs + ys)
        kept = [j for j in range(len(slots)) if j not in crossed]
        follow = {r[j]: r[nxt[j]] for j in kept}
        assert len(follow) == len(kept)
        fixed = set(r) - set(follow)
        X = sum(side(slots[k]) for k in fixed)
        Y = len(fixed) - X
        traces = []
        while follow:
            h = next(iter(follow))
            l = 0
            while h in follow:
                h = follow.pop(h)
                l += 1
            assert not l % 2
            traces.append(l // 2)
        counts[tuple(sorted(traces, reverse=True)), X, Y] += 1
    out = Counter()
    for (k, x, y), c in counts.items():
        out[k] += c * N1**x * N2**y
    return out


def test():
    solve()
    allsym = [s for k in [1, 2, 3] for s in symbols_all(k)]
    print("symbols", len(allsym))
    totals = 0
    for L in range(1, 8):
        for mu in parts(L):
            A = {s: action(s, mu) for s in allsym}
            for s, row in A.items():
                for nu in parts(L):
                    val = hat[s].subs(
                        {
                            n: L,
                            q2: A["XxXx",][nu],
                            q3: A["XxXxXx",][nu],
                            U: A["XY", "yx"][nu],
                        }
                    )
                    if mu != nu:
                        val -= hat[s].subs({n: L, q2: 0, q3: 0, U: 0})
                    assert expand(row[nu] - val) == 0, (s, mu, nu, row[nu], val)
                    totals += 1
        print("dimension", L, "cumulative matrix entries", totals, flush=True)


if __name__ == "__main__":
    test()
