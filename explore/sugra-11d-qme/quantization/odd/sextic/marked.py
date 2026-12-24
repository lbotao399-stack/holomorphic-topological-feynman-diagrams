"""One labelled closed two-form. Highest components and the quadratic action."""

from collections import Counter
from functools import cache, lru_cache
from itertools import combinations

from active import horizontal
from algebra import P, add, channels, indices, put, qs, reduceq
from flint import nmod_mat


def unit(v):
    for i in indices:
        if not i or v[i - 1] > v[i]:
            yield add(v, i)


@cache
def product(v, m):
    if m < 1:
        return {}
    g = Counter(x for u in horizontal(v, m) for x in unit(u))
    g.subtract(Counter(horizontal(v, m + 1)))
    assert not -g
    return +g


def step(w, i, f, pre):
    # Append one derivative direction. A three-letter prefix is the quadratic.
    b = {i: f}
    for j in range(i - 1, -1, -1):
        z = Counter()
        c = -pow(w[j] - w[i] + i - j - 1, -1, P) % P
        for k, t in b.items():
            for m, l in t.items():
                for s, a in enumerate(m):
                    dual = pre == 3 and s == 0
                    if not dual and a == j:
                        z[m[:s] + (k,) + m[s + 1 :]] += c * l
                    elif dual and a == k:
                        z[m[:s] + (j,) + m[s + 1 :]] -= c * l
        if z:
            b[j] = {x: y % P for x, y in z.items() if y % P}
    return {x + (j,): y for j, g in b.items() for x, y in g.items()}


def append(v, w, i, raw=None):
    # Append m symmetric momentum letters and a potential, then remove the total symmetrization.
    t = add(w, i, -1)
    m = tuple(x - y for x, y in zip(t, v))
    if raw is None:
        g = {tuple(a for a, k in enumerate(m) for _ in range(k)): 1}
        f = step(t, i, g, 0)
        pre = 0
    else:
        g = {qs[j]: x for j, x in raw.items()}
        pre = 3
        a = v
        for k in reversed(indices):
            for _ in range(m[k]):
                g = step(a, k, g, pre)
                tmp = Counter()
                for word, c in g.items():
                    for h, d in reduceq(*word[:3]):
                        tmp[qs[h] + tuple(sorted(word[3:]))] += c * d
                g = {x: y % P for x, y in tmp.items() if y % P}
                a = add(a, k)
        f = step(t, i, g, pre)
    z = Counter()
    for m, l in f.items():
        for k, y in reduceq(*m[:3]) if pre else [(None, 1)]:
            r = m[pre:]

            def key(x, leading=k):
                return (leading, x) if pre else x

            z[key((*sorted(r[:-1]), r[-1]))] += len(r) * l * y
            for a, j in enumerate(r):
                z[key((*sorted(r[:a] + r[a + 1 :]), j))] -= l * y
    return {p: t % P for p, t in z.items() if t % P}


@cache
def forms(v, w):
    b = {}
    out = []
    for i in indices:
        t = add(w, i, -1)
        if i < 4 and t[i] < t[i + 1]:
            continue
        if min(x - y for x, y in zip(t, v)) < 0 or any(x < y for x, y in zip(v, t[1:])):
            continue
        z = append(v, w, i)
        if put(Counter(z), b):
            out.append((i, z))
    assert len(out) == product(v, sum(w) - sum(v) - 1).get(w, 0), (v, w)
    return out


def action(z):
    # Unordered momentum pairs give the Hessian. The mixed term picks one momentum and the polarization.
    out = Counter()
    for fp, wt0 in z.items():
        *m, r = fp
        for a, b in combinations(range(len(m)), 2):
            l = [x for j, x in enumerate(m) if j != a and j != b]
            for s in indices:
                for k, t in reduceq(s, m[a], m[b]):
                    out[k, (*sorted((*l, s)), r)] += t * wt0
        for a, b in enumerate(m):
            l = m[:a] + m[a + 1 :]
            for s in indices:
                for k, t in reduceq(s, b, r):
                    out[k, (*l, s)] += t * wt0
    return {k: x % P for k, x in out.items() if x % P}


@lru_cache(128)
def basis(V, w):
    # Form matrix of channels, solve for active bracket.
    basis = {}
    for u, zz in channels(V).items():
        for b, (j, _) in enumerate(forms(u, w)):
            for a, (_, q) in enumerate(zz):
                z = append(u, w, j, q)
                x = {(u, a, b): 1}
                while z:
                    k = min(z)
                    if k in basis:
                        t = z[k]
                        for h, y in zip((z, x), basis[k]):
                            for i, val in y.items():
                                v = (h.get(i, 0) - val * t) % P
                                if v:
                                    h[i] = v
                                else:
                                    h.pop(i, None)
                    else:
                        t = pow(z[k], -1, P)
                        basis[k] = tuple(
                            {s: c * t % P for s, c in h.items()} for h in (z, x)
                        )
                        break
                assert z, (V, u, w, a, b)
    return basis


def convert(z, basis):
    y = {}
    while z:
        k = min(z)
        assert k in basis, k
        t = z[k]
        for h, x in zip((z, y), basis[k]):
            for i, c in x.items():
                f = (h.get(i, 0) - c * t) % P
                if f:
                    h[i] = f
                else:
                    h.pop(i, None)
    return {k: c for k, c in y.items() if c}


@cache
def project(V, w):
    aa = forms(V, w)
    if not aa:
        return []
    table = basis(V, w)
    return [
        (c, *key, val)
        for c, (_, z) in enumerate(aa)
        for key, val in convert(action(z), table).items()
    ]


def embed(g, v, path):
    # Append X to an existing form factor, keeping the original highest component.
    f = g
    pre = len(next(iter(f)))
    for i, d in zip(path, (-1, 1, 1)):
        b = {i: f}
        x = v
        for j in range(i - d, -1 if d > 0 else 5, -d):
            z = Counter()
            c = -d * pow(d * (x[j] - x[i] + i - j) - 1, -1, P) % P
            for k, t in b.items():
                u, h = (k, j) if d > 0 else (j, k)
                for m, l in t.items():
                    for a, y in enumerate(m):
                        if a == pre:
                            if y == u:
                                z[m[:a] + (h,) + m[a + 1 :]] -= c * l
                        elif y == h:
                            z[m[:a] + (u,) + m[a + 1 :]] += c * l
            if z:
                b[j] = {x: y % P for x, y in z.items() if y % P}
        f = {p + (j,): t for j, z in b.items() for p, t in z.items()}
        v = add(v, i, d)
    out = Counter()
    for m, l in f.items():
        for k, y in reduceq(*m[pre:]):
            out[k, (*sorted(m[: pre - 1]), m[pre - 1])] += y * l
    return {k: y % P for k, y in out.items() if y % P}


def offsets(B, w):
    z = {}
    n = 0
    for v, m in B.items():
        for b in range(len(forms(v, w))):
            z[v, b] = n
            n += m
    return z, n


def make(w, old, new, maps):
    S, n = offsets(old, w)
    T, m = offsets(new, w)
    D = [[0] * n for _ in range(m)]
    for v in old:
        if (v, 0) not in S:
            continue
        for c, u, a, b, x in project(v, w):
            A = maps.get((v, u, a))
            if not A:
                continue
            r = T[u, b]
            t = S[v, c]
            for i, row in enumerate(A, r):
                for l, y in enumerate(row, t):
                    if y:
                        D[i][l] = (D[i][l] + x * y) % P
    return nmod_mat(D, P) if m and n else nmod_mat(m, n, P)


@cache
def interchange(v, u, w, c, j):
    path = channels(u)[w][j][0]
    z = embed(forms(v, u)[c][1], u, path)
    return convert(z, basis(v, w))
