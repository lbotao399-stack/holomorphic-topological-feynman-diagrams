"""Hamiltonian cohomology with one vector argument and scalar or covector output."""
from collections import Counter
from itertools import combinations, permutations
from math import comb
mod = 1009

def perms(h, r, b):
    for g in permutations(range(h)):
        for p in permutations(range(h, h + r)):
            a = g + p + tuple(range(h + r, h + r + 2 + b))
            yield (a, (-1) ** sum((i > j for i, j in combinations(a, 2))))

def graphs(h, r, b):
    """Vertices are h Hamiltonians, r vertical ghosts, vector momentum, polarization, and b output tests."""
    n = h + r + 1
    names = tuple(combinations(range(n), 2))
    minimum = [3] * h + [1] * r + [0]
    d = 15 + b + 2 * h
    na = (d + 1 + b) // 2
    actions = list(perms(h, r, b))

    def valid(part):
        return all((part.count(i) >= minimum[i] for i in range(n)))

    def canonical(part):
        for m, s in actions:
            q, t = remap(part, m)
            if q < part or (q == part and s * t < 0):
                return False
        return True

    def gen(k, rem, ar, edges):
        if k == len(names):
            if rem == 0 and valid(ar):
                e = tuple(sorted(edges))
                if canonical(e):
                    yield e
            return
        i, j = names[k]
        for m in range(rem + 1):
            if j == n - 1 and ar.count(i) + m < minimum[i]:
                continue
            yield from gen(k + 1, rem - m, ar + [i, j] * m, edges + [(i, j)] * m)
    for i in range(n):
        if b:
            for j in range(n):
                yield from gen(0, na - 2, [i, j], [(i, n), (j, n + 1)])
        else:
            yield from gen(0, na - 1, [i], [(i, n)])
    if b:
        yield from gen(0, na - 1, [], [(n, n + 1)])

def remap(edges, matrix):
    out = []
    s = 1
    for i, j in edges:
        x = matrix[i]
        y = matrix[j]
        if x > y:
            s = -s
            out.append((y, x))
        else:
            out.append((x, y))
    return (tuple(sorted(out)), s)

def project(h, r, b):
    """Normalize the order of the odd ghost arguments with signs."""
    actions = list(perms(h, r, b))
    cache = {}

    def f(g):
        if g not in cache:
            orb = {}
            for m, s in actions:
                v, t = remap(g, m)
                if orb.get(v, s * t) != s * t:
                    cache[g] = (None, 0)
                    return cache[g]
                orb[v] = s * t
            canonical = min(orb)
            for v, s in orb.items():
                cache[v] = (canonical, s * orb[canonical])
        return cache[g]
    return f

def diff(g, h, r, b, pr):
    """Insert a new Hamiltonian at label zero. polar=1 acts on the vector polarization."""
    n = 1 + h + r
    result = Counter()
    for j in range(n):
        for polar in range(2 if j == n - 1 else 1):
            initial = [(0, n + 1 if polar else j + 1)]
            sign = 2 if j >= h else 1
            choices = Counter()
            for i, k in g:
                i, k = (i + 1, k + 1)
                if polar and k == n + 1:
                    k = 0
                if polar and i == n + 1:
                    i = 0
                if i == j + 1:
                    choices[k] += 1
                elif k == j + 1:
                    choices[i] += 1
                    sign = -sign
                elif k > i:
                    initial.append((i, k))
                else:
                    initial.append((k, i))
                    sign = -sign

            def split(parts, rest, s, d_new, d_j):
                if not rest:
                    if d_j < [3, 1, 0][int(j >= h) + int(j >= h + r)] or d_new < 3:
                        return
                    canonical, c = pr(tuple(sorted(parts)))
                    if c:
                        result[canonical] += c * s
                    return
                x, m = rest[0]
                for l in range(m + 1 if x > 0 else 1):
                    k = m - l
                    edge = (min(x, j + 1), max(x, j + 1))
                    f = -1 if x < j + 1 and k % 2 else 1
                    updated = parts + [(0, x)] * l + [edge] * k
                    split(updated, rest[1:], s * f * comb(m, l), d_new + l, d_j + k)
            split(initial, list(choices.items()), sign, 1 + polar, 1 - polar)
    return result

def pf(labels):
    if not labels:
        yield ([], 1)
        return
    for j in range(1, len(labels)):
        for e, s in pf(labels[1:j] + labels[j + 1:]):
            yield ([(labels[0], labels[j])] + e, s * (-1) ** (j + 1))

def pf_rel(h, r, b, pr):
    """Multiply the Pfaffian by every allowed momentum monomial before alternating."""
    n = 1 + h + r
    target = (15 + b + 2 * h + 1 + b) // 2 - 3
    edges = list(combinations(range(n), 2))
    terms = list(pf(list(range(6))))

    def extend(g, k, left):
        if k == len(edges):
            if left == 0 and all((sum((i in e for e in g)) >= 2 for i in range(h))):
                col = Counter()
                for pair, s in terms:
                    w, z = pr(tuple(sorted(g + pair)))
                    if z:
                        col[w] += s * z
                yield col
            return
        a, i = edges[k]
        for t in range(left + 1):
            if a < h and i == n - 1 and (sum((a in e for e in g)) + t < 2):
                continue
            yield from extend(g + [edges[k]] * t, k + 1, left - t)
    yield from extend([], 0, target)

def rank(h, r, b):
    """Eliminate the target relations first, then count additional differential pivots."""
    base = {}
    ids = {}

    def add(c):
        d = {ids.setdefault(k, len(ids)): v % mod for k, v in c.items() if v % mod}
        while d:
            i = min(d)
            v = d[i]
            if i not in base:
                f = pow(v, -1, mod)
                base[i] = {j: v * f % mod for j, v in d.items()}
                return 1
            for j, e in base[i].items():
                u = (d.get(j, 0) - v * e) % mod
                if u:
                    d[j] = u
                elif j in d:
                    del d[j]
        return 0
    pr = project(h + 1, r, b)
    if h + r + b == 3:
        for c in pf_rel(h + 1, r, b, pr):
            add(c)
    a = n = 0
    for g in graphs(h, r, b):
        a += add(diff(g, h, r, b, pr))
        n += 1
    return (n, a, len(base) - a)
if __name__ == '__main__':
    for b in [1, 0]:
        for r in range(4 - b):
            incoming = 0
            for h in range(4 - b - r):
                n, a, p = rank(h, r, b)
                assert n == incoming + a
                print(b, h, r, n, incoming, a, p)
                incoming = a
