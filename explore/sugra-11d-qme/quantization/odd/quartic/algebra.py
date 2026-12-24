"""Construct the quadratic quotient and verify its multiplication over Q."""

import json
import sys
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, combinations_with_replacement
from pathlib import Path

from flint import fmpq, fmpq_mat

P = 1009
EXACT = __name__ == "__main__" and "--rational" in sys.argv
EXTERIOR = __name__ == "__main__" and "--exterior" in sys.argv


def scalar(x):
    return x if EXACT else x % P


def inverse(x):
    return fmpq(1) / x if EXACT else pow(x, -1, P)


indices = tuple(range(5))
zero = (0,) * 5


def add(w, i, t=1):
    return w[:i] + (w[i] + t,) + w[i + 1 :]


def weight(*w):
    return tuple(map(sum, zip(*w)))


def sign(x):
    return (-1) ** sum(a > b for i, b in enumerate(x) for a in x[:i])


def reflect(w):
    z = tuple(v - i for i, v in enumerate(w))
    if len(set(z)) < 5:
        return None, 0
    return tuple(x + i for i, x in enumerate(sorted(z, reverse=True))), sign(z)


def qbasis(n):
    for i in indices:
        for p in combinations_with_replacement(indices, n):
            if i or p[0]:
                yield (i,) + p


def wt(q):
    a = add(zero, q[0], -1)
    for i in q[1:]:
        a = add(a, i)
    return a


qs = list(qbasis(2))
qt = {q: i for i, q in enumerate(qs)}
qwt = [wt(q) for q in qs]
cs = list(qbasis(3))


def tensor(w, ms):
    z = Counter()
    for m, n in ms.items():
        nu, sg = reflect(weight(w, m))
        if sg:
            z[nu] += sg * n
    assert not -z
    return +z


Q = Counter(qwt)
K2 = Counter(weight(x, y) for x, y in combinations(qwt, 2))
if not EXTERIOR:
    K2.subtract(Counter(wt(q) for q in cs))
assert not -K2


@cache
def reduceq(i, j, k):
    if not i and not j * k:
        return tuple((qt[r, min(r, j + k), max(r, j + k)], -1) for r in range(1, 5))
    return ((qt[i, min(j, k), max(j, k)], 1),)


def wedge(z, left, right, c):
    for i, u in left:
        for j, v in right:
            if i < j:
                z[i * 70 + j] += u * v * c
            if i > j:
                z[j * 70 + i] -= u * v * c


def remainder(z, basis):
    for i, x in basis.items():
        c = scalar(z.get(i, 0))
        if c:
            for k, v in x.items():
                z[k] -= c * v
    return {k: scalar(v) for k, v in z.items() if scalar(v)}


def put(z, basis):
    z = remainder(z, basis)
    if not z:
        return False
    k = min(z)
    c = inverse(z[k])
    basis[k] = {j: scalar(a * c) for j, a in z.items()}
    return True


def relations():
    rel = defaultdict(dict)
    for q in cs:
        i, *m = q
        z = Counter()
        for k, a in enumerate(m):
            b, c = m[:k] + m[k + 1 :]
            for s in indices:
                wedge(z, reduceq(s, b, c), reduceq(i, s, a), 1)
        assert put(z, rel[wt(q)])
    return rel


rel = {} if EXTERIOR else relations()


def lower(z, j, k, f, c):
    for x, b in f.items():
        for s, i in enumerate(x):
            if s % 3 == 0:
                if i == j:
                    z[x[:s] + (k,) + x[s + 1 :]] -= b * c
            elif i == k:
                z[x[:s] + (j,) + x[s + 1 :]] += b * c


def extend(w, i, d, f):
    # Project the first (unrecorded) factor back to highest.
    b = {i: f}
    for j in range(i - d, -1 if d == 1 else 5, -d):
        z = Counter()
        den = d * (w[j] - w[i] + i - j) - 1
        c = scalar(-d * inverse(den))
        for k, t in b.items():
            lower(z, k if d > 0 else j, j if d > 0 else k, t, c)
        if z:
            b[j] = {x: scalar(y) for x, y in z.items() if scalar(y)}
    return {x + (j,): a for j, z in b.items() for x, a in z.items()}


def paths(w):
    for i in indices:
        if i < 4 and w[i] == w[i + 1]:
            continue
        a = add(w, i, -1)
        for j in indices:
            if j and a[j] == a[j - 1]:
                continue
            b = add(a, j)
            for k in indices:
                if k and b[k] == b[k - 1]:
                    continue
                yield add(b, k), (i, j, k)


def three(w, path, f):
    for i, d in zip(path, (-1, 1, 1)):
        f = extend(w, i, d, f)
        w = add(w, i, d)
    return f


def one(f):
    z = Counter()
    for x, v in f.items():
        for i, t in reduceq(*x):
            z[i] += v * t
    return {k: scalar(v) for k, v in z.items() if scalar(v)}


@cache
def channels(w):
    result = defaultdict(list)
    bases = defaultdict(dict)
    for m, path in paths(w):
        z = one(three(w, path, {(): 1}))
        if put(Counter(z), bases[m]):
            result[m].append((path, z))
    a = {m: len(x) for m, x in result.items()}
    assert tensor(w, Q) == a, (w, tensor(w, Q), a)
    return dict(result)


def fuse(nu, s, q, rel0):
    f = three(nu, s, {qs[i]: c for i, c in q.items()})
    z = Counter()
    for x, v in f.items():
        wedge(z, reduceq(*x[:3]), reduceq(*x[3:]), v)
    return remainder(z, rel0)


def kernel_cols(zs, goal):
    p = {}
    base = []
    for i, z in enumerate(zs):
        a = {i: 1}
        while z:
            k = min(z)
            if k not in p:
                c = inverse(z[k])
                p[k] = (
                    {j: scalar(v * c) for j, v in z.items()},
                    {j: scalar(v * c) for j, v in a.items()},
                )
                break
            b, e = p[k]
            t = z[k]
            for h, v in ((z, b), (a, e)):
                for j, val in v.items():
                    r = scalar(h.get(j, 0) - val * t)
                    if r:
                        h[j] = r
                    else:
                        h.pop(j, None)
        if not z:
            base.append(a)
    assert len(p) == goal, (len(zs), len(p), goal)
    return base


def multiple(w, targets):
    out = defaultdict(list)
    for v, ch in channels(w).items():
        for m, ch2 in channels(v).items():
            if m not in targets:
                continue
            rel0 = rel.get(tuple(x - y for x, y in zip(m, w)), {})
            for i, (_, q) in enumerate(ch):
                for j, (s, _) in enumerate(ch2):
                    out[m].append(((v, i, j), fuse(v, s, q, rel0)))
    expected = tensor(w, K2)
    for m, lst in out.items():
        cols, zs = zip(*lst)
        ker = kernel_cols(zs, expected[m])
        if ker:
            yield m, cols, ker


def leftnull(n, rows):
    # Solve an accumulated sparse system.
    base = {}
    for a in rows:
        while a:
            i = min(a)
            if i in base:
                c = a[i]
                for j, b in base[i].items():
                    t = (a.get(j, 0) - b * c) % P
                    if t:
                        a[j] = t
                    else:
                        a.pop(j, None)
            else:
                inv = pow(a[i], -1, P)
                base[i] = {j: b * inv % P for j, b in a.items()}
                break
        if len(base) == n:
            return []
    sols = []
    for i in range(n):
        if i in base:
            continue
        sol = [0] * n
        sol[i] = 1
        for j, b in sorted(base.items(), reverse=True):
            sol[j] = -sum(c * sol[k] for k, c in b.items()) % P
        sols.append(sol)
    return sols


def mod(v):
    return int(v.numerator) % P * pow(int(v.denominator) % P, -1, P) % P


def rational(n, rows):
    # Select independent rows modulo P and solve using the exact pivot rows.
    if not rows:
        return [[int(i == j) for i in range(n)] for j in range(n)]
    base = {}
    keep = []
    for ix, row in enumerate(rows):
        a = {i: mod(v) for i, v in row.items() if mod(v)}
        while a:
            i = min(a)
            if i in base:
                c = a[i]
                for j, b in base[i].items():
                    t = (a.get(j, 0) - b * c) % P
                    if t:
                        a[j] = t
                    else:
                        a.pop(j, None)
            else:
                c = pow(a[i], -1, P)
                base[i] = {j: b * c % P for j, b in a.items()}
                keep.append(ix)
                break
        if len(base) == n:
            return []
    piv = list(base)
    free = [i for i in range(n) if i not in base]
    a = fmpq_mat([[rows[j].get(i, 0) for i in piv] for j in keep])
    b = fmpq_mat([[-rows[j].get(i, 0) for i in free] for j in keep])
    x = a.solve(b, algorithm="dixon")
    z = [[fmpq(0)] * n for j in free]
    for j, v in enumerate(free):
        z[j][v] = fmpq(1)
        for i, u in enumerate(piv):
            z[j][u] = x[i, j]
    for row in rows:
        for sol in z:
            assert not sum(sol[k] * t for k, t in row.items())
    return z


def build(h, old, now, maps, targets=None, width=12):
    first = defaultdict(dict)
    count = Counter()
    for v, n in now.items():
        for m, ch in channels(v).items():
            if m[0] > width - h or (targets is not None and m not in targets):
                continue
            for j in range(len(ch)):
                first[m][v, j] = count[m]
                count[m] += n
    out = defaultdict(list)
    for w, b in old.items():
        for m, cols, kernel in multiple(w, count):
            use = []
            for v, i, j in cols:
                if v not in now:
                    use.append(None)
                else:
                    use.append((first[m][v, j], maps[w, v, i]))
            for row in kernel:
                block = [Counter() for _ in range(b)]
                for k, a in row.items():
                    if use[k] is None:
                        continue
                    start, mat = use[k]
                    for i, r in enumerate(mat):
                        for j, t in enumerate(r):
                            if t:
                                block[j][start + i] += a * t
                for z in block:
                    if z:
                        out[m].append({i: scalar(r) for i, r in z.items() if scalar(r)})
    B = {}
    mats = {}
    for m, n in count.items():
        U = (rational if EXACT else leftnull)(n, out[m])
        if not U:
            continue
        B[m] = len(U)
        for (v, k), i in first[m].items():
            mats[v, m, k] = [row[i : i + now[v]] for row in U]
    return B, mats


def passive(name):
    out = Counter()
    for s in Path(name).read_text().splitlines():
        p = s.split()
        if p and p[0].isdigit() and len(p) == 7:
            out[tuple(9 - int(i) for i in p[1:6][::-1])] = int(p[-1])
    return out


def data():
    low = passive("passive.log")
    high = passive("fifth.log")
    forms = {}
    euler = {}
    for x in Path("full.log").read_text().splitlines():
        e, *a = map(int, x.split())
        w = tuple(a[:5])
        forms[w] = a[5]
        v = sum((-1) ** (e - i) * c for i, c in enumerate(a[6:], 1))
        if e >= 6:
            v += (-1) ** e * high[w]
        euler[w] = v
    return low, forms, euler


def run():
    low, forms, euler = data()
    one = (2, 0, 0, 0, -1)
    cur = {one: 1}
    old = {zero: 1}
    maps = {(zero, one, 0): [[1]]}
    targets = {w for w in passive("fifth.log") if sum(w) == 6 and w[0] <= 6}
    for h in range(2, 7 if EXTERIOR else 8):
        want = targets if EXTERIOR and h == 6 else forms if h == 7 else None
        new, maps = build(h, old, cur, maps, want)
        if EXACT:
            check = {
                (tuple(v), tuple(w), i): x
                for v, w, i, x in json.loads(Path(f"K{h}.json").read_text())
            }
            assert set(check) == set(maps)
            for key, x in maps.items():
                assert check[key] == [[mod(v) for v in row] for row in x], key
            print("rational", h, len(new), len(maps), flush=True)
        else:
            symbol = "E" if EXTERIOR else "K"
            print(
                symbol,
                h,
                len(new),
                sum(new.values()),
                sum(x * forms.get(w, 0) for w, x in new.items()),
                len(maps),
                flush=True,
            )
            with open(f"{symbol}{h}.json", "w") as f:
                json.dump([[v, m, i, a] for (v, m, i), a in maps.items()], f)
        if not EXTERIOR and not EXACT:
            if h <= 5:
                assert new == {
                    w: m for w, m in low.items() if sum(w) == h and w[0] <= 12 - h
                }
            for w, v in euler.items():
                if sum(w) == h:
                    if h == 7 and v != new.get(w, 0):
                        print("excess-seven", *w, v, new.get(w, 0), forms[w])
                    assert v == new.get(w, 0) or h == 7 and v < new.get(w, 0)
        old, cur = cur, new


if __name__ == "__main__":
    run()
