"""Signed characters and matrix ranks on six ordered spinors."""

from collections import Counter, deque
from functools import cache
from itertools import combinations_with_replacement as cr
from itertools import product
from math import factorial, prod
from pathlib import Path
from subprocess import run
from sys import argv
from tempfile import TemporaryDirectory

assert __debug__
N = 960


def configure(p, a):
    global P, tab
    P = p
    assert not any(p % d == 0 for d in range(2, 1 + int(p**0.5)))
    r = pow(a, (p - 1) // N, p)
    assert pow(r, N, p) == 1 and all(pow(r, N // x, p) != 1 for x in (2, 3, 5))
    tab = [pow(r, i, p) for i in range(N)]
    for f in (syms, weight, pv, aug, single, mults):
        f.cache_clear()


@cache
def parts(k, m=6):
    if k == 0:
        return [()]
    if k < 0:
        return []
    return [(i,) + p for i in range(1, min(k, m) + 1) for p in parts(k - i, i)]


def cycles(t):
    return prod(i**x * factorial(x) for i, x in Counter(t).items())


def six():
    for i in range(7):
        for v in parts(i):
            for w in parts(6 - i):
                if len(v) % 2:
                    continue
                count = (
                    2 ** (6 - len(w) - len(v)) * factorial(6) // cycles(v) // cycles(w)
                )
                sign = (-1) ** (len(w) + len(v))
                x = []
                for flip, p in enumerate((v, w)):
                    for m in p:
                        x += [N * (2 * j + flip) // (2 * m) for j in range(m)]
                W = [N * j // m for m in v + w for j in range(m)]
                W.remove(0)
                y = []
                while x:
                    j = x.pop()
                    x.remove((-j) % N)
                    y.append(j)
                a, b, c = y
                V = tuple(
                    j % N
                    for j in (
                        (a + b + c) // 2,
                        (a - b - c) // 2,
                        (-a + b - c) // 2,
                        (-a - b + c) // 2,
                    )
                )
                # An orientation-reversing reflection pairs the two half spins.
                yield count, sign, V, tuple(W)
                yield count, sign, tuple(-x % N for x in V), tuple(W)


G = list(six())
assert sum(g[0] for g in G) == 46080


@cache
def syms(V):
    h = [1] + [0] * 19
    for j in V:
        x = tab[j]
        for i in range(1, 20):
            h[i] = (h[i] + h[i - 1] * x) % P
    return h


def h(V, i):
    return syms(V)[i] if i >= 0 else 0


def dual(V):
    return tuple(-i % N for i in V)


def E(V, k):
    return h(dual(V), k) if k >= 0 else -h(V, -k - 4)


@cache
def partitions(k):
    return list(parts(k))


def z(q):
    return cycles(q)


@cache
def ch(q, r):
    # symmetric group char
    L = len(q)
    if not q:
        return int(not r)
    if not r:
        return int(not q)
    x = r[0]
    out = 0
    T = tuple(v - i for i, v in enumerate(q))
    for j in range(L):
        A = list(T)
        A[j] -= x
        if len(set(A)) < L:
            continue
        B = sorted(A, reverse=True)
        S = tuple(v + i for i, v in enumerate(B))
        if min(S) < 0:
            continue
        out += (-1) ** (B.index(A[j]) - j) * ch(tuple(u for u in S if u), r[1:])
    return out


def Vpow(V, k):
    return tuple(x * k % N for x in V)


@cache
def weight(V, L):
    x = Counter({0: 1})
    for d, y in L:
        vp = Vpow(V, d)
        if y % 2:
            space = tuple((i + j) % N for i, j in cr(vp, 2))
            aux = ((0, h(space, 1)), (d, -h(vp, 1)))
        else:
            space = tuple((i + j) % N for ii, i in enumerate(vp) for j in vp[ii + 1 :])
            aux = ((0, h(space, 1)), (d, -h(vp, 1)), (2 * d, 1))
        z = Counter()
        for i, a in x.items():
            for j, b in aux:
                z[i + j] += a * b
        x = z
    u = 16 - 2 * sum(d for d, y in L)
    return sum(w * E(V, u - j) for j, w in x.items()) % P


@cache
def pv(V, R):
    return prod(h(Vpow(V, d), 1) for d in R) % P


@cache
def aug(L, R):
    return (
        sum(cnt * sgn * weight(V, L) * pv(W, R) for cnt, sgn, V, W in G)
        * pow(46080, -1, P)
        % P
    )


@cache
def single(t):
    if not t:
        return {((), ()): 1}
    b = t[0]
    i = t.count(b)
    out = {}
    for r in partitions(i):
        for (R, L), m in single(t[i:]).items():
            n = (i - len(r)) * b
            for v in product(partitions(b), repeat=len(r)):
                u = tuple(
                    sorted(
                        R + tuple(x * y for q, y in zip(v, r) for x in q), reverse=True
                    )
                )
                pairs = tuple(sorted(L + tuple((x, b % 2) for x in r)))
                out[u, pairs] = (
                    out.get((u, pairs), 0)
                    + m
                    * (-1) ** (n + sum(b - len(q) for q in v))
                    * pow(z(r) * prod(z(q) for q in v), -1, P)
                ) % P
    return out


@cache
def mults(t, k):
    L = {}
    for (r, pairs), m in single(t).items():
        for d in partitions(k):
            s = tuple(sorted(d + r, reverse=True))
            L[s] = (L.get(s, 0) + m * aug(pairs, d) * pow(z(d), -1, P)) % P
    return {
        p: sum(m * ch(p, s) for s, m in L.items()) % P
        for p in partitions(sum(t) + k)
        if len(p) <= 5
    }


def records(n, q, kmax):
    for k in range(kmax + 1):
        L = [
            (t, mults(t, k)[q])
            for t in partitions(n - k)
            if max(t, default=0) <= 5 and mults(t, k)[q]
        ]
        yield " ".join(
            [str(len(L))] + [("".join(map(str, t)) or "0") + " " + str(x) for t, x in L]
        )


def characters():
    if len(argv) > 2 and argv[2] == "seven":
        lines = []
        for q in ((4, 1, 1, 1), (4, 2, 1), (4, 3)):
            lines.append(f"7 {''.join(map(str, q))} 3")
            lines.append("0")
            g = records(7, q, 3)
            next(g)
            lines.extend(g)
        return "\n".join(lines) + "\n"
    assert mults((), 0) == {(): 0}
    lines = []
    for n in range(1, 7):
        for q in partitions(n):
            if len(q) > 5:
                continue
            k = min(4, n)
            lines.append(f"{n} {''.join(map(str, q))} {k}")
            lines.extend(records(n, q, k))
    return "\n".join(lines) + "\n"


prime = int(argv[1]) if len(argv) > 1 else 65537
assert prime in (65537, 114689)
i = pow(3, (prime - 1) // 4, prime)
zz = pow(3, (prime - 1) // 8, prime)
u = pow(zz + pow(zz, -1, prime), -1, prime)
assert i * i % prime == prime - 1 and 2 * u * u % prime == 1
pl = [j for j in range(8) if j.bit_count() % 2 == 0]


def gam(t, j):
    b = 1 << (t // 2)
    sgn = (-1) ** (j & (b - 1)).bit_count()
    if t % 2:
        sgn *= i * (-1 if j & b else 1)
    return j ^ b, sgn % prime


def matrix(t):
    out = []
    for j in pl:
        k, x = gam(t + 1, j)
        h, y = gam(t, k)
        out.append(
            tuple(
                u * ((1 if m == j else 0) + (x * y if m == h else 0)) % prime
                for m in pl
            )
        )
    return tuple(zip(*out))


def gamma(t):
    out = []
    for j in pl:
        k, x = gam(t, j)
        y = (-1) ** ((k >> 1) & 1)
        out.append(tuple(x * y % prime if j2 == 7 ^ k else 0 for j2 in pl))
    return tuple(out)


def matmul(g, h):
    return tuple(
        tuple(sum(x * y for x, y in zip(row, col)) % prime for col in zip(*h))
        for row in g
    )


def tr(g):
    return tuple(zip(*g))


def key(g):
    h = next(x for row in g for x in row if x)
    u = pow(h, -1, prime)
    return tuple(x * u % prime for row in g for x in row)


def flatten(g):
    return [x for row in g for x in row]


def neg(g):
    return tuple(tuple(-x % prime for x in row) for row in g)


def produce(f):
    G = [matrix(t) for t in range(5)]
    U = [gamma(t) for t in range(6)]
    for t, g in enumerate(G):
        for j, h in enumerate(U):
            a = matmul(matmul(tr(g), h), g)
            assert a == (U[t + 1] if j == t else neg(U[t]) if j == t + 1 else h)
    for h in U:
        print(*flatten(h), file=f)
    identity = tuple(tuple(int(x == y) for y in range(4)) for x in range(4))
    p = tuple(range(6))
    todo = deque([(identity, identity, p, 1)])
    seen = {key(identity)}
    while todo:
        g, h, p, s = todo.popleft()
        print(*flatten(g), *flatten(h), *p, s, file=f)
        for t, r in enumerate(G):
            a = matmul(g, r)
            k = key(a)
            if k in seen:
                continue
            seen.add(k)
            b = matmul(matmul(matmul(r, r), r), r)
            b = matmul(matmul(matmul(b, r), r), r)
            d = matmul(b, h)
            assert matmul(a, d) == identity
            permutation = list(p)
            permutation[t], permutation[t + 1] = permutation[t + 1], permutation[t]
            todo.append((a, d, tuple(permutation), -s))
    assert len(seen) == 11520, len(seen)


def main():
    configure(1002241, 17)
    data = characters()
    configure(1003201, 7)
    assert data == characters()
    configure(1004161, 17)
    assert data == characters()
    assert (969 * 203 * 36**6 * 5 * 2**7) < 1002241 * 1003201 * 1004161
    if len(argv) > 2 and argv[2] == "input":
        print(data, end="")
        return
    with TemporaryDirectory() as td:
        t = Path(td)
        source = Path(__file__).with_suffix(".cpp")
        with (t / "group").open("w") as stream:
            produce(stream)
        run(
            [
                "c++",
                "-O3",
                "-std=c++20",
                f"-DMOD={prime}",
                *(["-DSEVEN"] if len(argv) > 2 and argv[2] == "seven" else []),
                str(source),
                "-o",
                str(t / "rank"),
            ],
            check=True,
        )
        run([str(t / "rank"), str(t / "group")], input=data, text=True, check=True)


if __name__ == "__main__":
    main()
