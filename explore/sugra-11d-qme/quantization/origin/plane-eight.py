"""Relative plane cohomology in degree eight at all positive weights."""

import os
import subprocess
from functools import cache
from itertools import pairwise
from math import factorial, lcm, prod
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory

here = Path(__file__).resolve().parent
base = run_path(str(here / "plane-witt.py"), init_globals={"rational": True})
operators, gon = base["operators"], base["gon"]


def finite():
    directory = here.parent.parent / "further-twist" / "coherence" / "translations"
    dimensions = run_path(str(directory / "verify.py"))["dimensions"]
    print("Small weights: weight degree-eight dimension outgoing incoming")
    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / "ranks"
        subprocess.run(
            [
                os.environ.get("CXX", "c++"),
                "-std=c++20",
                "-O2",
                str(directory / "ranks.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        for r in range(2, 18, 2):
            dims = dimensions(r, 2)
            ranks = []
            for n in (8, 9):
                line = subprocess.check_output(
                    [str(exe), str(r), str(n), "251"], text=True
                )
                assert line.startswith(
                    f"cap 2 weight {r} degree {n} dimensions {dims[n]} {dims[n - 1]} rank "
                )
                assert line.split()[11:13] == ["mod", "251"]
                ranks.append(int(line.split()[10]))
            assert sum(ranks) == dims[8]
            print(r, dims[8], *ranks)


def value(q, k, t, a, b, d):
    result = 0
    for word, c in operators(q, k)[t].items():
        z = d - k
        for j in reversed(word):
            c *= z + a * (j + 1) + b
            z += j
        assert z == d - t
        result += c
    return result


def one_position():
    # Every transferred word contributes at most one factor per Witt weight.
    for a in range(8):
        for n in range(8):
            g = 2 * a + n - 1
            h = 3 * a + n - 2
            u = 4 * a * a + 4 * a * n - 4 * a + n * n - 5 * n
            v = 6 * a * a + 5 * a * n - 5 * a + n * n - 7 * n
            assert value(1, 1, 0, a, 0, n) == g
            assert value(1, 2, 0, a, 0, n) == h
            for k, t, scale, target in [
                (5, 2, 2, g * u),
                (5, 1, 2, -h * u),
                (7, 2, 6, -(g - 1) * g * v),
                (7, 1, 6, (g - 1) * h * v),
            ]:
                assert scale * value(2, k, t, a, 0, n) == target
    for d in range(8):
        for a, b, roots in (
            (1, 2, (4, 2, -1, -2, -3)),
            (1, 3, (3, 1, -2, -3, -4)),
            (-1, 2, (14, 6, 1, 0, -1)),
        ):
            assert 330 * value(3, 12, 7, a, b, d) == prod(d - i for i in roots)
        assert 428400 * value(4, 22, 15, 1, 2, d) == prod(
            d - i for i in (12, 9, 4, 2, -1, -2, -3)
        )
    print("Univariate transfers verified by polynomial interpolation")


@cache
def powers(n, t):
    if n == 0:
        return ((),) if t == 0 else ()
    return tuple((i,) + v for i in range(t + 1) for v in powers(n - 1, t - i))


def basis(n, q, limit):
    return [
        (k, v) for r in range(limit + 1) for k in gon(q) for v in powers(n - 1, r - k)
    ]


def remainder(key):
    return key[0] + sum(key[1])


@cache
def integral(q):
    result = {}
    for k in gon(q):
        vals = operators(q, k)
        scale = lcm(*(c.denominator for poly in vals.values() for c in poly.values()))
        result[k] = {
            t: [(w, int(c * scale)) for w, c in pol.items()] for t, pol in vals.items()
        }
    return result


class Transfer:
    def __init__(self, a, b, c):
        self.a, self.b, self.c = a, b, c
        self.n = len(a)
        self.act = cache(self.act)
        self.column = cache(self.column)

    def act(self, v, j):
        # A coefficient u + w times the first exponent.
        v = (0, *v)
        out = []
        for i, t in enumerate(v):
            z = list(v)
            z[i] += j
            out.append((tuple(z[1:]), t + self.a[i] * (j + 1) + self.b[i], int(i == 0)))
        if self.c:
            assert self.n == 2
            for split in range(1, j):
                out.append(((v[1] + split,), self.c, 0))
        return out

    def column(self, q, key):
        k, v = key
        out = {}
        for target, terms in integral(q)[k].items():
            for word, c in terms:
                state = {v: [c]}
                weight = k
                for j in reversed(word):
                    y = {}
                    for u, p in state.items():
                        for z, t, r in self.act(u, j):
                            t -= r * (weight + sum(u))
                            row = y.setdefault(z, [0] * (len(p) + 1))
                            for i, h in enumerate(p):
                                row[i] += t * h
                                row[i + 1] += r * h
                    state = y
                    weight -= j
                assert weight == target
                for u, p in state.items():
                    h = out.setdefault((target, u), [])
                    h.extend([0] * max(0, len(p) - len(h)))
                    for i, x in enumerate(p):
                        h[i] += x
        for k, p in list(out.items()):
            while p and p[-1] == 0:
                p.pop()
            if not p:
                del out[k]
            else:
                assert len(p) - 1 <= remainder(key) - remainder(k)
        return out


def evaluate(c, d):
    y = 0
    for x in reversed(c):
        y = y * d + x
    return y


def pivot(transfer, q, K, m, prime=1009):
    """Choose a square minor by finite field reduction at one sample."""
    rows = {}
    cols = []
    for v in basis(transfer.n, q, K):
        row = {u: evaluate(c, m) % prime for u, c in transfer.column(q, v).items()}
        while row:
            k = max(row, key=lambda a: (remainder(a), a))
            h = row[k] % prime
            if not h:
                del row[k]
                continue
            if k not in rows:
                c = pow(h, -1, prime)
                rows[k] = {j: x * c % prime for j, x in row.items() if x % prime}
                cols.append(v)
                break
            for j, x in rows[k].items():
                row[j] = row.get(j, 0) - h * x
    return list(rows), cols


def determinant(v):
    if not v:
        return 1
    prev = sign = 1
    for i in range(len(v) - 1):
        row = v[i]
        if not row[i]:
            swap = next((j for j in range(i + 1, len(v)) if v[j][i]), None)
            if swap is None:
                return 0
            v[i], v[swap] = v[swap], v[i]
            row = v[i]
            sign = -sign
        k = row[i]
        for y in v[i + 1 :]:
            t = y[i]
            for j in range(i + 1, len(v)):
                x = k * y[j] - t * row[j]
                y[j], r = divmod(x, prev)
                assert not r
        prev = k
    return sign * v[-1][-1]


def certificate(transfer, q, K, start):
    rows, cols = pivot(transfer, q, K, 30)
    mat = [[transfer.column(q, v).get(k, []) for k in rows] for v in cols]
    deg = sum(map(remainder, cols)) - sum(map(remainder, rows))
    assert deg >= 0
    values = [
        determinant([[evaluate(c, z) for c in row] for row in mat])
        for z in range(start, start + deg + 1)
    ]
    sign = 1 if values[0] > 0 else -1
    assert values[0] != 0
    for i in range(deg + 1):
        assert values[0] * sign >= 0 and values[0] % factorial(i) == 0
        values = [b - a for a, b in pairwise(values)]
    return len(rows), deg, sign


def ordered():
    print("Ordered modules: q A B cross K lower-D middle (rank degree sign)^2")
    for q, a, b, c, K, start in [
        (1, (1, 1), (2, 2), 0, 8, 8),
        (1, (1, 1), (3, 3), 0, 8, 8),
        (1, (-1, 1), (3, 3), 1, 8, 10),
        (1, (1, 1, 1), (2, 2, 2), 0, 12, 12),
        (2, (1, 1), (2, 2), 0, 17, 17),
    ]:
        x = Transfer(a, b, c)
        middle = len(basis(x.n, q, K))
        out = certificate(x, q, K, start)
        inc = certificate(x, q + 1, K, start)
        assert middle == out[0] + inc[0]
        print(q, a, b, c, K, start, middle, *out, *inc)


def mixed():
    # Exponents of the two alternating tails, in decreasing order.
    pairs = [(1, 0), (2, 0), (3, 0), (2, 1), (4, 0), (3, 1)]
    for n in range(7):
        mat = []
        for j in (1, 2):
            for a, b in pairs:
                if a + b + j > 4:
                    continue
                col = [0] * len(pairs)

                def add(x, y, v, col=col):
                    if x != y:
                        col[pairs.index((max(x, y), min(x, y)))] += v if x > y else -v

                add(a, b, n + 1 - a - b - j + 3 - j)
                add(a + j, b, a + j + 4)
                add(a, b + j, b + j + 4)
                for split in range(1, j):
                    add(a + split, b, 1)
                    add(a, b + split, 1)
                mat.append(col)
        assert len(mat) == 6
        assert determinant(mat) == -56 * (n - 3) * (n + 7) * (n + 10)
    print("Alternating two tails with singleton: determinant -56(N-3)(N+7)(N+10)")


def marked():
    alg = run_path(str(here / "plane-witt-mark.py"))
    alg["mark"].__globals__["slots"] = 2
    alg["action"].cache_clear()
    lift, terms, rank, sub, check_cycle, mark, project, p = (
        alg[k]
        for k in ("lift", "terms", "rank", "sub", "check_cycle", "mark", "project", "p")
    )
    D, q, t, marked_D = 20, 3, 1, 19

    def boundary(word, m, qd):
        return lift({word: 1}, qd, m)[1]

    src = list(terms(q, D, t, 0))
    src_out = [boundary(w, 0, q) for w in src] if t else [{} for w in src]
    src_in = [boundary(w, 0, q + 1) for w in terms(q + 1, D, t, 0)]
    outgoing = rank(src_out)
    incoming = rank([x.copy() for x in src_in])
    marked = list(terms(q - 1, marked_D, t + 1, 1))
    target = list(terms(q - 2, marked_D, t + 1, 1)) if q > 1 else []
    low = rank(boundary(w, 1, q - 2) for w in target) if q > 1 else 0
    piv = {}
    im = []
    for w in marked:
        y = boundary(w, 1, q - 1)
        h = {w: 1}
        while y:
            k = min(y)
            f = y[k]
            if k not in piv:
                z = pow(f, -1, p)
                piv[k] = (
                    {a: b * z % p for a, b in y.items()},
                    {a: b * z % p for a, b in h.items()},
                )
                break
            sub(y, piv[k][0], -f)
            sub(h, piv[k][1], -f)
        if not y:
            n, b = lift(h, q - 1, 1)
            assert not b
            check_cycle(n, 1)
            y = mark(n)
            check_cycle(y, 0)
            v = project(y, 0)
            im.append(v)
    image = rank(src_in + im) - incoming
    assert len(target) == low + len(piv)
    assert outgoing + incoming + image == len(src)
    assert (len(src), outgoing, incoming, image, len(target), low, len(piv)) == (
        2,
        1,
        0,
        1,
        171,
        100,
        71,
    )
    print(
        "Weight 38: unmarked",
        len(src),
        outgoing,
        incoming,
        image,
        "preceding mark",
        len(target),
        low,
        len(piv),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions are required.")
    finite()
    one_position()
    ordered()
    mixed()
    marked()
