"""One order-two decoration on the four-interior triangle."""

from collections import defaultdict, Counter
from fractions import Fraction as F
from itertools import combinations
from math import factorial
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import json, subprocess
from flint import fmpz_mpoly_ctx
from numerator import HERE, POINT, pivoted


def shares(G):
    b = 12 - len(G)
    R = fmpz_mpoly_ctx.get(tuple(f"x{i}" for i in range(12)))
    variables = R.gens()
    total = variables[: len(G)]
    params = iter(variables[len(G) :])
    fs = []
    for g in G:
        x = [next(params) for _ in g[1:]]
        fs.append([R.constant(1) - sum(x)] + x)
    return R, total, fs


def square(T, E, G):
    R, L, f = shares(G)
    out = [R.constant(0) for t in T]
    for tree in combinations(range(len(G)), 4):
        y = dict(enumerate(POINT))
        w = R.constant(1)
        for h in tree:
            i, j = E[h]
            w *= L[h]
            if not i:
                y[j] = tuple(sum(x * POINT[a][k] for a, x in zip(G[h], f[h])) for k in (0, 1))
        for _ in range(3):
            for h in tree:
                i, j = E[h]
                if i:
                    if i in y and j not in y:
                        y[j] = y[i]
                    if j in y and i not in y:
                        y[i] = y[j]
        if len(y) != 7:
            continue
        for h, (a, b, c) in enumerate(T):
            x, t = y[a]
            u, v = y[b]
            r, s = y[c]
            out[h] += w * ((u - x) * (s - t) - (r - x) * (v - t))
    return sum(v * v for v in out)


def integrate(P, G):
    den = factorial(12)
    out = Counter()
    for h, v in P.to_dict().items():
        j = len(G)
        r = int(v) * den
        for g in G:
            n = len(g) - 1
            a = h[j : j + n]
            assert not r % factorial(sum(a) + n)
            r //= factorial(sum(a) + n)
            for i in a:
                r *= factorial(i)
            j += n
        alpha = tuple(x + len(g) for x, g in zip(h, G))
        out[alpha] += r
    return {k: F(v, 4 * den) for k, v in out.items() if v}


def grouped(P, H, G):
    m = len(G)
    R = fmpz_mpoly_ctx.get(tuple("r" + str(i) for i in range(m)))
    den = factorial(12)

    def parts(Q):
        z = defaultdict(dict)
        for h, v in Q.to_dict().items():
            z[h[m:]][h[:m]] = v
        return [(k, R.from_dict(r)) for k, r in z.items()]

    def moment(x):
        n = 0
        r = den
        for g in G:
            l = len(g) - 1
            a = x[n : n + l]
            assert not r % factorial(sum(a) + l)
            r //= factorial(sum(a) + l)
            for i in a:
                r *= factorial(i)
            n += l
        return r

    hs = parts(H)
    Z = sum(
        p * sum(h * moment(tuple(i + j for i, j in zip(a, b))) for b, h in hs) for a, p in parts(P)
    )
    return {
        tuple(int(i) + len(g) for i, g in zip(a, G)): F(int(v), 4 * den)
        for a, v in Z.to_dict().items()
    }


def run(lines, graphs):
    P = defaultdict(Counter)
    bare = defaultdict(Counter)
    supports = []
    for (k, p, T, E, G, _), line in zip(graphs, lines, strict=True):
        q = list(map(int, line.split()))
        if len(q) == 6:
            continue
        R, L, f = shares(G)
        terms = {}
        for i in range(0, len(q) - 6, 6):
            m, v = q[i + 4 : i + 6]
            h = [0] * 12
            for t in q[i : i + 4]:
                if t:
                    h[len(G) + t - 1] += 1
            for j in range(len(G)):
                if j != p:
                    h[j], m = m % 3, m // 3
            h[p] = 10 - sum(h[: len(G)])
            assert h[p] in (1, 2, 3) and not m and tuple(h) not in terms
            terms[tuple(h)] = v
        U = R.from_dict(terms) * f[p][G[p].index(1)]
        bare[E].update(integrate(U, G))
        H = square(T, E, G)
        val = grouped(U, H, G)
        P[E].update(val)
        supports.append((k, p, len(terms), len(H), len(val)))
    for edges, items in map(json.loads, (HERE / "polys.jsonl").read_text().splitlines()):
        z = bare.pop(tuple(map(tuple, edges)))
        assert {a: v for a, v in z.items() if v} == {tuple(a): F(v) for a, v in items}
    assert not bare
    return supports, "".join(
        json.dumps([E, [[a, str(v)] for a, v in sorted(w.items()) if v]], separators=(",", ":"))
        + "\n"
        for E, w in sorted(P.items())
    )


def run_cpp():
    graphs = list(pivoted())
    data = "".join(" ".join(map(str, t[-1])) + "\n" for t in graphs)
    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / "numerator"
        subprocess.run(
            [
                "g++",
                "-std=c++17",
                "-O3",
                "-fsanitize=signed-integer-overflow",
                "-fno-sanitize-recover=all",
                str(HERE / "numerator.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        lines = subprocess.run(
            [str(exe), "formal"], input=data, check=True, text=True, capture_output=True
        ).stdout.splitlines()
    return run(lines, graphs)


if __name__ == "__main__":
    supports, out = run_cpp()
    print(
        json.dumps(
            dict(
                support=supports,
                terms=sum(len(row) for _, row in map(json.loads, out.splitlines())),
                sha256=sha256(out.encode()).hexdigest(),
            ),
            indent=2,
        )
    )
