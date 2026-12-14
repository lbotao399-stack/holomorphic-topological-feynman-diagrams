"""Test the final integer readings directly, without the degree-ten elimination."""

from functools import cache
from itertools import product, combinations, permutations
import math, json
from pathlib import Path
from flint import (
    fmpq as Q,
    fmpq_mat as M,
    fmpz_mat as Z,
    nmod_mat,
    nmod_poly as P,
    fq_default_poly_ctx,
)

base = Path(__file__).resolve().parents[2] / "explore/circuit-general"
data = json.loads((base / "fiveloop/enum_d3.json").read_bytes())["bulk3"]
bank = base / "bulk3-angular"


@cache
def basis(n):
    pairs = [(i, j) for i in range(n + 1) for j in range(n + 1 - i)]
    return pairs, M([[x**i * y**j for i, j in pairs] for x, y in pairs]).inv()


def evaluate(W, v):
    return M(
        [[sum(v[k] * r[k * 5 + j] for k in range(3)) for j in range(5)] for r in W]
    )


def determinant(W, K, n):
    pairs, b = basis(n)
    values = M(
        [
            [M(evaluate(W[:n], (x, y, 1)).tolist() + ([K] if n == 4 else [])).det()]
            for x, y in pairs
        ]
    )
    z = (b * values).entries()
    den = math.lcm(*(int(v.q) for v in z))
    raw = [int(v * den) for v in z]
    g = math.gcd(*raw)
    assert g
    return {t: r // g for t, r in zip(pairs, raw)}


def residue(F, n, p):
    # Write F(X,Y+k,Z) on Z=1 as sum of Y^j f_j(X).
    assert F[n, 0] % p
    a = pow(F[n, 0], -1, p)
    for k in range(n * n + 1):
        rows = [
            P(
                [
                    sum(
                        F[i, l] * math.comb(l, j) * k ** (l - j)
                        for l in range(j, n + 1 - i)
                    )
                    * a
                    % p
                    for i in range(n + 1 - j)
                ],
                p,
            )
            for j in range(n + 1)
        ]
        if not rows[0].gcd(rows[0].derivative()).degree():
            return rows, k
    raise ValueError


def quartic(F, p):
    rows, k = residue(F, 4, p)
    C = fq_default_poly_ctx(p, 2, "z")
    A = [C([int(y) for y in f]) for f in rows]
    factors = [f for f, m in A[0].factor()[1]]
    assert all(f.degree() == 2 for f in factors) or len(factors) == 4

    def fr(f):
        return C([c**p for c in f])

    def trial(b):
        c = fr(b)
        if b * c != A[0]:
            return False
        u = c.inverse_mod(b)
        r = (A[1] * u) % b
        s = ((A[2] - r * fr(r)) * u) % b
        if s.degree() > 0:
            return False
        B = [b, r, s]
        for i in range(5):
            if (
                sum(
                    (
                        l * fr(j)
                        for a, l in enumerate(B)
                        for d, j in enumerate(B)
                        if a + d == i
                    ),
                    C.zero(),
                )
                != A[i]
            ):
                return False
        return True

    assert any(
        trial(math.prod(f, start=C.one()))
        for f in combinations(factors, len(factors) // 2)
    )
    # Exhaust the projective prime field in affine rows and at infinity.
    assert not P([F[i, 4 - i] % p for i in range(5)], p).roots()
    for y in range(p):
        assert not sum((f * pow(y, j, p) for j, f in enumerate(rows)), P([], p)).roots()
    return k


def quintic(F, p):
    rows, k = residue(F, 5, p)
    f = rows[0]
    assert len(f.factor()[1]) == 1
    x = P([0, 1], p)
    y = -(rows[1] * f.derivative().xgcd(f)[1]) % f
    assert y.degree() >= 2
    for j in range(6):
        coeff = P([], p)
        for a, fa in enumerate(rows[: j + 1]):
            for b in range(j - a, fa.degree() + 1):
                coeff += (
                    int(fa[b]) * math.comb(b, j - a) * x ** (b - j + a) * y ** (j - a)
                )
        assert not coeff % f
    return k, [int(z) for z in y]


def graph(i, W):
    d = json.loads((bank / f"current_{i}.json").read_bytes())

    def vec(v):
        return [Q(v.get(k, 0)) for k in ("1", "z3", "z5", "z7", "z3*z3")]

    K = vec(d["bare"])
    X = M([sum(map(vec, y), []) for y in d["currents"]])
    Y = W * X
    E = data[i]["edges"]
    inc = M([[int(j == x) - int(j == y) for x, y in E] for j in range(8, 11)])
    assert inc * X == M(
        [[int(a == j) * k for a in range(3) for k in K] for j in range(3)]
    )
    assert X.rank() == Y.rank() == 8
    Y = Y.tolist()
    reduced = M(
        [
            [
                r[5 * k + s] * K[0] - r[5 * k] * K[s]
                for k in range(3)
                for s in range(1, 5)
            ]
            for r in Y
        ]
    )
    assert reduced.rank() == M(reduced.tolist()[:5]).rank() == 5
    A = M(reduced.tolist()[:5])
    J = next(
        t
        for t in combinations(range(12), 5)
        if M([[r[k] for k in t] for r in A.tolist()]).det()
    )

    def cols(L):
        return M([[r[k] for k in J] for r in L.tolist()])

    c = cols(M(reduced.tolist()[5:7])) * cols(A).inv()
    test = M(Y[5:7]) - c * M(Y[:5])
    assert test.rank() == 2
    r, s = [[row[5 * k] for k in range(3)] for row in test.tolist()]
    v = [r[k - 2] * s[k - 1] - r[k - 1] * s[k - 2] for k in range(3)]
    assert evaluate(Y[:5], v).rank() == 5
    # Through each marked vertex, enumerate all simple cycles by edge subsets.
    sums = []
    for u in range(8, 12):
        adj = {v: [] for v in range(12)}
        for e, (x, y) in enumerate(E):
            adj[x].append((y, e, 1))
            adj[y].append((x, e, -1))
        rows = []

        def visit(path, r):
            for z, e, sg in adj[path[-1]]:
                if r[e]:
                    continue
                if z in path and z != u:
                    continue
                a = r.copy()
                a[e] = sg
                if z == u:
                    if path[1] < path[-1]:
                        rows.append(a)
                else:
                    visit(path + [z], a)

        visit([u], [0] * 16)
        assert Z(rows).rank() == 5
        seen = {0}
        for _ in range(12):
            seen.update([v for a in seen for v, e, sg in adj[a] if v != u])
        assert len(seen) == 11
        sums.append(len(rows))
    return Y, K, sums


def run():
    doc = json.loads((bank / "inert.json").read_bytes())
    W = M(doc["weights"])
    out = []
    for row in doc["graphs"]:
        i = row["index"]
        Y, K, s = graph(i, W)
        p, q = [t["prime"] for t in row["local"]]
        k = quartic(determinant(Y, K, 4), p)
        l, g = quintic(determinant(Y, K, 5), q)
        out.append(dict(index=i, cycles=s, quartic=[p, k], quintic=[q, l, g]))
    return out


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
