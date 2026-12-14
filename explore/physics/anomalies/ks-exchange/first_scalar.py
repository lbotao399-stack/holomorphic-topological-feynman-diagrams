"""Unrestricted first correction, simultaneous moving-jet checks over the integers."""

from itertools import combinations_with_replacement, combinations
from hashlib import sha256
import json
from flint import fmpz_mpoly_ctx

I = range(3)
R = range(4)


def indices(order):
    for r in range(order + 1):
        yield from combinations_with_replacement(I, r)


def det(x, y, z):
    return sum(
        x[i] * (y[(i + 1) % 3] * z[(i + 2) % 3] - y[(i + 2) % 3] * z[(i + 1) % 3])
        for i in I
    )


def describe(p):
    coeff = p.to_dict()
    return dict(
        count=len(coeff),
        weight=sum(abs(int(v)) for v in coeff.values()),
        sha256=sha256(
            "".join(f"{bytes(k).hex()}:{coeff[k]}\n" for k in sorted(coeff)).encode()
        ).hexdigest(),
    )


class Algebra:
    def __init__(self, n, order):
        # G, jets of log G of positive order, fields, and the free gauge label.
        names = ["t"] + [f"v{i}{j}" for i in range(n) for j in I] + ["A"]
        self.data = [(k, t) for k in names for t in indices(order)]
        self.ctx = fmpz_mpoly_ctx.get([k + "".join(map(str, t)) for k, t in self.data])
        self.idx = {v: i for i, v in enumerate(self.data)}
        self.vars = dict(zip(self.data, self.ctx.gens()))
        self.g = self.vars["t", ()]
        self.t = [self.vars["t", (i,)] for i in I]
        self.a = self.vars["A", ()]
        self.v = [[self.vars[f"v{i}{j}", ()] for j in I] for i in range(n)]
        self.order = order
        self.directions = [
            [
                (
                    self.idx[k, t],
                    self.vars[k, tuple(sorted(t + (i,)))]
                    * (self.g if (k, t) == ("t", ()) else 1),
                )
                for k, t in self.data
                if len(t) < order
            ]
            for i in I
        ]

    def diff(self, x, i):
        # Sum the total derivative on the jet algebra.
        return sum(
            (x.derivative(k) * v for k, v in self.directions[i]), self.ctx.constant(0)
        )

    def grad(self, x):
        return [self.diff(x, i) for i in I]

    def div(self, v):
        return sum(self.diff(v[i], i) for i in I)

    def variation(self, x, v, level):
        # d log G = G div v and d G = G^2 div v, removing one lambda.
        b = self.g * self.div(v)
        ans = 0
        for t in indices(level):
            val = b
            for j in t:
                val = self.diff(val, j)
            ans += x.derivative(self.idx["t", t]) * val * (1 if t else self.g)
        return ans

    def weighted(self, v):
        return [self.g * x for x in v]

    def closed(self, v, w):
        return [
            sum(self.diff(self.g * (v[i] * w[j] - v[j] * w[i]), j) for j in I)
            for i in I
        ]

    def sphere(self, v, w, l):
        # Twice the polarized sphere coefficient.
        def mat(v):
            return [[self.diff(v[i], j) + self.t[j] * v[i] for j in I] for i in I]

        a, b, c = map(mat, (v, w, l))
        return self.g**2 * sum(
            a[i][j] * (c[j][k] * b[k][i] - b[j][k] * c[k][i])
            for i in I
            for j in I
            for k in I
        )

    def primary(self, v, a):
        # Twice the ordinary disk.
        U = self.weighted(v)
        return -sum(U[i] * self.diff(a, i) + self.diff(U[i] * a, i) for i in I)

    def correction(self, v, a):
        # Four times the disk correction, after removing lambda N/4.
        p = [2 * self.diff(a, i) + a * self.t[i] for i in I]
        U = self.weighted(v)
        return -self.g * sum(det(self.grad(self.t[i]), self.grad(U[i]), p) for i in I)

    def sphere_response(self):
        # Euler derivative of twice the polarized sphere in its last label.
        s = self.sphere(*self.v)
        u = [
            s.derivative(self.idx[f"v2{i}", ()])
            - sum(self.diff(s.derivative(self.idx[f"v2{i}", (j,)]), j) for j in I)
            for i in I
        ]
        return [
            self.diff(u[(i + 2) % 3], (i + 1) % 3)
            - self.diff(u[(i + 1) % 3], (i + 2) % 3)
            for i in I
        ]


def mixed():
    j = Algebra(3, 3)
    v, w, _ = j.v
    g, t, a = j.g, j.t, j.a
    # One-vector consistency against the leading gauge cubic.
    shift = j.correction(v, a)
    P = [shift.derivative(j.idx["A", (i,)]) for i in I]
    assert (
        j.div(P) == sum(P[i] * t[i] for i in I) == 2 * shift.derivative(j.idx["A", ()])
    )
    # The scalar variation and both trees in units N lambda^2/32.
    scalar = 2 * (j.variation(j.correction(w, a), v, 2) - j.variation(shift, w, 2))
    closed = 2 * j.correction(j.closed(v, w), a)
    spheretree = -2 * j.primary(j.sphere_response(), a)

    def opened(v, w):
        return j.correction(w, j.primary(v, a)) - j.primary(v, j.correction(w, a))

    pair = opened(v, w) - opened(w, v)
    h = [[[j.diff(j.diff(x, i), k) for k in I] for i in I] for x in j.weighted(v)]
    h2 = [[[j.diff(j.diff(x, i), k) for k in I] for i in I] for x in j.weighted(w)]
    da = [g * (2 * j.diff(a, i) + a * t[i]) for i in I]
    box = -4 * sum(det(h[i][k], h2[k][i], da) for i in I for k in I)
    residual = scalar + closed + spheretree + pair + box
    assert not residual, (len(residual), str(residual)[:300])
    return {
        k: describe(p)
        for k, p in zip(
            ["scalar", "closed", "sphere", "open", "box"],
            [scalar, closed, spheretree, pair, box],
        )
    }


def pure():
    j = Algebra(4, 2)
    V = j.v
    s = [j.sphere(*(V[k] for k in R if k != i)) for i in R]
    scalar = sum((-1) ** i * j.variation(s[i], V[i], 1) for i in R)
    trees = sum(
        (-1) ** (i + l - 1)
        * j.sphere(j.closed(V[i], V[l]), *(V[k] for k in R if k not in (i, l)))
        for i, l in combinations(R, 2)
    )
    total = sum((-1) ** i * j.div([x * s[i] for x in j.weighted(V[i])]) for i in R)
    assert not scalar + trees + total
    return {
        k: describe(p)
        for k, p in zip(["scalar", "trees", "total_derivative"], [scalar, trees, total])
    }


if __name__ == "__main__":
    print(json.dumps(dict(mixed=mixed(), pure=pure()), indent=2))
