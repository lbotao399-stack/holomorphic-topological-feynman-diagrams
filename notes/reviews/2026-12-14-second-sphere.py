"""Direct action polarization, sewn tree and box checks for the second sphere."""

from itertools import permutations, product
from hashlib import sha256
from flint import fmpz_mpoly_ctx
from pathlib import Path
from runpy import run_path
import json

old = run_path(str(Path(__file__).with_name("2026-12-13-transverse.py")))
nodes, weights = old["cubature"]()
R = fmpz_mpoly_ctx.get(list("abcdef"))
zero = R.constant(0)
I = range(3)
basis = tuple(tuple(R.constant(int(j == i)) for i in I) for j in I)
scalars = (R.gens()[:3], R.gens()[3:])


def sign(seq):
    return (-1) ** sum(x > y for i, x in enumerate(seq) for y in seq[i + 1 :])


def determinant(x, y, z):
    return sum(sign(p) * x[p[0]] * y[p[1]] * z[p[2]] for p in permutations(I))


def add(x, y):
    return tuple(u + v for u, v in zip(x, y))


def neg(x):
    return tuple(-u for u in x)


def integrate(dirs):
    # Same interior rule as the transverse check, now off the transverse planes.
    a, b = old["boxes"](old["BASIS"][list(dirs)], nodes, weights)
    x, y = 360 * a, 5760 * b
    assert x.denominator == y.denominator == 1
    return R.constant(int(x)), R.constant(int(y))


def two_S(i, j, b, z, d, k):
    # Twice trace M_i [M_X,M_j] / 2, in directions d_i,b,d_j.
    return k[i][b] * z[d[j]] * k[j][d[i]] - k[i][d[j]] * k[j][b] * z[d[i]]


def tree(d, k, t):
    J = zero
    for i, j, l, m in permutations(range(4)):
        order = sign((i, j, l, m))
        for side in product((0, 1), repeat=len(t)):
            if len(set(side)) != len(t):
                continue
            q = add(k[i], k[j])
            if 0 in side:
                q = add(q, t[side.index(0)])
            w = t[side.index(0)] if 0 in side else neg(q)
            z = t[side.index(1)] if 1 in side else q
            for a, b, c in permutations(I):
                J += (
                    order
                    * sign((a, b, c))
                    * q[c]
                    * two_S(i, j, a, w, d, k)
                    * two_S(l, m, b, z, d, k)
                )
    assert 8 * (J / 8) == J
    return 36 * (J / 8)


def action(d, k, t):
    # Unsymmetrized, with no implicit factorials and all momenta incoming.
    assert len(k) == 3 and len(t) in (1, 2)
    a, b, c = d
    p, q, r = k
    if len(t) == 1:
        return determinant(p, q, r) * (
            p[a]
            * (
                p[b] * (18 * p[c] + 54 * q[c] + 9 * r[c])
                + q[b] * (-13 * r[c])
                + r[b] * 66 * q[c]
            )
            + q[a] * (72 * p[b] * p[c] - 8 * r[b] * p[c])
        )
    h, u = t
    return determinant(p, q, h) * (
        -18 * (p[a] + q[a]) * p[b] * u[c]
        - 27 * q[a] * h[b] * u[c]
        + 9 * q[a] * u[b] * (p[c] + q[c] - u[c])
    )


def derivative(d, k, t):
    linear = zero
    flow = zero
    bracket = zero
    for s in permutations(range(4)):
        # In the scalar derivative the new odd input is last.
        a, b, c, i = s
        D = [d[a], d[b], d[c]]
        K = [k[a], k[b], k[c]]
        if len(t) < 2:
            for j in range(len(t) + 1):
                linear -= sign(s) * k[i][d[i]] * action(D, K, t[:j] + (k[i],) + t[j:])
        if not t:
            continue
        for j, f in enumerate(t):
            flow += (
                sign(s) * f[d[i]] * action(D, K, t[:j] + (add(f, k[i]),) + t[j + 1 :])
            )
        # In a vector derivative i,j replace the vector at position l.
        for l in I:
            i, j = s[l : l + 2]
            row = s[:l] + s[l + 1 :]
            K = [k[v] for v in row]
            K[l] = add(k[i], k[j])
            bracket -= (
                sign(s) * (-1) ** l * k[j][d[i]] * action([d[v] for v in row], K, t)
            )
    return linear, flow, bracket


def run(n):
    t = scalars[:n]
    k = basis + (tuple(-1 - sum((v[i] for v in t), zero) for i in I),)
    terms = {}
    for d in product(I, repeat=4):
        disk, sphere = integrate(d) if n == 0 else (zero, zero)
        J = tree(d, k, t)
        values = (
            disk,
            sphere,
            5 * J,
            *(
                5 * sum(row)
                for row in zip(*(derivative(d, k, p) for p in permutations(t)))
            ),
        )
        assert 28 * disk + sum(values[1:]) == 0, (d, n, values)
        for name, x in zip(
            ["disk", "sphere", "trees", "divergence", "transport", "bracket"], values
        ):
            m = terms.setdefault(name, [])
            for mon, c in sorted(x.to_dict().items()):
                m.append((d, tuple(map(int, mon)), int(c)))
    return {
        name: [
            len(m),
            sum(abs(row[-1]) for row in m),
            sha256(json.dumps(m).encode()).hexdigest(),
        ]
        for name, m in terms.items()
    }


if __name__ == "__main__":
    print(json.dumps([run(n) for n in range(3)], indent=2))
