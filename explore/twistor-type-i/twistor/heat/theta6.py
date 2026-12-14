"""Six-site theta forms, independent Dirichlet moments and logarithmic one-mark test."""

from flint import fmpq_mpoly_ctx
import json
from math import factorial, comb
from itertools import permutations
from fractions import Fraction as Q
from math import prod


def wedge(x, y):
    z = {}
    for a, v in x.items():
        for b, u in y.items():
            if a & b:
                continue
            q = b
            sign = 1
            while q:
                bit = q & -q
                sign *= (-1) ** ((a & (bit - 1)).bit_count())
                q -= bit
            # Counts earlier a before b. Reverse sign when both degrees odd.
            sign *= (-1) ** (a.bit_count() * b.bit_count())
            z[a | b] = z.get(a | b, 0) + sign * v * u
    return {m: v for m, v in z.items() if v}


def form(a, b, v):
    e = []
    for i in range(3):
        x = {1 << (3 * b + i): 1}
        if a >= 0:
            x[1 << (3 * a + i)] = -1
        e.append(x)
    if v is None:
        return wedge(wedge(e[0], e[1]), e[2])
    z = {}
    for i in range(3):
        for m, x in wedge(e[(i + 1) % 3], e[(i + 2) % 3]).items():
            z[m] = z.get(m, 0) + x * v[i]
    return {m: v for m, v in z.items() if v}


def add(*a):
    return tuple(map(sum, zip(*a)))


def sc(s, x):
    return tuple(t * s for t in x)


def det(x, y, z):
    return sum(
        x[i] * (y[(i + 1) % 3] * z[(i + 2) % 3] - z[(i + 1) % 3] * y[(i + 2) % 3])
        for i in range(3)
    )


def check(shape, k, t):
    s = []
    path = []
    a, b = 0, 0
    for n in shape:
        path.append(
            ([-1] + list(range(a, a + n - 1)) + [4], k[a : a + n - 1], t[b : b + n])
        )
        a += n - 1
        b += n
        s.append(sum(t[b - n : b]))
    m = []
    for _, p, r in path:
        m.append(
            add(
                (0, 0, 0), *(sc(Q(sum(r[: j + 1]), sum(r)), x) for j, x in enumerate(p))
            )
        )
    H = add(k[4], *m)
    g = sc(1 / sum(Q(1, v) for v in s), H)
    edges = []
    for (vertices, p, r), c in zip(path, m):
        for i, t0 in enumerate(r):
            w = add(sc(Q(1, sum(r)), g), sc(-1, c), *p[i:])
            edges.append((vertices[i], vertices[i + 1], w))
    res = []
    for i in range(len(edges)):
        wedgeprod = {0: 1}
        for j, (a, b, v) in enumerate(edges):
            wedgeprod = wedge(wedgeprod, form(a, b, None if i == j else v))
        full = (1 << 15) - 1
        assert not set(wedgeprod) - {full}
        res.append(Q(wedgeprod.get(full, 0), t[i]))
    assert len(set(res)) == 1
    target = det(k[0], k[1], g) * det(k[2], k[3], g) / prod(s)
    return res[0], target


def moments(shape, k, directions):
    # x normalized branch conductances, y independent within-branch times.
    R = fmpq_mpoly_ctx.get(list("abcdefghij"))
    x = R.gens()[:3]
    y = R.gens()[3:]
    n = shape
    p, q = 0, 0
    means = []
    shifts = []
    for h in n:
        v = [add((0, 0, 0), *k[p + j : p + h - 1]) for j in range(h)]
        shifts.append(v)
        means.append(add(*(sc(y[q + j], w) for j, w in enumerate(v))))
        p += h - 1
        q += h
    H = add(k[4], *means)
    op = []
    for j, vs in enumerate(shifts):
        w = [add(v, sc(-1, means[j]), sc(x[j], H)) for v in vs]
        for a, b in zip(w, w[1:]):
            op.append(sum(i * v for i, v in zip(directions[len(op)], add(a, b))) / 2)
    sign = 1 if n[0] == 1 else -1
    base = sign * det(k[0], k[1], H) * det(k[2], k[3], H)

    def integrate(poly):
        total = Q(0)
        for power, coeff in poly.to_dict().items():
            value = Q(int(coeff.p), int(coeff.q))
            j = 0
            for parameters in [(4 - n[0], 4 - n[1], 4 - n[2]), *[(1,) * m for m in n]]:
                degrees = list(map(int, power[j : j + len(parameters)]))
                j += len(parameters)
                value *= Q(
                    factorial(sum(parameters) - 1),
                    factorial(sum(parameters) + sum(degrees) - 1),
                )
                for a, b in zip(parameters, degrees):
                    value *= Q(factorial(a + b - 1), factorial(a - 1))
            total += value
        return total / 48

    values = [
        integrate(base * prod(g for i, g in enumerate(op) if mask >> i & 1))
        for mask in range(16)
    ]
    # Independent product-of-means formula with no derivative insertions.
    mean = add(k[4], *(sc(Q(1, len(v)), add(*v)) for v in shifts))
    assert values[0] == sign * det(k[0], k[1], mean) * det(k[2], k[3], mean) / 48
    return list(map(str, values))


def central():
    const = 0
    logs = {p: Q(0) for p in (2, 3, 5, 7, 11, 13)}

    def log(n, scale):
        for p in logs:
            while n % p == 0:
                logs[p] += scale
                n //= p
        assert n == 1

    for i in range(4):
        for j in range(4):
            a = i + 1
            b = j + 1
            lo = a - Q(1, b)
            c = Q((-1) ** (i + j) * comb(3, i) * comb(3, j), 4)
            # Coefficients of (1-a+w)(1-b(a-w))^2.
            poly = [1]
            for h in (1, b, b):
                poly = [(1 - h * a) * p + h * q for p, q in zip(poly + [0], [0] + poly)]
            for m, z in enumerate(poly):
                for shift, scale in [(1, Q(1, 4)), (2, Q(i, 12))]:
                    num = c * z * scale
                    if not num:
                        continue
                    t = m - shift + 1
                    if t == 0:
                        assert lo
                        log(a * b, num)
                        log(a * b - 1, -num)
                    else:
                        const += num * (Q(a) ** t - lo**t) / t
    assert not const
    return {str(p): str(v) for p, v in logs.items() if v}


def order(shape):
    # 0..13 are tail/head pairs. 14..17 are external odd vectors.
    i = j = 0
    word = []
    A = []
    B = []
    for n in shape:
        A.append(2 * i + 1)
        B.append(2 * (i + n - 1))
        for l in range(n - 1):
            word.extend([14 + j, 2 * (i + l), 2 * (i + l) + 3])
            j += 1
        i += n
    word += B + A
    assert sorted(word) == list(range(18))
    sgn = (-1) ** sum(x > y for i, x in enumerate(word) for y in word[i + 1 :])
    assert sgn == -1
    return word


def run():
    samples = []
    for k in [
        [(1, 0, 0), (0, 1, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)],
        [(3, 0, 1), (0, -1, 1), (1, 1, 0), (0, 2, -1), (0, 1, 1)],
    ]:
        directions = [(1, 1, 1), (2, -1, 3), (-1, 2, 1), (1, 0, 2)]
        rows = []
        for shape, sgn in zip(
            [(1, 1, 5), (1, 2, 4), (1, 3, 3), (2, 2, 3)], [0, 0, 1, -1]
        ):
            t = [1, 2, 3, 4, 5, 6, 7]
            actual, target = check(shape, k, t)
            assert actual == sgn * target
            rows.append(
                dict(
                    shape=shape,
                    word=order(shape) if sgn else [],
                    times=t,
                    seven_ratios=str(actual),
                    all_masks=moments(shape, k, directions) if sgn else [],
                )
            )
        samples.append(dict(momenta=k, directions=directions, rows=rows))
    return dict(log_coefficients=central(), examples=samples)


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
