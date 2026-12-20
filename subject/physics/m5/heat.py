"""M5 and ghost wheels. Compare every independent frame component, including odd waves."""

from functools import cache
from itertools import combinations, permutations
from math import factorial, prod
from pathlib import Path

from flint import fmpq, fmpq_mat, fmpz_mat

E = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
SPIN = ((1, 0), (0, 1))
# In the independent checker's frame the current order is raising, diagonal, lowering.
LETTERS = (
    [("X", v, ()) for v in E],
    [("A", E[i], ()) for i in (1, 0, 2)],
    [("O", l, u) for l in E for u in SPIN],
)
BASIS = [("X", v, ()) for v in E] + [("A", v, ()) for v in E] + LETTERS[2]
MOMENTA = E + ((-1, -1, -1),)


def dot(v, w):
    return sum(x * y for x, y in zip(v, w))


def lin(v, x, w, y):
    return tuple(a * x + b * y for a, b in zip(v, w))


def cross(v, w):
    return tuple(v[i - 2] * w[i - 1] - v[i - 1] * w[i - 2] for i in range(3))


def bracket(L, R):
    """Twice the E(3|6) bracket for waves of species X <= A <= O."""
    i, p, l, u = L
    j, q, r, v = R
    h = lin(p, 1, q, 1)
    if i == "X":
        k = 2 * dot(l, q)
        if j == "X":
            yield j, h, lin(r, k, l, -2 * dot(r, p)), ()
        elif j == "A":
            yield j, h, lin(r, k, r, 0), ()
        else:
            yield j, h, lin(r, k - dot(l, p), p, 2 * dot(l, r)), v
    elif i == "A":
        a, b, c = l
        if j == "A":
            e, f, g = r
            yield (
                j,
                h,
                (2 * (b * g - c * f), 4 * (a * f - b * e), 4 * (c * e - a * g)),
                (),
            )
        else:
            yield j, h, r, (2 * (a * v[0] + b * v[1]), 2 * (c * v[0] - a * v[1]))
    else:
        z = cross(l, r)
        a, b = u
        c, d = v
        yield "X", h, lin(z, -2 * (a * d - b * c), z, 0), ()
        yield (
            "A",
            h,
            lin((-a * d - b * c, 2 * a * c, -2 * b * d), dot(q, z) - dot(p, z), z, 0),
            (),
        )


def vector(v, u=()):
    if u:
        return tuple(g * e for g in v for e in u)
    return v


@cache
def adjoint(w, k):
    """8 ad(w) on momentum k/4. Constant and first derivative parts separately."""
    i, p, v, u = w
    cols = []
    for j, r, t in BASIS:
        left = (i, tuple(4 * x for x in p), v, u)
        right = (j, k, r, t)
        sign = 1 if "XAO".index(i) <= "XAO".index(j) else -1
        col = [0] * 12
        for a, _, b, s in bracket(*((left, right) if sign == 1 else (right, left))):
            # X-inputs are first order. In O,O only the current is first order.
            derivative = "X" in (i, j) or (i == j == "O" and a == "A")
            scale = sign if derivative else 4 * sign
            pos = "XAO".index(a) * 3
            vec = vector(b, s)
            col[pos : pos + len(vec)] = [scale * x for x in vec]
        cols.append(col)
    return fmpz_mat(cols).transpose()


@cache
def tensor(w, k):
    """8 times the unary tensor action, incoming momentum k/4."""
    t, p, x, u = w
    M = [[0] * 6 for _ in range(6)]
    if t == "A":
        r, s, m = x
        M[0][:2] = [8 * r, 8 * s]
        M[1][:2] = [8 * m, -8 * r]
    elif t == "X":
        b = 8 * dot(p, x)
        a = 2 * dot(k, x)
        M[0][0] = M[1][1] = a + b // 2
        for i in range(2, 6):
            M[i][i] = a + b
        for i in range(3):
            for j in range(3):
                M[2 + i][2 + j] -= 8 * x[i] * p[j]
    else:
        y = cross(lin(k, 1, p, 4), x)
        for i in range(3):
            M[2 + i][0] = 2 * y[i] * u[1]
            M[2 + i][1] = -2 * y[i] * u[0]
            for j in range(2):
                M[j][2 + i] = 8 * u[j] * x[i]
    return fmpz_mat(M)


def powers(degree, n=4):
    if n == 1:
        yield (degree,)
        return
    for k in range(degree + 1):
        for w in powers(degree - k, n - 1):
            yield (k,) + w


def rule():
    nodes = list(powers(4))

    def moment(e):
        return fmpq(
            4 ** sum(e) * 6 * prod(factorial(i) for i in e), factorial(3 + sum(e))
        )

    def monomial(v, e):
        return prod(a**b for a, b in zip(v, e))

    matrix = fmpq_mat([[monomial(v, e) for v in nodes] for e in nodes])
    W = matrix.solve(fmpq_mat([[moment(e)] for e in nodes])).entries()
    count = 0
    for i in range(5):
        for e in powers(i):
            assert sum(w * monomial(v, e) for w, v in zip(W, nodes)) == moment(e)
            count += 1
    assert count == 70 and len(nodes) == 35
    return tuple(zip(nodes, W))


NODES = rule()


@cache
def paths(momenta):
    out = []
    for tail in permutations((1, 2, 3)):
        order = (0, *tail)
        shifts = []
        p = (0, 0, 0)
        for i in order:
            shifts.append(p)
            p = lin(p, 1, momenta[i], 1)
        assert p == (0, 0, 0)
        terms = []
        for point, weight in NODES:
            mean = tuple(dot(v, point) for v in zip(*shifts))
            terms.append((tuple(lin(s, 4, mean, -1) for s in shifts), weight))
        out.append((order, terms))
    return out


def wheel(waves, ghost=False):
    """Coefficient after removing (2 pi i)^(-3), with the ghost shift included."""
    momenta = tuple(w[1] for w in waves)
    det = dot(cross(*momenta[:2]), momenta[2])
    if not det:
        return fmpq(0)
    vertex, parity = (
        (adjoint, (1,) * 6 + (-1,) * 6) if ghost else (tensor, (1, 1, -1, -1, -1, 1))
    )
    total = fmpq(0)
    for order, terms in paths(momenta):
        odd = [i for i in reversed(order) if waves[i][0] == "O"]
        sign = (-1) ** sum(i > j for i, j in combinations(odd, 2))
        for momenta4, weight in terms:
            m0, m1, m2, m3 = (vertex(waves[i], q) for i, q in zip(order, momenta4))
            m = m3 * m2 * m1 * m0
            total += sign * weight * sum(s * int(m[i, i]) for i, s in enumerate(parity))
    return det * total * (-1 if ghost else fmpq(1, 2)) / (6 * 8**4)


def differential(waves):
    for i, j in combinations(range(len(waves)), 2):
        others = [r for r in range(len(waves)) if r not in (i, j)]
        crossings = sum(
            r < a and (waves[a][0] != "O" or waves[r][0] != "O")
            for a in (i, j)
            for r in others
        )
        for merged in bracket(waves[i], waves[j]):
            yield (i, j), (-1) ** crossings, (merged, *(waves[r] for r in others))


def check_sign():
    w = tuple(("A", e, E[0], ()) for e in E) + (
        ("O", (0, 0, 0), E[0], SPIN[0]),
        ("O", MOMENTA[-1], E[1], SPIN[1]),
    )
    good = bad = 0
    for pair, s, t in differential(w):
        val = s * wheel(t) / 2
        if val:
            print("d tensor", pair, t[0][0], val)
        good += val
        bad += val * (-1 if sum(z[0] == "O" for z in t) == 2 else 1)
    print("Ward residual, reversed word / forward word", good, bad)
    assert good == 0 and bad == -1


def frame():
    data = Path("ward/frame.in").read_text().splitlines()
    count = {}
    for line in data:
        x, a, o, *values = map(int, line.split())
        p, q, b, c = values[4:]
        kinds = (0,) * x + (1,) * a + (2,) * o
        w = tuple(
            (tag, mom, v, s)
            for (tag, v, s), mom in zip(
                (LETTERS[h][i] for h, i in zip(kinds, values[:4])), MOMENTA
            )
        )
        # Convert the independent lifts to the contraction convention.
        P = 3 * p + 12 * b - 24 * c
        Q = 3 * q + 3 * b - 6 * c
        t = wheel(w)
        g = wheel(w, True)
        assert 1152 * t == P - 4 * Q, (line, t)
        assert g == -26 * t, (line, t, g)
        n = count.setdefault((x, a, o), [0, 0])
        n[0] += 1
        n[1] += int(bool(t))
    for sector, h in count.items():
        print(sector, "components / nonzero", *h)
    assert len(data) == 1021
    print("tensor + ghost/26 = 0 on", len(data), "components")


if __name__ == "__main__":
    print("simplex nodes", len(NODES), "moments 70")
    check_sign()
    frame()
