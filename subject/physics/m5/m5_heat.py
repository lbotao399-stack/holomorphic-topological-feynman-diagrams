"""Signed independent replay by Codex M5 heat reviewer, 2026-12-20.

Run python3 -B m5_heat.py, standard library only. Matrices have integer entries.
A wave is (tag, momentum, coefficient, doublet). X coefficients are vectors,
A coefficients (r,s,t) denote [[r,s],[t,-r]], O coefficients are covectors.
No scratch files are read. The common heat factor (2 pi i)^(-3) is omitted.
"""

from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, permutations, product
from math import factorial, prod
from random import Random

if not __debug__:
    raise RuntimeError("Assertions must be enabled")
Z = (0, 0, 0)
P = ((1, 0, 0), (0, 1, 0), (0, 0, 1), (-1, -1, -1))
S = ((1, 0), (0, 1))
BASIS = {
    tag: tuple((v, u) for v in P[:3] for u in (S if tag == "O" else ((),)))
    for tag in "XAO"
}
SECTORS = ("AAAA", "XXAA", "XXXX", "AAOO", "XAOO", "XXOO", "OOOO")


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def mul(c, x):
    return tuple(c * v for v in x)


def sub(x, y):
    return add(x, mul(-1, y))


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def wedge(x, y):
    return tuple(x[i - 2] * y[i - 1] - x[i - 1] * y[i - 2] for i in range(3))


def skew(x, y):
    return x[0] * y[1] - x[1] * y[0]


def act(x, u):
    return (x[0] * u[0] + x[1] * u[1], x[2] * u[0] - x[0] * u[1])


def parity(w):
    return int(w[0] == "O")


def odd_count(t):
    return sum(map(parity, t))


def koszul(order, t):
    return (-1) ** sum(
        parity(t[i]) * parity(t[j]) for i, j in combinations(order, 2) if i > j
    )


def bracket2(a, b, d=1):
    """Twice d times the unsuspended bracket, input momenta scaled by d."""
    g, p, x, u = a
    h, q, y, v = b
    r = add(p, q)
    if "XAO".index(g) > "XAO".index(h):
        for tag, r, c, w in bracket2(b, a, d):
            yield tag, r, mul(-1, c), w
    elif g == "X":
        z = mul(2 * dot(q, x), y)
        if h == "X":
            z = sub(z, mul(2 * dot(p, y), x))
        if h == "O":
            z = add(sub(z, mul(dot(p, x), y)), mul(2 * dot(y, x), p))
        yield h, r, z, v
    elif g == "A" and h == "A":
        e, f = act(x, (y[0], y[2])), act(y, (x[0], x[2]))
        i, j = act(x, (y[1], -y[0])), act(y, (x[1], -x[0]))
        yield h, r, mul(2 * d, (e[0] - f[0], i[0] - j[0], e[1] - f[1])), ()
    elif g == "A":
        yield h, r, y, mul(2 * d, act(x, v))
    else:
        z = wedge(x, y)
        yield "X", r, mul(-2 * d * skew(u, v), z), ()
        sym = (-u[0] * v[1] - v[0] * u[1], 2 * u[0] * v[0], -2 * u[1] * v[1])
        yield "A", r, mul(dot(sub(q, p), z), sym), ()


# Matrices are sparse maps (row,column) -> entry.
def tidy(m):
    return {ij: x for ij, x in m.items() if x}


def combine(*scaled):
    z = {}
    for a, m in scaled:
        for ij, v in m.items():
            z[ij] = z.get(ij, 0) + a * v
    return tidy(z)


def mm(a, b):
    z = {}
    for (i, k), v in a.items():
        for (p, j), w in b.items():
            if k == p:
                z[i, j] = z.get((i, j), 0) + v * w
    return tidy(z)


def D(k):
    return tidy({(5, 2 + j): v for j, v in enumerate(k)})


def H(x):
    return tidy({(2 + j, 5): v for j, v in enumerate(x)})


def dh(k, out, x):
    return combine((1, mm(D(out), H(x))), (1, mm(H(x), D(k))))


@lru_cache(8192)
def tensor(w, k, d=1, resolved=False):
    """2d times the Hamiltonian action. k is d times incoming momentum."""
    tag, p, x, u = w
    out = add(k, mul(d, p))
    m = {}
    if tag == "X":
        m[0, 0] = m[1, 1] = dot(k, x) + dot(out, x)
        for j, b in enumerate(P[:3]):
            for i, y in enumerate(wedge(out, wedge(b, x))):
                m[2 + i, 2 + j] = 2 * y
        if resolved:
            return combine((1, m), (2, dh(k, out, x)))
    elif tag == "A":
        m[0, 0], m[0, 1], m[1, 0], m[1, 1] = mul(2 * d, (*x, -x[0]))
    else:
        for i, y in enumerate(wedge(out, x)):
            m[2 + i, 0], m[2 + i, 1] = 2 * y * u[1], -2 * y * u[0]
            m[0, 2 + i], m[1, 2 + i] = mul(2 * d * x[i], u)
    return tidy(m)


@lru_cache(8192)
def adjoint(w, k, d=1):
    """2d times the unshifted adjoint action at the same momentum."""
    tag, p, x, u = w
    a = (tag, mul(d, p), x, u)
    m = {}
    j = 0
    for typ, options in BASIS.items():
        for y, v in options:
            for h, _, z, s in bracket2(a, (typ, k, y, v), d):
                i0 = {"X": 0, "A": 3, "O": 6}[h]
                col = z if h != "O" else tuple(c * t for c in z for t in s)
                for i, entry in enumerate(col):
                    if entry:
                        m[i0 + i, j] = entry
            j += 1
    return m


def sample(rng, tags):
    def vec(n):
        return tuple(rng.randrange(-3, 4) for _ in range(n))

    p = [vec(3) for _ in tags[1:]]
    p.append(tuple(-sum(c) for c in zip(*p)))
    return tuple((g, q, vec(3), vec(2) if g == "O" else ()) for g, q in zip(tags, p))


def check_brackets():
    # Both audit batches. The second covers all six unordered types.
    for tags, n in (("XAOO", 85), ("XXAAOO", 90)):
        pairs = (
            tuple(combinations(range(4), 2))
            if len(tags) == 4
            else ((0, 1), (0, 2), (0, 4), (2, 3), (2, 4), (4, 5))
        )
        rng = Random(316)
        failures = 0
        for _ in range(100):
            k = tuple(rng.randint(-2, 2) for _ in range(3))
            for i, j in pairs:
                t = sample(rng, tags)
                a, b = t[i], t[j]
                mid = add(k, a[1])
                mid2 = add(k, b[1])
                end = add(mid, b[1])
                minus = -((-1) ** (parity(a) * parity(b)))
                for kind in ("tensor", "adjoint"):
                    R = (
                        adjoint
                        if kind == "adjoint"
                        else lambda w, k: tensor(w, k, 1, True)
                    )
                    A = R(a, k)
                    B = R(b, k)
                    if kind == "tensor":
                        assert mm(D(mid), A) == combine(
                            ((-1) ** parity(a), mm(A, D(k)))
                        )
                    terms = [(1, mm(R(a, mid2), B)), (minus, mm(R(b, mid), A))]
                    correction = {}
                    for c in bracket2(a, b):
                        terms.append((-1, R(c, k)))
                        if kind == "tensor" and c[0] == "X" and parity(a) * parity(b):
                            correction = combine((-2, dh(k, end, c[2])))
                    defect = combine(*terms)
                    assert defect == correction
                    failures += bool(defect)
        assert failures == n
        print(
            tags,
            "600 tensor homotopy identities, 600 adjoint identities, strict tensor failures",
            n,
        )


# Newton-Cotes weights at the degree-four barycentric grid, denominator 420.
WEIGHTS = {
    (0, 0, 0, 4): -5,
    (0, 0, 1, 3): 16,
    (0, 0, 2, 2): -12,
    (0, 1, 1, 2): 16,
    (1, 1, 1, 1): 128,
}
RULE = tuple(
    (s, WEIGHTS[tuple(sorted(s))]) for s in product(range(5), repeat=4) if sum(s) == 4
)


def check_rule():
    n = 0
    for a in product(range(5), repeat=4):
        if sum(a) > 4:
            continue
        obs = sum(weight * prod(x**i for x, i in zip(s, a)) for s, weight in RULE)
        assert obs * factorial(sum(a) + 3) == 420 * 4 ** sum(a) * 6 * prod(
            map(factorial, a)
        )
        n += 1
    assert n == 70 and len(RULE) == 35
    print("all 70 moments through degree 4, 35 nodes, denominator 420")


def shifts_in_trace_order(t, order):
    # Outgoing edge i has momentum k-S_i, incoming edge i has k-S_{i+1}.
    S = [Z]
    for i in order:
        S.append(add(S[-1], t[i][1]))
    assert S[-1] == Z
    return S


def sign_row(i, ghost):
    if ghost:
        return 1 if i < 6 else -1
    return -1 if 2 <= i < 5 else 1


def trace_product(a, b, ghost):
    return sum(sign_row(i, ghost) * v * b.get((j, i), 0) for (i, j), v in a.items())


@lru_cache(32768)
def pair(a, k, b, h, ghost):
    op = adjoint if ghost else tensor
    return mm(op(a, k, 4), op(b, h, 4))


def wheel(t, ghost=False, traversal=False):
    """Six trace orders, exact degree-four quadrature."""
    det = dot(wedge(t[0][1], t[1][1]), t[2][1])
    if not det:
        return Q(0)
    total = 0
    for tail in permutations((1, 2, 3)):
        order = (0, *tail)
        sign = koszul(order[::-1] if traversal else order, t)
        shifts = shifts_in_trace_order(t, order)
        waves = [t[i] for i in order]
        for s, weight in RULE:
            mean = tuple(dot(v, s) for v in zip(*shifts[:-1]))
            k = [sub(mean, mul(4, h)) for h in shifts[1:]]
            left = pair(waves[0], k[0], waves[1], k[1], ghost)
            if left:
                right = pair(waves[2], k[2], waves[3], k[3], ghost)
                total += sign * weight * trace_product(left, right, ghost)
    return Q(det * total, (1 if ghost else 2) * 6 * 8**4 * 420)


def expanded(t):
    """Independent 4^4 expansion at the simplex vertices in each trace order."""
    det = dot(wedge(t[0][1], t[1][1]), t[2][1])
    total = 0
    for tail in permutations((1, 2, 3)):
        order = (0, *tail)
        shifts = shifts_in_trace_order(t, order)
        choices = [
            [tensor(t[i], sub(h, s)) for h in shifts[:-1]]
            for i, s in zip(order, shifts[1:])
        ]
        for mult in product(range(4), repeat=4):
            a, b, c, d = (v[j] for v, j in zip(choices, mult))
            total += (
                koszul(order, t)
                * trace_product(mm(a, b), mm(c, d), False)
                * prod(factorial(mult.count(i)) for i in range(4))
            )
    return Q(det * total, 2 * 6 * 2**4 * 840)


def check_examples():
    rng = Random(395)
    for sector in SECTORS:
        while True:
            t = sample(rng, sector)
            y = wheel(t)
            if y:
                break
        assert expanded(t) == y and wheel(t, ghost=True) == 26 * y
        print(sector, "direct tensor", y, "unshifted adjoint", 26 * y)
        for tail in permutations((1, 2, 3)):
            for k in [Z, (1, 2, 3)]:
                M = N = {(i, i): 1 for i in range(6)}
                for i in (0, *tail):
                    M = mm(tensor(t[i], k), M)
                    N = mm(tensor(t[i], k, 1, True), N)
                    k = add(k, t[i][1])
                assert (
                    sum(
                        sign_row(r, False) * (M.get((r, r), 0) - N.get((r, r), 0))
                        for r in range(6)
                    )
                    == 0
                )
    print("84 Hamiltonian versus resolved traces")
    cartan = tuple(("A", p, P[0], ()) for p in P)
    assert wheel(cartan) == 1 and wheel(cartan, ghost=True) == 26
    print("Cartan tensor +1, shifted ghost -26")


def check_ce():
    t = tuple(("A", q, P[0], ()) for q in P[:3]) + (
        ("O", Z, P[0], S[0]),
        ("O", P[3], P[1], S[1]),
    )
    terms = {}
    raw = 0
    for i, j in combinations(range(5), 2):
        rem = tuple(k for k in range(5) if k not in (i, j))
        s = (-1) ** (i + j - 1) * koszul((i, j, *rem), t)
        for b in bracket2(t[i], t[j]):
            w = (b, *(t[h] for h in rem))
            v = wheel(w) * s / 2
            assert expanded(w) * s / 2 == v
            if v:
                terms[i, j, b[0]] = v
            raw += wheel(w, traversal=True) * s / 2
    print(
        "CE",
        [(k, str(v)) for k, v in terms.items()],
        "sum",
        sum(terms.values()),
        "traversal",
        raw,
    )
    assert terms == {
        (0, 3, "O"): Q(1, 8),
        (1, 3, "O"): Q(1, 8),
        (2, 3, "O"): Q(1, 4),
        (3, 4, "A"): Q(-1, 2),
    }
    assert sum(terms.values()) == 0 and raw == -1


def check_all_components():
    # An independent momentum triple can be sent to the three coordinate
    # covectors by GL(3). The dependent case vanishes by the determinant.
    # Labels within each slot all range over a basis. No interpolation.
    n = 0
    for sec in (*SECTORS, "XAAA", "XXXA"):
        count = nonzero = 0
        for indices in product(*(BASIS[tag] for tag in sec)):
            t = tuple((tag, p, x, u) for tag, p, (x, u) in zip(sec, P, indices))
            val = wheel(t)
            assert wheel(t, ghost=True) == 26 * val
            count += 1
            nonzero += bool(val)
        print(sec, "all basis components", count, "nonzero", nonzero, flush=True)
        n += count
    assert n == 2673
    print("all 2673 basis components PASS")


if __name__ == "__main__":
    check_brackets()
    check_rule()
    check_examples()
    check_ce()
    check_all_components()
