"""Compare ordered bulk Hamiltonians and the odd substitution of the D3 superfield."""

from collections import Counter
from functools import cache
from hashlib import sha256
from json import dumps
from itertools import product

# Exterior order: tangent vectors, normal vectors, shift parameters, tangent one-forms,
# three odd coefficients. The last formal generator is the differentiation variable.
v = (0, 1)
theta = (2, 3, 4)
rho = (5, 6, 7)
h = (8, 9)
eps = 13


def atom(i):
    return {1 << i: 1}


@cache
def sign(i, j):
    if i & j:
        return 0
    d = 0
    while i:
        a = i & -i
        i -= a
        d += (j & (a - 1)).bit_count()
    return (-1) ** d


def add(*factors):
    z = {}
    for f in factors:
        for m, c in f.items():
            z[m] = z.get(m, 0) + c
    return {m: c for m, c in z.items() if c}


def scale(c, f):
    return {m: a * c for m, a in f.items() if a * c}


def mul2(f, g):
    z = {}
    for i, x in f.items():
        for j, y in g.items():
            if i & j:
                continue
            z[i | j] = z.get(i | j, 0) + sign(i, j) * x * y
    return {m: c for m, c in z.items() if c}


def mul(*args):
    f = {0: 1}
    for g in args:
        f = mul2(f, g)
    return f


def diff(i, f):
    a = 1 << i
    return {m - a: (-1) ** (m & (a - 1)).bit_count() * c for m, c in f.items() if m & a}


def entries():
    return product(range(2), repeat=2)


def matrix(f):
    return [[f(i, j) for j in range(2)] for i in range(2)]


def multiplication(X, Y):
    return matrix(lambda i, j: add(*(mul2(X[i][k], Y[k][j]) for k in range(2))))


def matsum(*Xs):
    return matrix(lambda i, j: add(*(X[i][j] for X in Xs)))


def field(seed):
    def entry(i, j, t, S):
        r = 1 + S + 8 * t + 24 * (i + 2 * j)
        c = (r * r + 5 * r * seed + 3 * i - j + 7) % 13 - 6
        if S.bit_count() % 2:
            return scale(c, {0: 1})
        return add(
            *(
                scale(c * (2 * k + 1) + ((r + seed * k) % 9) - 4, atom(10 + k))
                for k in range(3)
            )
        )

    return {
        (t, S): matrix(lambda i, j: entry(i, j, t, S))
        for t in range(3)
        for S in range(8)
    }


def evaluate(C, t, odd):
    def monomial(S):
        return mul(*(odd[i] for i in range(3) if S >> i & 1))

    return matrix(
        lambda i, j: add(*(mul(monomial(S), C[t, S][i][j]) for S in range(8)))
    )


def boundary(C, u):
    # C(x=eps*h,theta=rho+eps*u) is affine in eps by exterior nilpotence.
    shift = [add(atom(rho[i]), scale(u[i], atom(eps))) for i in range(3)]
    polynomials = [evaluate(C, j, shift) for j in range(3)]

    def entry(i, j):
        g = polynomials[0][i][j]
        for a in range(2):
            g = add(g, mul(atom(eps), atom(h[a]), polynomials[a + 1][i][j]))
        return diff(eps, g)

    return matrix(entry)


def angular(C, u):
    superfield = [evaluate(C, j, [atom(i) for i in theta]) for j in range(3)]
    # Normal holomorphic derivatives are evaluated on the exponential residue.
    normal = matrix(
        lambda i, j: add(
            *(scale(u[k], diff(theta[k], superfield[0][i][j])) for k in range(3))
        )
    )

    def action(X):
        terms = [multiplication(normal, X)]
        for a in range(2):
            dX = matrix(lambda i, j: scale(-1, diff(v[a], X[i][j])))
            terms.append(multiplication(superfield[a + 1], dX))
        return matsum(*terms)

    return action


def link(f):
    R = mul(*(add({0: 1}, mul(atom(h[i]), atom(v[i]))) for i in range(2)))
    T = mul(*(add(atom(theta[i]), scale(-1, atom(rho[i]))) for i in range(3)))
    g = mul(T, R, f)
    # Extract the five top generators in orientation order.
    return {m - 31: c for m, c in g.items() if m & 31 == 31}


def basis():
    images = set()
    for m in range(32):
        tangent = [{0: -1}, {1 << h[1]: -1}, {1 << h[0]: 1}, {0: 1}][m & 3]
        if not m & 3:
            tangent = scale(-1, mul(atom(h[0]), atom(h[1])))
        expected = mul(tangent, {(m & 28) << 3: 1})
        measured = link({m: 1})
        assert measured == expected
        images.add(next(iter(measured)))
    assert len(images) == 32
    return len(images)


def comparison(seed, u, order):
    C = field(seed)
    B = boundary(C, u)
    apply = angular(C, u)
    Y = matrix(lambda i, j: {0: 1} if i == j else {})
    X = matrix(lambda i, j: {3: 1} if i == j else {})
    digest = sha256()
    counts = []
    for p in range(1, order + 1):
        X = apply(X)
        Y = multiplication(B, Y)
        for i, j in entries():
            assert all(m & 31 != 31 for m in X[i][j])
            assert link(X[i][j]) == Y[i][j]
        answer = add(Y[0][0], Y[1][1])
        digest.update(dumps(sorted(answer.items())).encode())
        counts.append(len(answer))
    return dict(seed=seed, u=u, coefficients=counts, digest=digest.hexdigest())


def slots():
    # F has normal barred degree two. R carries tangent vectors only.
    # T has normal vectors and one normal + both tangent barred entries.
    checked = 0
    for F, R, T in product(range(31), range(4), range(8)):
        if ((F >> 2) | T) != 7:
            continue
        degree = 5 + F.bit_count() + R.bit_count() + T.bit_count()
        assert degree > 10 - 4
        assert 5 + 2 + 4 > 2 * 5
        checked += 1
    # For the angular equation sum over all primary input and test ranks.
    # States are (union of normal vector bits, total degree).
    counts = Counter({(0, 0): 1})
    totals = []
    for m in range(1, 7):
        nxt = Counter()
        for (mask, degree), n in counts.items():
            for F in range(31):
                nxt[mask | (F >> 2), degree + 2 + F.bit_count()] += n
        counts = nxt
        total = 0
        for (mask, degree), n in counts.items():
            for F, j in product(range(31), range(8)):
                if (mask | (F >> 2)) != 7:
                    continue
                d = degree + F.bit_count() + j.bit_count() + 2
                assert d > 2 * m + 6 - 2
                total += n
        totals.append(total)
    return dict(three_slot_tests=checked, angular_tuples=totals)


if __name__ == "__main__":
    print(
        dumps(
            dict(
                exterior=basis(),
                raw=[
                    comparison(i + 1, u, 8)
                    for i, u in enumerate(
                        ((1, 0, 0), (0, 1, -2), (1, 3, -2), (2, -1, 5))
                    )
                ],
                counts=slots(),
            ),
            indent=2,
        )
    )
