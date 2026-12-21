"""Integral K3 x K3 Chern-Simons levels, including the lattice outside the
transcendental planes. Table labels [a b c] as in hep-th/0506014.
"""

from collections import Counter, defaultdict
from itertools import product
from math import gcd, isqrt

from flint import fmpz_mat


def disc(Q):
    a, b, c = Q
    return 4 * a * c - b * b


def forms(limit):
    for c in range(1, isqrt(limit // 3) + 1):
        for a in range(c, limit // (3 * c) + 1):
            for b in range(0 if a == c else -c, c + 1):
                if disc((a, b, c)) <= limit:
                    yield a, b, c


def form(Q, v, w):
    a, b, c = Q
    i, j = v
    k, h = w
    return 2 * a * i * k + b * (i * h + j * k) + 2 * c * j * h


def matrices(Q, R, q):
    bound = isqrt(q)
    rows = list(product(range(-bound, bound + 1), repeat=2))
    a, b, c = Q
    D = disc(Q)
    first = [v for v in rows if D * form(R, v, v) == 2 * q * c]
    second = [v for v in rows if D * form(R, v, v) == 2 * q * a]
    return {
        v + w
        for v, w in product(first, second)
        if D * form(R, v, w) == -q * b and v[0] * w[1] > v[1] * w[0]
    }


def periods(Q, R, q):
    # Recover the imaginary part of gamma from the two first-row entries
    # and test the other two via the complex-period expansion.
    D, E = disc(Q), disc(R)
    _a, b, c = Q
    d, e, f = R
    sol = set()
    bound = isqrt(2 * q * c // D)
    for x, u in product(range(-bound, bound + 1), repeat=2):
        if (d * x * x + e * x * u + f * u * u) * D != q * c:
            continue
        y = 2 * f * u + e * x
        v = -b * x * E - y * isqrt(D * E)
        w = -b * u * E + (e * u + 2 * d * x) * isqrt(D * E)
        denom = 2 * c * E
        if v % denom == 0 and w % denom == 0:
            sol.add((x, u, v // denom, w // denom))
    return sol


def gram(Q):
    a, b, c = Q
    return fmpz_mat([[2 * a, b], [b, 2 * c]])


def embedding(Q):
    # p=e1+a f1 and q=b f1+e2+c f2 in the two hyperbolic planes.
    a, b, c = Q
    return fmpz_mat([[1, 0], [a, b], [0, 1], [0, c]])


def intersection():
    H = fmpz_mat(22, 22)
    for i in range(0, 6, 2):
        H[i, i + 1] = H[i + 1, i] = 1
    for shift in (6, 14):
        for i in range(8):
            H[shift + i, shift + i] = -2
        for i, j in [*((k, k + 1) for k in range(6)), (2, 7)]:
            H[shift + i, shift + j] = H[shift + j, shift + i] = 1
    assert H.det() == -1
    return H


H = intersection()


def pairing(Q):
    I = fmpz_mat(22, 2)
    e = embedding(Q)
    for i, j in product(range(4), range(2)):
        I[i, j] = e[i, j]
    assert I.transpose() * H * I == gram(Q)
    return H * I


def full_levels(Q, R, q, coeff):
    A, B = gram(Q), gram(R)
    N = fmpz_mat(2, 2, coeff)
    assert N * B * N.transpose() * A == q * fmpz_mat([[1, 0], [0, 1]])
    assert N.det() * isqrt(disc(Q) * disc(R)) == q
    # Exact spectrum of the massive modes after the two kinetic metrics.
    C = fmpz_mat(4, 4)
    for i, j in product(range(2), repeat=2):
        C[i, j + 2] = -(N * B)[i, j]
        C[i + 2, j] = -(N.transpose() * A)[i, j]
    assert list(C.charpoly()) == [q * q, 0, -2 * q, 0, 1]
    # Full integral pairing, not just the period sublattices.
    K = fmpz_mat(44, 44)
    off = -pairing(Q) * N * pairing(R).transpose()
    for i, j in product(range(22), repeat=2):
        K[i, 22 + j] = K[22 + j, i] = off[i, j]
    S = K.snf()
    d1 = gcd(*coeff)
    d2 = int(N.det()) // d1
    assert d2 % d1 == 0
    assert [S[i, i] for i in range(44)] == [d1, d1, d2, d2] + [0] * 40
    return d1, d2


def conjugate(t):
    a, b, c = t
    return a, -b if a != c else b, c


def catalog(A, B):
    return max(
        tuple(sorted((A, B), reverse=True)),
        tuple(sorted((conjugate(A), conjugate(B)), reverse=True)),
    )


def boundary(t):
    a, b, c = t
    return a, abs(b) if abs(b) == c else b, c


def shear(Q, R, q):
    assert R[1] == -R[2]
    P = fmpz_mat([[1, 0], [1, 1]])
    assert P.transpose() * gram(R) * P == gram(boundary(R))
    inverse_t = fmpz_mat([[1, -1], [0, 1]])
    assert P * inverse_t.transpose() == fmpz_mat([[1, 0], [0, 1]])
    before = matrices(Q, R, q)
    after = matrices(Q, boundary(R), q)
    transformed = {
        tuple(int(x) for x in (fmpz_mat(2, 2, n) * inverse_t).entries()) for n in before
    }
    assert transformed == after and len(before) == len(after)


def census():
    result = defaultdict(set)
    total = 0
    for q in range(1, 25):
        fs = list(forms(q * q // 3))
        for i, Q in enumerate(fs):
            for R in fs[i:]:
                D = disc(Q) * disc(R)
                if q * q % D or isqrt(D) ** 2 != D:
                    continue
                sol = matrices(Q, R, q)
                assert sol == periods(Q, R, q)
                for coeff in sorted(sol):
                    total += 1
                    result[q, catalog(Q, R)].add(full_levels(Q, R, q, coeff))
    print("two period tests, full 44 by 44 Smith forms, four nonzero masses", total)
    assert len(result) == 66 and all(len(v) == 1 for v in result.values())
    counts = Counter()
    reduced = defaultdict(set)
    print("flux  first  second  d1 d2  matrices in this basis  identification")
    for (q, (Q, R)), ds in sorted(result.items(), reverse=True):
        (d,) = ds
        n = len(matrices(Q, R, q))
        assert n
        if q == 24:
            counts[d] += 1
        reduced[q, catalog(boundary(Q), boundary(R))].add(d)
        if R[1] < 0:
            shear(Q, R, q)
        print(q, Q, R, *d, n, "shear" if R[1] < 0 else "keep")
    assert len(reduced) == 56 and all(len(v) == 1 for v in reduced.values())
    assert counts == {(1, 1): 8, (1, 2): 3, (1, 3): 1, (2, 2): 1}
    print("charge 24", dict(sorted(counts.items())))
    print(
        "after boundary identifications",
        len(reduced),
        dict(sorted(Counter(d for ds in reduced.values() for d in ds).items())),
    )


if __name__ == "__main__":
    census()
