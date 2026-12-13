"""Checks in the component convention of body.md, using only integer identities."""

from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
import json
from math import factorial

indices = range(11)
spinors = range(32)


def dual(i):
    return (i + 5) % 10 if i < 10 else 10


def pairing(i):
    return (-1) ** sum(j + 1 for j in range(5) if i & (1 << j))


def gamma(a, i):
    # The physical Clifford convention sigma = -1.
    if a == 10:
        return i, -((-1) ** i.bit_count())
    bit = 1 << (a % 5)
    if bool(i & bit) == (a < 5):
        return 0, 0
    return i ^ bit, (1 if a < 5 else 2) * (-1) ** (i & (bit - 1)).bit_count()


def sign(word):
    return (-1) ** sum(x > y for i, x in enumerate(word) for y in word[i + 1 :])


@lru_cache(None)
def blade(word, j):
    """Antisymmetrize by the first letter, including the factorial."""
    if not word:
        return j, 1
    terms = Counter()
    for k, x in enumerate(word):
        i, v = blade(word[:k] + word[k + 1 :], j)
        t, w = gamma(x, i)
        terms[t] += (-1) ** k * v * w
    nz = [(i, v) for i, v in terms.items() if v]
    if not nz:
        return 0, 0
    [(i, v)] = nz
    assert v % len(word) == 0
    return i, v // len(word)


@lru_cache(None)
def bilinear(a, word):
    """Symmetric coefficients in u^T B gamma_a gamma_[word] u. Omit a if None."""
    if len(set(word)) < len(word):
        return {}
    s = sign(word)
    w = tuple(sorted(word))
    result = Counter()
    for j in spinors:
        i, v = blade(w, j)
        if a is not None:
            i, c = gamma(a, i)
            v *= c
        if v:
            k = 31 - i
            result[tuple(sorted((k, j)))] += s * pairing(k) * v
    return {k: v for k, v in result.items() if v}


def clifford():
    for a, b, j in product(indices, indices, spinors):
        r = Counter()
        for x, y in [(a, b), (b, a)]:
            i, c = gamma(x, j)
            k, d = gamma(y, i)
            r[k] += c * d
        r[j] -= 2 * (dual(a) == b)
        assert not any(r.values())
        k, c = gamma(a, j)
        if c:
            i, d = gamma(a, 31 - k)
            assert i == 31 - j and pairing(k) * c + pairing(j) * d == 0
    for j in spinors:
        assert pairing(j) == -pairing(31 - j)
        assert blade(tuple(indices), j) == (j, 1)
    # M2 identity, equivalently tau of the (2,2) flux term.
    terms = []
    for b in indices:
        r = Counter()
        for a in indices:
            for i, c in bilinear(None, (dual(a),)).items():
                for j, d in bilinear(None, (a, b)).items():
                    r[tuple(sorted(i + j))] += c * d
        assert not any(r.values())
        terms.append(len(r))
    return dict(lower_volume=1, spinor_dimension=len(spinors), fierz_support=terms)


def curvature():
    # Compare both sides of 288 bar(u) gamma_a P_b u after dividing
    # contraction against one unit flux by 4!. The two right terms have
    # coefficients 1 and 24 * 2! / 4!. The left contraction has 8 * 3! / 4!.
    stats = Counter()
    for F in combinations(indices, 4):
        raised = tuple(map(dual, F))
        for a, b in product(indices, repeat=2):
            lhs = Counter(bilinear(a, (b,) + raised))
            if b in F:
                w = tuple(dual(i) for i in F if i != b)
                for m, t in bilinear(a, w).items():
                    lhs[m] -= 2 * (-1) ** F.index(b) * t
            six = bilinear(None, (a, b) + raised)
            two = {}
            if a != b and a in F and b in F:
                rest = tuple(i for i in F if i not in (a, b))
                c = 2 * sign((a, b) + rest)
                two = {
                    m: c * t for m, t in bilinear(None, tuple(map(dual, rest))).items()
                }
            lhs.subtract(six)
            lhs.subtract(two)
            assert not any(lhs.values())
            stats["entries"] += 1
            stats["six_nonempty"] += bool(six)
            stats["two_nonempty"] += bool(two)
            stats["both_nonempty"] += bool(six and two)
    return dict(stats)


# Exterior polynomials. Positive labels are odd, negative labels commute.
def monomial(*factors):
    odd = tuple(x for x in factors if x > 0)
    if len(odd) != len(set(odd)):
        return (), 0
    return tuple(sorted(factors)), sign(odd)


def add_bilinear(result, coeff, prefix, left, right):
    """Off-diagonal symmetric matrix unit. Arguments are sums of monomials."""
    for j in (0, 1):
        for l, r in product(left[j], right[1 - j]):
            term, s = monomial(*prefix, *l, *r)
            if s:
                result[term] += coeff * s


def exterior():
    # Four independent odd q's, odd gravitino, commuting parameter and jets.
    # By polarization and relabeling this tests arbitrary symmetric spin
    # bilinears and arbitrary antisymmetric world pairs.
    M = range(4)
    q = [1 + i for i in M]
    psi = [[[(5 + 2 * i + j,)] for j in (0, 1)] for i in M]
    u = [[(-1 - j,)] for j in (0, 1)]
    du = [[[(-3 - 2 * i - j,)] for j in (0, 1)] for i in M]
    S = [u[j] + [(q[i], *psi[i][j][0]) for i in M] for j in (0, 1)]
    torsion = Counter()
    add_bilinear(torsion, -1, (), S, S)
    support = len(torsion)
    add_bilinear(torsion, 1, (), u, u)
    for i in M:
        add_bilinear(torsion, 2, (q[i],), u, psi[i])
        for j in M:
            add_bilinear(torsion, -1, (q[i], q[j]), psi[i], psi[j])
    assert not any(torsion.values())

    # Normalize the fermion terms in G by 16/i. The coefficient of the
    # hatted correction is 16*(3/2)/4!, that of -delta C is 16*(3/4)/3!.
    assert 16 * Fraction(3, 2) == factorial(4)
    assert 16 * Fraction(3, 4) == 2 * factorial(3)
    counts = []
    for x, y in combinations(M, 2):
        flux = Counter()
        jets = Counter()
        for a, b, e in ((x, y, 1), (y, x, -1)):
            t = (q[a], q[b])
            add_bilinear(flux, e, t, S, S)
            add_bilinear(flux, -e, t, u, u)
            for i in M:
                add_bilinear(flux, -2 * e, (*t, q[i]), u, psi[i])
                # D on the q^2 and q^3 terms, keeping only derivatives of u.
                add_bilinear(jets, 2 * e, (*t, q[i]), du[i], u)
                add_bilinear(jets, -2 * e, (*t, q[i]), u, du[i])
                for j in M:
                    add_bilinear(flux, e, (q[i], *t, q[j]), psi[i], psi[j])
                    add_bilinear(jets, -2 * e, (*t, q[i], q[j]), du[j], psi[i])
                    # Derivative of u from sG = d(delta C) on components.
                    add_bilinear(jets, -2 * e, (q[j], *t, q[i]), du[j], psi[i])
        assert not any(flux.values()) and not any(jets.values())
        counts.append([len(flux), len(jets)])
    return dict(torsion_support=support, flux_parameter_support=counts)


def normalization():
    cubic = Fraction(-factorial(3) * factorial(4) ** 2, 144**2)
    # Coefficients in order tr R^4, (tr R^2)^2 with (2 pi)^(-4) removed.
    correction = [Fraction(-2, 8 * 48), (Fraction(1, 8) - Fraction(1, 16)) / 48]
    assert cubic == Fraction(-1, 6)
    assert correction == [Fraction(-1, 192), Fraction(1, 768)]
    return dict(
        cubic=str(cubic),
        beta=list(map(str, correction)),
        ghost_curvature=list(map(str, (Fraction(1, 4 * 288), Fraction(24, 4 * 288)))),
    )


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                clifford=clifford(),
                curvature=curvature(),
                exterior=exterior(),
                normalization=normalization(),
            ),
            indent=2,
        )
    )
