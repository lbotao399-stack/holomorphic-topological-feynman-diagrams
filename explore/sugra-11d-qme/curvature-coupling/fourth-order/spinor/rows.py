"""Generate the four symbolic five-form tests, including the full QC columns."""
from itertools import combinations, permutations
from math import prod
from typing import NamedTuple
from sympy.polys.rings import ring
from sympy.polys.domains import QQ

R, *t = ring("t0,t1,t2,t3", QQ)
leading = (2, 2, 2, 2)
axes = range(5)
unit = tuple(tuple(int(i == j) for i in axes) for j in axes)
rows = ((0, 2, 3, 5, 7), (6, 0, 4, 3, 1), (3, -2, 0, 4, 5),
        (1, 2, 3, 0, 4), (2, 5, 7, 8, 0), (0, 3, 5, 1, 6),
        (1, 11, 17, 2, 13), (7, 19, 23, 29, 4))


class Wave(NamedTuple):
    vector: bool
    p: tuple
    v: tuple  # vector or potential, so a form input is p wedge v


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def add(p, q):
    return tuple(a+b for a, b in zip(p, q))


def linear(a, x, b, y):
    return tuple(a*u+b*v for u, v in zip(x, y))


def tests(a, soft, p5, p6):
    """a vector jets first. Each soft argument is a pair (momentum, polarization)."""
    if not 0 <= a <= 3 or len(soft) != 4:
        raise ValueError("Expected four soft arguments and a in 0,...,3")
    waves = [Wave(i < a, tuple(t[i]*z for z in p), tuple(v))
             for i, (p, v) in enumerate(soft)]
    hard = unit+(tuple(p5), tuple(p6))
    p7 = tuple(-sum(p[j] for p in hard)-sum(x.p[j] for x in waves)
               for j in axes)
    for i, (p, v) in enumerate(zip(hard+(p7,), rows)):
        vector = i < 7-a
        if i >= 5 and vector:
            v = linear(p[0], v, -dot(p, v), unit[0])
        waves.append(Wave(vector, p, v))
    for x in waves:
        if len(x.p) != 5 or len(x.v) != 5 or (x.vector and dot(x.p, x.v)):
            raise ValueError("Expected five coordinates and transverse vectors")
    return tuple(waves)


def sign(p):
    return (-1)**sum(i > j for k, i in enumerate(p) for j in p[k+1:])


volume = tuple(tuple((sign((k,)+idx), idx)
                     for idx in permutations(i for i in axes if i != k))
               for k in axes)


def fuse(x, y):
    """Polarization of Q on a pair, with the output placed first."""
    if not x.vector and y.vector:
        x, y = y, x
    p, u, q, v = x.p, x.v, y.p, y.v
    if x.vector and y.vector:
        z = linear(dot(p, v), u, -dot(q, u), v)
    elif x.vector:
        z = linear(dot(u, v), q, -dot(q, u), v)
    else:
        z = tuple(sum(s*p[i]*u[j]*q[k]*v[l] for s, (i,j,k,l) in terms)
                  for terms in volume)
    return Wave(x.vector == y.vector, add(p, q), z)


def differential(waves):
    """Yield (integer sign, ordered argument list) for all pair fusions."""
    for i, j in combinations(range(len(waves)), 2):
        x, y = waves[i], waves[j]
        n = sum(w.vector*((x.vector and k < i)+(y.vector and k < j))
                for k, w in enumerate(waves) if k != i and k != j)
        rest = waves[:i]+waves[i+1:j]+waves[j+1:]
        yield (-1)**n, (fuse(x, y),)+rest


def coefficient(value):
    return R(value).get(leading, QQ.zero)


def boundary(waves, C):
    """C evaluates a polarized eleven-input symbol over R in the given order."""
    return sum(s*coefficient(C(args)) for s, args in differential(waves))


def defect(waves, R4, C):
    """R4 and C must be in the same scaling. Returns the wave coefficient."""
    return coefficient(R4(waves))-boundary(waves, C)


def strength(x):
    return tuple(x.p[i]*x.v[j]-x.p[j]*x.v[i] for i,j in combinations(axes, 2))


def check_square(triple):
    terms = [(s*h, z[0]) for s, pair in differential(triple)
             for h, z in differential(pair)]
    assert len(terms) == 3
    assert all(x.p == terms[0][1].p and x.vector == terms[0][1].vector
               for s, x in terms)
    components = [(s, x.v if x.vector else strength(x)) for s, x in terms]
    for i in range(len(components[0][1])):
        assert sum(s*v[i] for s, v in components) == 0


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    soft = (((1, 2, 3, 4, 5), (-33, 1, 2, 5, 1)),
            ((2, 1, 4, 1, 3), (3, -23, 2, 3, 2)),
            ((3, 2, 1, 3, 2), (1, 5, -23, 2, 2)),
            ((4, 3, 2, 1, 1), (2, 7, 3, 1, 2)))
    for a in range(4):
        waves = tests(a, soft, (3, 7, 11, 17, 31), (5, 13, 23, 43, 67))
        counts = {3: 0, 5: 0}
        for s, z in differential(waves):
            assert all(sum(x.p[j] for x in z) == 0 for j in axes)
            assert all(not x.vector or not dot(x.p, x.v) for x in z)
            counts[sum(not x.vector for x in z)] += 1
        assert counts == {3: 10, 5: 56}
        for triple in combinations(waves, 3):
            check_square(triple)
        # A polynomial with four allowed lowest coefficients and recoil.
        expr = prod(w.p[0]**2 for w in waves[:4])*waves[-1].p[0]**4
        value = coefficient(expr)
        assert value == (1*2*3*4)**2 * 9**4
        print("soft vectors", a, "C inputs by form count", counts,
              "Q squared triples", 220, "recoil", value)
