"""Rank-four discrepancy and an exact primitive on planar and normal inputs."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations
import json
from math import prod
from pathlib import Path
from subprocess import check_output
import sys

from flint import fmpz_mat


E = tuple(tuple(int(i == j) for j in range(5)) for i in range(5))
ORIGIN = (0,)*5
ARCHIVE = json.loads((Path(__file__).resolve().parents[1]/"ward.json").read_text())


def det(*a):
    return int(fmpz_mat(a).det())


def total(xs):
    return tuple(map(sum, zip(*xs)))


def dot(a, b):
    a, b = tuple(a), tuple(b)
    assert len(a) == len(b)
    return sum(x*y for x, y in zip(a, b))


def neg(x):
    return tuple(-t for t in x)


def bracket(p, q):
    return p[0]*q[1]-p[1]*q[0]


def planar(P):
    t = [bracket(P[1], P[2]), bracket(P[2], P[0]), bracket(P[0], P[1]), 0]
    d = [t[i]-t[j] for i, j in combinations(range(4), 2)]
    return prod(d)*sum(a*a for a in d)


def J(t, vectors):
    p, c = zip(*t)
    assert total(p) == ORIGIN
    d = [det(*p[:4], a) for a in c]
    if vectors == 2:
        return sum((dot(p[k], c[0])*dot(c[k], c[1])-dot(p[k], c[1])*dot(c[k], c[0]))
                   * prod(d[j] for j in range(2, 5) if j != k) for k in range(2, 5))
    y = 0
    for k, l in combinations(range(5), 2):
        for m in range(5):
            if m in (k, l):
                continue
            a, b = set(range(5))-{k, l, m}
            y += d[a]*d[b]*det(p[k], c[k], p[l], c[l], c[m])
    return Fraction(y, 5)


def terms(waves):
    assert total(t[0] for t in waves) == ORIGIN and not dot(*waves[0])
    book = {0:Counter(), 2:Counter()}
    for x in [0, 2]:  # number of vector inputs of the primitive
        for j in combinations(range(1, 10), 4 if x else 3):
            ext = ([] if x else [waves[0]])+[waves[i] for i in j]
            rem = ([waves[0]] if x else [])+[waves[i] for i in range(1, 10) if i not in j]
            r = total(t[0] for t in ext)
            if x == 0:
                co = tuple(J([(neg(r), e)]+ext, 2) for e in E)
                n = 1
            else:
                co = tuple(J(ext+[(neg(r), e)], 0)*5 for e in E)
                assert all(y.denominator == 1 for y in co) and not dot(r, co)
                co = tuple(int(y) for y in co)
                n = Fraction(1, 5)
            if any(co):
                book[x][tuple([(r, co)]+rem)] += n
    return book


def compositions(exe, book):
    msg = ""
    for x in [0, 2]:
        a = ARCHIVE["rank_certificates"][x]["basis"]
        msg += " ".join(map(str, [len(a)]+a+[len(book[x])]))+"\n"
        for k in book[x]:
            msg += " ".join(str(u) for t in k for v in t for u in v)+"\n"
    result = iter(check_output([exe], input=msg, text=True).splitlines())
    cnt = []
    for x in [0, 2]:
        a = ARCHIVE["positive_current_primitive"][-1-x//2]
        assert a["vectors"] == x
        val = sum(v*dot(a["numerators"], map(int, next(result).split())) for v in book[x].values())
        cnt.append(Fraction(val, a["denominator"]))
    assert not list(result)
    return cnt


def nine(forms, variant):
    p, c = zip(*forms)
    i0, i1 = (5, 6) if variant else (3, 4)
    target = [7, 8, 3, 4] if variant else [6, 5, 8, 7]
    h = (det(p[0], c[0], p[3], c[3], p[1])
         * det(p[1], c[1], p[4], c[4], p[0])
         * det(p[2], c[2], p[0], p[i0], p[i1]))
    return h*prod(det(p[i], c[i], p[target[i-5]], p[1], p[2])
                  for i in range(5, 9))


def seven(waves, variant):
    p, c = zip(*waves)
    target = [4, 5, 3, 7, 8, 6] if variant else [4, 3, 6, 5, 8, 7]
    pair = dot(p[2], c[0])*dot(c[2], c[1])-dot(p[2], c[1])*dot(c[2], c[0])
    return pair*prod(det(p[i], c[i], p[target[i-3]], p[j], p[(j+1) % 3])
                     for i, j in zip(range(3, 9), [0, 0, 1, 1, 2, 2]))


def boundary(P, shape, variant):
    # The first three positions in the monomial must carry the three
    # planar waves. They each have more than two momentum occurrences.
    hard = [(P[i], E[i+1]) for i in range(1, 4)]
    tail = Counter(permutations(shape))
    first, second = [], []
    for j in range(3):
        t = hard.copy()
        t[j] = total([P[0], t[j][0]]), t[j][1]
        b = sum(n*nine(a+k, variant) for a in permutations(t) for k, n in tail.items())
        first.append(bracket(P[0], P[j+1])*b)
        (p, c), (q, d) = [h for i, h in enumerate(hard) if i != j]
        fused = total([p, q]), tuple(det(e, p, c, q, d) for e in E)
        field = P[0], (0, -1, 0, 0, 0)
        second.append(sum(n*(seven((fused, field, hard[j])+k, variant)
                             - seven((field, fused, hard[j])+k, variant))
                          for k, n in tail.items()))
    return first, second


def check(exe, x, y, name):
    m = [E[0], E[1], (x, y, 0, 0, 0)]
    P = m+[neg(total(m))]
    if name == "pair":
        shape = [(E[2+j], E[4]) for j in range(2)]*3
    else:
        shape = [(E[2+j], E[2+(j+1) % 3]) for j in range(3)]*2
    waves = [(P[0], (0, -1, 0, 0, 0))]+[(P[i], E[i+1]) for i in range(1, 4)]
    waves += shape
    waves[3] = total((P[3], neg(total(t[0] for t in shape)))), E[4]
    rank = fmpz_mat([t[0] for t in waves]).rank()
    assert rank == (4 if name == "pair" else 5)
    book = terms(waves)
    a, b = compositions(exe, book)
    c, d = boundary(P, shape, False)
    e, f = boundary(P, shape, True)
    v = 72 if name == "cycle" else 0
    u = -288 if name == "pair" else 0
    for j, k, l in [(1, 2, 3), (2, 3, 1), (3, 1, 2)]:
        assert c[j-1] == -u*bracket(P[0], P[j])*bracket(P[k], P[l])**7
        assert d[j-1] == -2*u*bracket(P[0], P[j])**7*bracket(P[k], P[l])
        assert e[j-1] == (Fraction(2, 3)*v-Fraction(1, 4)*u)*bracket(P[0], P[j])*bracket(P[k], P[l])**7
        assert f[j-1] == -2*v*bracket(P[0], P[j])**7*bracket(P[k], P[l])
    assert 12*sum(e)-3*sum(c)-4*sum(f) == 56*v*planar(P)
    assert 2*sum(c)+sum(d) == -14*u*planar(P)
    assert Fraction(3, 1120)*(2*sum(c)+sum(d)) == -(a+b)
    assert a+b == Fraction(3, 80)*planar(P)*u
    return dict(momenta=[x, y], transverse=name, rank=rank, planar=planar(P),
                assignments=[sum(book[0].values()), int(5*sum(book[2].values()))],
                distinct=[len(book[0]), len(book[2])],
                J3_on_P7=str(a), P5_on_J5=str(b), mixed_bracket=str(-a-b),
                nine_parts=c, seven_parts=d, twice_combined_boundary=2*sum(c)+sum(d),
                other_nine_parts=e, other_seven_parts=f,
                eight_times_other_boundary=12*sum(e)-3*sum(c)-4*sum(f))


if __name__ == "__main__":
    print(json.dumps([check(sys.argv[1], x, y, name)
                      for x, y in [(2, 3), (2, 4), (3, 4)] for name in ["pair", "cycle"]],
                     indent=2))
