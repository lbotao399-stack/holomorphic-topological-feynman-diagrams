"""Exact Ward transfer using the five-dimensional test transformations."""
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import prod
import json


def sign(seq):
    return (-1)**sum(a > b for a, b in combinations(seq, 2))


def determinant(rows):
    return sum(sign(s)*prod(row[j] for row, j in zip(rows, s))
               for s in permutations(range(len(rows))))


def pair(a, b):
    return sum(x*y for x, y in zip(a, b))


def add(*rows):
    return tuple(map(sum, zip(*rows)))


def scale(m, row):
    return tuple(m*x for x in row)


def two(a, b):
    return [a[i]*b[j]-a[j]*b[i] for i, j in combinations(range(5), 2)]


e = [tuple(int(i == j) for i in range(5)) for j in range(5)]
omega = e[2:]
zero = (0,)*5


def convert(u, v, q, w):
    """Ward vector from a form at q, and Ward potential from a vector at q."""
    return (tuple(determinant([a, u, v, q, w]) for a in e),
            add(scale(pair(v, w), u), scale(-pair(u, w), v)))


def dual(q, c):
    return (0, 0, *(determinant([a[2:], q[2:], c[2:]]) for a in omega))


def traces(pairs):
    # Polarize both trace polynomials by summing over every ordering.
    v = [dual(q, c) for q, c in pairs]
    A = [[pair(q, w) for w in v] for q, _ in pairs]
    def trace(word):
        return prod(A[i][j] for i, j in zip(word, word[1:]+word[:1]))
    return [sum(prod(trace(order[i:i+d]) for i in range(0, 6, d))
                for order in permutations(range(6))) for d in (2, 3)]


def test(pairs, shift):
    p = [e[0], e[1], (2, 3, 0, 0, 0), (-3, -4, 0, 0, 0)]
    t = [determinant([p[i][:2], p[j][:2]]) for i, j in ((1,2),(2,0),(0,1))]+[0]
    diffs = [i-j for i, j in combinations(t, 2)]
    R = prod(diffs)*sum(x*x for x in diffs)
    u = [(y, -x, 0, 0, 0) for x, y, *_ in p]
    q, c = zip(*pairs)
    v = [dual(a, b) for a, b in pairs]
    assert not any(pair(a, b) for a, b in zip(v, q))
    for i in range(4):
        p[i] = add(p[i], scale(-shift[i], add(*q)))
    assert add(*p, *q) == zero and not any(pair(x, y) for x, y in zip(p, u))
    U, V = traces(pairs)
    g = Q(-7, 3)
    # Graph with pi^10/hbar^2 removed and mixed with lambda^3 removed.
    base = (-Q(323, 1366386278400)*R*g**5*V, -Q(3, 80)*R*g**4*U)
    values = {(): base}
    answer = []
    for k in range(1, 4):
        h, j = omega[k % 3], omega[(k+1) % 3]
        for i in range(k):
            _, alpha = convert(h, j, p[i], u[i])
            assert not any(two(p[i], alpha))
        for i in range(k, 4):
            x, _ = convert(h, j, p[i], omega[i-1])
            assert x == (u[i] if i == k else zero)
        for i in range(6):
            x, _ = convert(h, j, q[i], c[i])
            assert x == zero
        nonzero = 0
        for S in combinations(range(6), k):
            sums = [Q(0), Q(0)]
            # Use the ratio of two explicit field strengths at each conversion.
            for r, s in enumerate(S):
                _, alpha = convert(h, j, q[s], v[s])
                old, new = two(q[s], c[s]), two(q[s], alpha)
                ratio = next(Q(a, b) for a, b in zip(new, old) if b)
                assert [ratio*a for a in old] == new
                previous = values[S[:r]+S[r+1:]]
                sums = add(sums, scale((-1)**(k+r)*ratio, previous))
            values[S] = scale((-1)**(k+1)/g, sums)
            volume = determinant([q[s][2:] for s in S]+[a[2:] for a in omega[k:]])
            assert values[S] == scale((-1)**(k*(k+1)//2)*volume/g**k, base)
            nonzero += int(any(values[S]))
        sel = values[tuple(range(k))]
        answer.append(dict(forms=9-2*k, nonzero_subsets=nonzero,
                           graph_over_g=str(sel[0]/g**(5-k)),
                           mixed_over_g=str(sel[1]/g**(4-k))))
    return dict(R=R, U=U, V=V, transfers=len(values)-1, results=answer)


if __name__ == '__main__':
    a, b, c = omega
    first = [(q, c) for q in [a,b,add(a,c),a,b,b]]
    second = [(a,b),(b,c),(c,a)]*2
    cases = {}
    for name, pairs in zip(['pair', 'cycle'], [first, second]):
        value = test(pairs, [0,0,0,1])
        assert value == test(pairs, [1,2,-3,1])
        assert all(entry['nonzero_subsets'] for entry in value['results'])
        cases[name] = value
    print(json.dumps(cases, indent=2))
