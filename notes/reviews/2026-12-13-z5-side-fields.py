"""Six graphs, one label, and the degree-fifteen charge algebra."""

from collections import Counter
from hashlib import sha256
from importlib import import_module
from itertools import combinations
from math import gcd, lcm, prod
from flint import fmpq as Q, fmpq_mat, fmpq_poly, fmpz, fmpz_mat, fmpz_poly, nmod_poly
import json, sys

data = import_module("2026-12-13-z5-side-rank")
graphs = (82, 83, 84, 94, 95, 96, 144, 170, 185)
U = list(data.points(3, 5))
lead = [i for i, w in enumerate(U) if not w[1]]
rest = [i for i, w in enumerate(U) if w[1]]
V = fmpz_mat([[prod(x**a for x, a in zip(v, w)) for w in U] for v in U]).inv()


def primitive(coeffs):
    d = lcm(*(int(v.q) for v in coeffs))
    vals = [int(v * d) for v in coeffs]
    common = gcd(*vals)
    return [t // common for t in vals]


def values(e):
    z = primitive([v for row in e for v in row])
    return [[sum(v[t] * z[5 * t + j] for t in range(3)) for j in range(5)] for v in U]


def form(rows):
    dets = fmpz_mat([[fmpz_mat(list(t)).det()] for t in zip(*rows)])
    return primitive((V * dets).entries())


def polynomial(A):
    top = fmpz_mat([[c[i] for i in lead] for c in A])
    assert top.det()
    red = (-(top.inv() * fmpz_mat([[c[i] for i in rest] for c in A]))).tolist()
    B = []
    for k in rest:
        i, j, l = U[k]
        t = U.index((i + 1, j - 1, l))
        B.append(red[lead.index(t)] if t in lead else [int(h == t) for h in rest])
    c = fmpq_mat(B).charpoly()
    return fmpz_poly(primitive(list(c)))


def real(f):
    f = fmpq_poly(f)
    terms = [f, f.derivative()]
    while terms[-1].degree():
        h = -(terms[-2] % terms[-1])
        assert h
        terms.append(fmpq_poly(primitive(list(h))))

    def changes(sign):
        v = [t.leading_coefficient() * sign ** t.degree() > 0 for t in terms]
        return sum(x != y for x, y in zip(v, v[1:]))

    return changes(-1) - changes(1)


def certificate(F):
    coeff = list(map(int, F))
    possible = 255
    big = swap = False
    tests = []
    for p in range(17, 3000, 2):
        if not fmpz(p).is_prime() or coeff[-1] % p == 0:
            continue
        factors = nmod_poly([z % p for z in coeff], p).factor()[1]
        if any(t != 1 for f, t in factors):
            continue
        cycle = sorted(f.degree() for f, t in factors)
        assert sum(cycle) == 15
        mask = 1
        for length in cycle:
            mask |= mask << length
        large = any(n in (11, 13) for n in cycle)
        single = [n for n in cycle if n % 2 == 0] == [2]
        if possible & mask != possible or (large and not big) or (single and not swap):
            tests.append([p, cycle])
        possible &= mask
        big |= large
        swap |= single
        if possible == 1 and big and swap:
            return tests
    raise AssertionError((possible, big, swap))


def private(D):
    def subtree(S):
        if len(S) == 1:
            return (abs(S[0]),)
        k = len(S) // 2
        a, b = subtree(S[:k]), subtree(S[k:])
        return a[0] * b[0], a, b

    def visit(tree, r):
        if len(tree) > 1:
            _, a, b = tree
            yield from visit(a, r * b[0] % a[0])
            yield from visit(b, r * a[0] % b[0])
        else:
            n = tree[0]
            g = n.gcd(r)
            while g > 1:
                n //= g
                g = n.gcd(g)
            assert not n.is_square()
            yield n

    h = sha256()
    for a in visit(subtree(D), fmpz(1)):
        h.update(hex(int(a)).encode() + b"\n")
    return h.hexdigest()


def run(indices=graphs):
    tensor = {i: data.tensor(i, Q) for i in indices}
    D = []
    sizes = Counter()
    h = sha256()
    records = []
    for j in range(16):
        vals = {i: values(tensor[i][j]) for i in indices}
        dets = {H: form([vals[i] for i in H]) for H in combinations(indices, 5)}
        section = []
        for H in combinations(indices, 6):
            F = polynomial([dets[t] for t in combinations(H, 5)])
            tests = certificate(F)
            h.update(json.dumps([j, H, list(map(int, F))]).encode() + b"\n")
            D.append(F.discriminant())
            r = real(F)
            assert r % 2
            sizes[r] += 1
            section.append([r, tests])
        records.append(section)
    assert len(D) == sum(sizes.values())
    return dict(
        graphs=indices,
        cases=len(D),
        real=dict(sorted(sizes.items())),
        total_real=sum(k * v for k, v in sizes.items()),
        polynomials=h.hexdigest(),
        private=private(D),
        by_label=records,
    )


if __name__ == "__main__":
    print(
        json.dumps(run(tuple(map(int, sys.argv[1:])) or graphs), separators=(",", ":"))
    )
