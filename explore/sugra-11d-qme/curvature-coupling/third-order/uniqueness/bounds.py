"""Exact character bounds for the two possible rows of H^15(E)_15."""
import json
from collections import Counter
from itertools import combinations, permutations
from math import comb, prod

from planar import replay


def partitions(total, minimum=1):
    if not total:
        yield ()
    for i in range(minimum, total+1):
        for rest in partitions(total-i, i):
            yield (i,)+rest


def orders(species):
    """Species is the principal weight of a positive jet."""
    return (species+2)//2, species % 2 == 0


def symmetric(d, n):
    return comb(d+n-1, n)


def jet_dimension(species, count):
    j, vector = orders(species)
    if vector:
        return comb(5*symmetric(5, j)-symmetric(5, j-1), count)
    return symmetric(5*symmetric(5, j+1)-symmetric(5, j+2), count)


def column_dimension(offset, b):
    a = b+offset
    return (symmetric(5, a)*symmetric(5, b)
            - (symmetric(5, a+1)*symmetric(5, b-1) if b else 0))


def profiles(offset, budget, g):
    for b in range(budget+1):
        for word in partitions(budget-b):
            m = len(word)
            x = sum(orders(i)[1] for i in word)
            q = m-b-5-2*offset
            h, r = divmod(budget+5*(m-x-b)-2*offset, 10)
            assert r == 0
            assert 4+x+b+offset+h < g
            yield q, b, tuple(Counter(word).items())


def cyclic(offset, budget, g):
    """Evaluate all characters in Z[t]/(t^g-1), one multiplicity per digit."""
    shapes = list(profiles(offset, budget, g))
    # Every nonnegative intermediate character is bounded at t=1.
    # The adjusted Weyl kernel has l1 norm at most (1+g)*2^20.
    cap = max(column_dimension(offset, b) *
              prod(jet_dimension(i, n) for i, n in word)
              for _, b, word in shapes)
    npoints = comb(g, 5)//g
    bound = cap*(1+g)*2**20*npoints
    # Include individual symmetric powers and Jacobi-Trudi products.
    bound = max(bound, symmetric(5, budget+3)**2, 5*symmetric(5, budget+3),
                *(jet_dimension(i, budget//i) for i in range(1, budget+1)))
    digits = bound.bit_length()+1
    mask = (1 << digits)-1
    mod = (1 << (g*digits))-1
    monomials = [1 << (digits*i) for i in range(g)]

    def coefficients(a):
        return [(a >> (digits*i)) & mask for i in range(g)]

    def dual(a):
        return sum(c*monomials[-i] for i, c in enumerate(coefficients(a)))

    def powers(a, k, exterior=False):
        res = [1]+[0]*k
        for i, c in enumerate(coefficients(a)):
            if not c:
                continue
            terms = [(comb(c, j) if exterior else symmetric(c, j)) *
                     monomials[i*j % g] for j in range(k+1)]
            for n in range(k, 0, -1):
                res[n] = sum(terms[j]*res[n-j] for j in range(n+1)) % mod
        return res

    result = [0]*len(shapes)
    seen = 0
    for z in combinations(range(g), 5):
        if sum(z) % g:
            continue
        seen += 1
        V = sum(monomials[i] for i in z)
        D = dual(V)
        H = powers(V, budget+3)
        L = [dual(H[offset])]
        for b in range(1, budget+1):
            L.append(dual((H[b+offset]*H[b]-H[b+offset+1]*H[b-1]) % mod))
        jets = {}
        for i in range(1, budget+1):
            j, vector = orders(i)
            v = H[j]*D-H[j-1] if vector else H[j+1]*V-H[j+2]
            jets[i] = powers(v % mod, budget//i, vector)
        kernel = [1]+[0]*(g-1)
        for i, j in permutations(z, 2):
            kernel = [k-kernel[(a-i+j) % g] for a, k in enumerate(kernel)]
        low = min(kernel)
        weyl = sum((k-low)*u for k, u in zip(kernel, monomials))
        for r, (_, b, word) in enumerate(shapes):
            v = weyl*L[b] % mod
            for i, n in word:
                v = v*jets[i][n] % mod
            result[r] = (result[r]+v) % mod
    assert seen == npoints
    rows = []
    for a, (q, b, word) in zip(result, shapes):
        v = coefficients(a)
        assert len(set(v[1:])) == 1
        d, remainder = divmod(v[0]-v[1], g**4)
        assert not remainder and d >= 0
        if d:
            rows.append([q, b, [i for i, n in word for _ in range(n)], d])
    return rows, len(shapes), digits


def record(offset, budget, g, target):
    rows, candidates, digits = cyclic(offset, budget, g)
    counts = Counter()
    euler = Counter()
    for q, b, word, d in rows:
        counts[q] += d
        euler[b] += (-1 if q % 2 else 1)*d
    linear = Counter(sum(a) for n in range(5) for a in combinations((3, 5, 7, 9), n))
    upper = sum(c*counts[target-a] for a, c in linear.items() if target > a)
    planar = replay(8-offset, offset)
    for i, v in planar.items():
        assert (v['boundary_ranks'][0]-v['boundary_ranks'][1]
                + (planar[i+1]['boundary_ranks'][0]-planar[i+1]['boundary_ranks'][1]
                   if i+1 in planar else 0)
                == v['weight_dimensions'][0]-v['weight_dimensions'][1])
    return dict(planar=planar, order=g, bits_per_digit=digits, candidates=candidates,
                cochains=sum(counts.values()), degrees=dict(sorted(counts.items())),
                euler_by_column=dict(sorted(euler.items())), upper=upper,
                profiles=sorted(rows))


if __name__ == '__main__':
    one = record(1, 12, 13, 5)
    two = record(0, 15, 17, 5)
    print(json.dumps({'M15':one, 'B20':two, 'upper':one['upper']+two['upper']},
                     separators=(',', ':')))
