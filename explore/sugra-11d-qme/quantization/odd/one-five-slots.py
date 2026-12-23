"""The tangent linear map at 11222 with the vertical letter occupied."""

from itertools import combinations, combinations_with_replacement, product
from math import comb


def col(r, i):
    j, t = divmod(i, 3)
    j += 1
    if r % 2:
        if t:
            return i - 1, (-2 * j if t == 1 else 4 * j - 3)
        return None
    k = 2 + r // 2
    return i, 6 * (3 - j) + k * (6 - 3 * t + 2 * j)


def words(m):
    for x in combinations_with_replacement(range(9), m):
        yield sum(64**i for i in x)


def rank(m, p):
    piv = {}
    for r, s in combinations(range(4), 2):
        fun = (
            combinations_with_replacement(range(9), 2)
            if r // 2 == s // 2
            else product(range(9), repeat=2)
        )
        for i, j in fun:
            terms = []
            for a, b in [(i, j), (j, i)] if r // 2 == s // 2 else [(i, j)]:
                for fr, fi, tr, ti, sign in [(r, a, s, b, 1), (s, b, r, a, -1)]:
                    item = col(fr, fi)
                    if item:
                        x, v = item
                        terms.append((tr * 9 + ti, 64**x, sign * v))
            for w in words(m - 1):
                vec = {}
                for pos, x, v in terms:
                    key = (pos, w + x)
                    vec[key] = (vec.get(key, 0) + v) % p
                vec = {k: v for k, v in vec.items() if v}
                while vec:
                    k = min(vec)
                    v = vec.pop(k)
                    if k not in piv:
                        inv = -pow(v, -1, p)
                        piv[k] = [(l1, inv * v1 % p) for l1, v1 in vec.items()]
                        break
                    for k1, v1 in piv[k]:
                        v2 = (vec.get(k1, 0) + v * v1) % p
                        if v2:
                            vec[k1] = v2
                        else:
                            vec.pop(k1, None)
    goal = 36 * comb(m + 8, 8) - comb(m + 9, 8)
    print(m, p, goal, len(piv), goal - len(piv))
    return len(piv) == goal


for prime in (1009, 1013):
    assert rank(2, prime)

# First-grade angular test of the cusp and transverse lifts.
weights = [4, 3, 2]
for H in [10, 11]:
    if H == 10:
        triples = ((n, i, j) for n in range(3) for i, j in combinations(range(3), 2))
    else:
        triples = [(2, 0, 1)]
    b = [weights[n] + weights[i] + weights[j] - 4 for n, i, j in triples]
    assert min(10 - w for w in b) >= 3
    print(
        "cusp H, distinct assignments, minimum exponent",
        H,
        len(b),
        min(10 - w for w in b),
    )
for w in (4, 5):
    assert min((W - w) // 2 for W in range(10, 15) if (W - w) % 2 == 0) >= 3
print("transverse H=10 minimum exponent", 3)
