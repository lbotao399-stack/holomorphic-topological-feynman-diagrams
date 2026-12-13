"""Finite checks for the two-derivative local rigidity argument."""
import itertools as it
import json
from fractions import Fraction


def possible():
    # By adding twice-mass and charge, 6D + 2r + 4t = 18.
    # Work from the original component weights independently of D,w.
    rows = []
    for x, c, b in it.product(range(4), repeat=3):
        if x + c + b < 3 or x + c + 2*b > 3:
            continue
        for k, t in it.product(range(6), range(2)):
            # k,t occupied. Eliminate h by charge.
            twice = 7*x + 8*c + 15*b - 3*k - 5*t
            if twice >= 0 and twice % 2 == 0 and twice + k + t - x - 2*c - 3*b == 4:
                rows.append([x, c, b, k, t, twice//2])
    assert rows == [[0, 3, 0, 5, 1, 2], [2, 1, 0, 5, 1, 1]]
    return rows


def rank(rows):
    pivots = {}
    for row in rows:
        v = list(map(Fraction, row))
        for i in range(len(v)):
            if not v[i]:
                continue
            if i not in pivots:
                pivots[i] = [a/v[i] for a in v]
                break
            v = [a-v[i]*b for a, b in zip(v, pivots[i])]
    return len(pivots)


def parity(perm):
    return (-1)**sum(i > j for i, j in it.combinations(perm, 2))


def mixed():
    # Index (i,j) stands for p_i(u_j)c(u_(1-j)).
    labels = list(it.product(range(3), range(2)))
    rel = [[int(a == b == j) for a,b in labels] for j in range(2)]
    rel += [[int(b == j) for _,b in labels] for j in range(2)]
    for i, j in labels:
        other = (1-i if i < 2 else 2, 1-j)
        rel.append([int(z == (i,j))+int(z == other) for z in labels])
    # p_1 = 0, p_2 = dz^1, u_1 = e_1, u_2 = e_2, c = dz^2.
    # Evaluate each monomial with unit alternating sum on the two vector inputs.
    wave = [[0,1,-1][i] if j == 0 else [-1,0,1][i] for i,j in labels]
    assert all(sum(a*b for a,b in zip(row,wave)) == 0 for row in rel)
    value = Fraction(wave[labels.index((1,0))] - wave[labels.index((0,1))],2)
    assert rank(rel) == 5 and value == 1
    return dict(contractions=len(labels), relations_rank=rank(rel), wave=int(value))


def potential():
    # Sorted three covectors followed by two ordered momentum slots.
    labels = list(it.product(range(3), repeat=2))
    rel = [[int(a == i) for a,b in labels] for i in range(3)]
    for i,j in labels:
        rel.append([int(z == (i,j))+int(z == (j,i)) for z in labels])
        for p in it.permutations(range(3)):
            rel.append([int(z == (i,j))-parity(p)*int(z == (p[i],p[j])) for z in labels])
    # c = dz^1,dz^3,dz^5. Determinant order (1,3,5,2,4).
    mom = [(-1,-1),(1,0),(0,1)]
    wave = [parity((1,3,5,2,4))*(a*d-b*c) for (a,b),(c,d) in it.product(mom,repeat=2)]
    assert all(sum(a*b for a,b in zip(row,wave)) == 0 for row in rel)
    # Moving p_2,p_3 to slots 2,4 entails three transpositions.
    value = -wave[labels.index((1,2))]
    assert rank(rel) == 8 and value == 1
    return dict(contractions=len(labels), relations_rank=rank(rel), wave=int(value))


def ratio():
    # coefficient after removing pi^(-10), for sigma^2=-1
    result = Fraction(1, 256*4*24**3)
    assert result*3483648 == Fraction(63,256)
    return str(result)


if __name__ == "__main__":
    print(json.dumps(dict(component_types=possible(), mixed=mixed(),
                          potential=potential(), oscillatory_ratio=ratio()), indent=2))
