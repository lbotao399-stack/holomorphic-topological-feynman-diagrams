"""Evaluate the star identities directly on one fresh 5-plane over F_1019."""

from itertools import combinations_with_replacement
from random import Random
from flint import nmod_mat
import json


def check():
    gen = Random(783)
    matrix = [[gen.randrange(-6, 7) for _ in range(5)] for i in range(10)]
    p = 1019
    assert nmod_mat([[1, *r] for r in matrix], p).rank() == 6
    tests = [[], [], []]
    pairs = list(combinations_with_replacement(range(5), 2))
    assert (
        nmod_mat([[v[i] * v[j] % p for i, j in pairs] for v in matrix], p).rank() == 10
    )
    for _ in range(128):
        a = [gen.randrange(p) for k in range(5)]
        b = [gen.randrange(p) for k in range(5)]
        z = [sum(r * t for r, t in zip(u, a)) % p for u in matrix]
        w = [sum(r * t for r, t in zip(u, b)) % p for u in matrix]
        tests[0].append(
            [
                z[i] * w[i] * (a[j] * b[k] + b[j] * a[k]) % p
                for i in range(10)
                for j, k in pairs
            ]
        )
        tests[1].append([z[i] * a[j] * a[k] % p for i in range(10) for j, k in pairs])
        tests[2].append([a[j] * a[k] % p for i in range(10) for j, k in pairs])
    ranks = [nmod_mat(sum(tests[:k], []), p).rank() for k in (1, 2, 3)]
    assert ranks == [105, 140, 144]
    return dict(matrix=matrix, prime=p, evaluations=128, ranks=ranks)


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
