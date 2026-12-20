"""An absolute seven-cycle testing the volume obstruction.

All coefficients are integers. Keep the quadratic Hamiltonians in the
boundary. Chain order is by total polynomial degree, then by power of p.
"""

from collections import Counter
from math import gcd
from pathlib import Path

from check_gkf import gkf


def ordered(w):
    return tuple(sorted(w, key=lambda z: (sum(z), z[0])))


def bracket_terms(w):
    # Move a pair to the first two positions, then insert the bracket.
    for j, (h, i) in enumerate(w):
        for k in range(j + 1, len(w)):
            m, n = w[k]
            factor = h * n - i * m
            x = (h + m - 1, i + n - 1)
            rest = w[:j] + w[j + 1 : k] + w[k + 1 :]
            if not factor or x == (0, 0) or x in rest:
                continue
            target = ordered((x,) + rest)
            yield target, (-1) ** (j + k + target.index(x)) * factor


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    terms = {}
    for row in Path(__file__).with_suffix(".txt").read_text().splitlines():
        value, digits = row.split()
        assert len(digits) == 14
        w = tuple(zip(*(map(int, digits[t::2]) for t in (0, 1)), strict=True))
        assert w not in terms and len(set(w)) == 7 and ordered(w) == w
        assert min(map(sum, w)) > 0
        assert sum(i for i, _ in w) == sum(j for _, j in w) == 11
        terms[w] = int(value)
    assert gcd(*terms.values()) == 1
    delta = Counter()
    pairing = 0
    for w, coefficient in terms.items():
        pairing += coefficient * gkf(w)
        for x, value in bracket_terms(w):
            delta[x] += coefficient * value
    assert not any(delta.values())
    assert pairing == -37248857468928000
    print("terms", len(terms), "boundary coordinates", len(delta), "all zero")
    print("integer pairing", pairing)

    # Both profiles in the representative are necessary for closure.
    sample = ((0, 1), (1, 0), (0, 3), (1, 2), (1, 3), (2, 2), (3, 1), (4, 0))
    residual = [0, 0]
    for w, value in bracket_terms(sample):
        residual[sum(w[2]) == 4] += value * gkf(w)
    print("two profiles on one boundary", *residual)
    assert residual == [5016453120, -5016453120]


if __name__ == "__main__":
    main()
