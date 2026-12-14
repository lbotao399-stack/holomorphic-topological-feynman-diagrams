"""Exact exterior and polynomial test of the rooted mixed-jet bracket."""

from collections import Counter
from itertools import product
import json


# d_1,d_2,d_3, h_1,h_2, k_1,k_2, with odd variables always placed on the left.
def add(*terms):
    ans = Counter()
    for t in terms:
        ans.update(t)
    return {m: v for m, v in ans.items() if v}


def times(c, p):
    return {m: c * v for m, v in p.items() if c * v}


def wedge(p, q):
    rows = []
    for a, u in p.items():
        for b, v in q.items():
            if a & b:
                continue
            swaps = sum(
                (b & ((1 << i) - 1)).bit_count()
                for i in range(a.bit_length())
                if (a >> i) & 1
            )
            rows.append({a | b: u * v * (-1) ** swaps})
    return add(*rows)


def diff(a, p):
    rows = []
    for m, u in p.items():
        for i, v in enumerate(a):
            if v and m & (1 << i):
                rows.append(
                    {m ^ (1 << i): v * u * (-1) ** ((m & ((1 << i) - 1)).bit_count())}
                )
    return add(*rows)


def origin(p):
    return {m: v for m, v in p.items() if not m & 7}


def grid(n, d):
    return [x for x in product(range(d + 1), repeat=n) if sum(x) <= d]


def verify(a, b, ell):
    D = {7: 1}
    h = {8: ell[0], 16: ell[1]}
    k = {32: ell[0], 64: ell[1]}
    # Only d derivatives act on the delta. The other two factors multiply on the left.
    second = add(times(-1, diff(b, D)), wedge(k, D))
    direct = add(diff(a, second), times(-1, wedge(h, second)))
    H = diff(a, D)
    omega = {
        1 << i: a[(i + 1) % 3] * b[(i + 2) % 3] - b[(i + 1) % 3] * a[(i + 2) % 3]
        for i in range(3)
    }
    tests = 0
    for i in range(8):
        f = {i: 1}
        R = add(diff(a, f), wedge(h, f))
        assert not add(diff(a, R), wedge(h, R))
        VR = add(diff(b, R), wedge(k, R))
        predicted = add(wedge(omega, origin(R)), times(-1, wedge(H, origin(VR))))
        assert wedge(direct, R) == predicted
        tests += 1
    return tests


if __name__ == "__main__":
    tests = sum(
        verify(a, b, p) for a in grid(3, 2) for b in grid(3, 1) for p in grid(2, 3)
    )
    print(
        json.dumps(
            dict(
                exterior_generators=7,
                a_degree=2,
                b_degree=1,
                jet_momentum_degree=3,
                tests=tests,
            ),
            indent=1,
        )
    )
