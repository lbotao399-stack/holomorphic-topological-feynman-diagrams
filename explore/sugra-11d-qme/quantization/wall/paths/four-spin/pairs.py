"""Two quadratic vectors at determinant nine, arbitrary closed jets. See pairs.md."""

from collections import Counter
from itertools import combinations_with_replacement, permutations
from pathlib import Path
from runpy import run_path

data = run_path(str(Path(__file__).with_name("quadratic.py")))
bounds = data["bounds"]
profiles = data["profiles"]


def quadratic_weights():
    w = Counter()
    for a in combinations_with_replacement(range(5), 2):
        for j in range(5):
            w[tuple(1 + a.count(i) - (i == j) for i in range(5))] += 1
    for j in range(5):
        w[tuple(1 + (i == j) for i in range(5))] -= 1
    assert sum(w.values()) == 70
    return w


def alternating_square(w):
    c = Counter()
    for a, i in w.items():
        c[tuple(2 * x for x in a)] -= i
        for b, j in w.items():
            c[tuple(x + y for x, y in zip(a, b))] += i * j
    assert all(i >= 0 and i % 2 == 0 for i in c.values())
    return Counter({a: i // 2 for a, i in c.items() if i})


def highest(w):
    v = Counter()
    for a in w:
        if a != tuple(sorted(a, reverse=True)):
            continue
        for s in permutations(range(5)):
            sign = (-1) ** sum(x > y for j, x in enumerate(s) for y in s[j + 1 :])
            v[a] += sign * w[tuple(x + s[i] - i for i, x in enumerate(a))]
    assert all(t in (0, 1) for t in v.values()) and sum(v.values()) == 6
    return sorted(+v)


def test(rho):
    for qc in range(0, 9, 2):
        for r in range(qc // 4 + 1):
            s = qc // 2 - 2 * r
            if (s, r) == (1, 0):
                assert not list(bounds(s, r, 16, fiber=1, rho=rho))
                assert not list(bounds(s, r, 17, fiber=0, rho=rho))
            else:
                assert not list(bounds(s, r, 16, rho=rho))
    other = list(profiles(-1, 17, False, rho))
    for x in other:
        assert x == (
            0,
            1,
            1,
            2,
            0,
            0,
            0,
            0,
            5,
            2,
            0,
            2,
            0,
            (2, 2, 0, 0, 0, 0, 0),
            (0, 1, 2, 3, 4),
            (4, 4, 2, 2, 2),
            (0, 0),
        )
    return len(other)


if __name__ == "__main__":
    for shape in highest(alternating_square(quadratic_weights())):
        rho = tuple(11 - x for x in reversed(shape))
        assert rho[2:] >= (9, 7, 5) and rho[3] >= 7 and rho[4] >= 5
        print(shape, "passive", rho, "A empty, B profiles", test(rho))
