"""Scalar degree 31 at determinant 13, omission degree at least ten."""

import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "eleven-scalar"))
import check as c

original = c.paths


def selected(q):
    for x in original(q):
        ell, _, _, m = x[:4]
        if m >= 9 and q + 15 - 2 * ell - m <= 3:
            yield x


c.paths = selected


def dimensions(q):
    groups = defaultdict(list)
    for x in c.allmult(q, 13):
        groups[c.group(x)].append(x)
    return groups


def rank(terms):
    cols = []
    for x in terms:
        for _, v in c.invariants(x, 13):
            cols.append(
                {(J, y): a for J, t in c.outgoing(x, 13, v) for y, a in t.items()}
            )
    return len(cols) - sum(1 for _ in c.nullspace(cols))


def weights(a, I):
    J = tuple(j for j in range(8) if j not in I)
    alpha = tuple(a[i // 2] + r - i for r, i in enumerate(I))
    gamma = tuple(a[i // 2] + r + 5 - i for r, i in enumerate(J))
    return alpha + gamma


def derivative(r):
    # p56^r (p56 p78 - p57 p68 + p58 p67)^10
    # at p56=p78=1, all cross entries zero.
    return (r + 10) * 10 + 10 + 10


def test():
    low, middle, high = map(dimensions, (30, 31, 32))
    groups = {g for g, v in middle.items() if v[0][3] >= 10}
    sources = ((12, 11, 11, 10), (12, 12, 10, 10))
    targets = ((12, 11, 10, 9), (12, 12, 9, 9))
    assert groups == {(17, a, (2, 2)) for a in (*sources, (11,) * 4)}
    g = (17, (11,) * 4, (2, 2))
    nums = rank(low[g]), sum(x[-1] for x in middle[g]), rank(middle[g])
    assert nums == (7, 8, 1)
    print("unmarked rectangular partition", g, "ranks and dimension", *nums)
    I = (2, 3, 4, 5, 6)
    for index, (a, p) in enumerate(zip(sources, targets)):
        src, dst = (17, a, (2, 2)), (17, p, (2, 2, 2))
        assert not low[src] and not high[src] and not middle[dst]
        (x,) = middle[src]
        (y,) = high[dst]
        assert x[1:4] == (0, ((3, 1),) * 2, 10)
        assert y[1:4] == (0, ((3, 1),) * 3, 10)
        assert x[7] == y[7] == I
        assert (x[-1], y[-1]) == (1, 2 - index)
        assert x[8] == (17, 17, 10) and y[8] == (17, 17, 9)
        shifts = []
        for m in (9, 10, 11):
            for J in c.sh(m):
                u = tuple(v - w for v, w in zip(weights(a, I), weights(p, J)))
                if set(u) <= {0, 1} and sum(u) == 4:
                    shifts.append((J, u))
        assert shifts == [(I, (0, 0, 1, 1, 1, 0, 0, 1))]
        mu = tuple(10 - i for i in reversed(x[5]))
        nu = tuple(10 - i for i in reversed(y[5]))
        assert nu == tuple(t + (j < 3) for j, t in enumerate(mu))
        print(a, p, x[-1], y[-1], mu, nu, shifts, derivative(a[2] - a[3]))
    assert any(x - y not in (0, 1) for x, y in zip(sources[0], targets[1]))
    print("omission degrees 10 through 12 exhausted")


if __name__ == "__main__":
    test()
