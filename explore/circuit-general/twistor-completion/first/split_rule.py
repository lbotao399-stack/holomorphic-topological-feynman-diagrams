"""Degree-ten products over at most three triangle factors in splitting fields."""

from itertools import product
from math import prod, factorial
from functools import cache
import numpy as np
from sympy import sqrt_mod
from moments import First
from core_sample import _gauss


def triangle(p):
    h = int(sqrt_mod(15, p))
    assert h * h % p == 15
    nodes = []
    for i, d in enumerate([0, h, -h]):
        a = ((6 + d) * pow(21, -1, p) if i else pow(3, -1, p)) % p
        w = ((155 + d) * pow(2400, -1, p) if i else 9 * pow(80, -1, p)) % p
        for j in range(3 if i else 1):
            t = [a, a, a]
            t[j] = (1 - 2 * a) % p
            nodes.append((tuple(t), w, i))
    assert len(set(t for t, w, i in nodes)) == 7
    for u in range(6):
        for v in range(6 - u):
            expected = factorial(u) * factorial(v) * pow(factorial(2 + u + v), -1, p)
            assert (
                sum(w * x**u * y**v for (x, y, z), w, i in nodes) - expected
            ) % p == 0
    return nodes


def delta(nodes, p):
    # An invariant signed measure killing quadratics on the triangle.
    e = [
        sum(x * y + y * z + z * x for (x, y, z), w, j in nodes if i == j)
        for i in range(3)
    ]
    e = [x * pow(k, -1, p) % p for x, k in zip(e, (1, 3, 3))]
    d = [
        (e[(i + 1) % 3] - e[(i + 2) % 3]) * pow(k, -1, p) % p
        for i, k in enumerate((1, 3, 3))
    ]
    for u in range(3):
        for v in range(3 - u):
            assert sum(d[i] * x**u * y**v for (x, y, z), w, i in nodes) % p == 0
    return d


@cache
def rule(dims, p):
    tri = triangle(p)
    interval = [((x,), w, int(2 * x % p != 1)) for x, w in _gauss(5, p)]
    d = delta(tri, p)
    half = pow(2, -1, p)
    T = dims.count(2)
    if T == 1:
        # Delete one triangular orbit times three active intervals out of four.
        c = tri[1][1] * pow(5 * pow(18, -1, p), 3, p) * 4 * pow(9, -1, p) % p
        scalar = c * 8 * pow(d[1], -1, p) % p
    pairs = []
    axes = {1: interval, 2: [((x, (x + y) % p), w, i) for (x, y, z), w, i in tri]}
    for items in product(*(axes[u] for u in dims)):
        w = prod(t[1] for t in items)
        if T == 1:
            r = sum(t[2] for u, t in zip(dims, items) if u == 1)
            j = items[dims.index(2)][2]
            w += scalar * d[j] * (-half) ** r
            if (r, j) == (3, 1):
                assert w % p == 0
                continue
        pairs.append(([x for t in items for x in t[0]], w % p))
    assert len(pairs) == {1: 471, 2: 441, 3: 343}[T]
    assert sum(w for _, w in pairs) * 2**T % p == 1
    return (
        np.ascontiguousarray([t for t, w in pairs], dtype=np.int64).ravel(),
        np.ascontiguousarray([w for t, w in pairs], dtype=np.int64),
    )


class Split(First):
    def __init__(self, r, threads):
        super().__init__(r, threads)
        self.triangles = self.dimensions.count(2)
        if self.triangles:
            assert set(self.dimensions) <= {1, 2}
            self.node_count = {1: 471, 2: 441, 3: 343}[self.triangles]

    def _data(self, p):
        data = super()._data(p)
        return (*data[:-2], *rule(self.dimensions, p)) if self.triangles else data


def verify():
    from moments import inputs, complete
    from hashlib import sha256
    import json

    cs = inputs()
    examples = {}
    from moments import HERE

    for z in json.loads((HERE.parent / "kernels.json").read_text()):
        if z["core"] not in ("W4", "W5") or not any(
            int(x.split("/")[0]) for x in z["channels"].values()
        ):
            continue
        r = complete.SeriesReduction(*cs[z["index"]])
        k = sum(c.length == 3 for c in r.chains)
        examples.setdefault(k, z["index"])
    tests = []
    assert sorted(examples) == [0, 1, 2, 3]
    for k, i in sorted(examples.items()):
        r = complete.SeriesReduction(*cs[i])
        a = First(r, 1)
        b = Split(r, 1)
        primes = complete.primes_for(r)
        archive = []
        for h in range(4):
            prime = next(primes)
            pts = np.array(
                [
                    [1 + (5 + j + u * 13) ** 2 % 37 for j in range(10)]
                    for u in range(17)
                ],
                dtype=np.int64,
            )
            v = b.samples(pts, prime)
            assert np.array_equal(v, a.samples(pts, prime))
            archive += v.tolist()
        tests.append(
            dict(
                index=i,
                triangles=k,
                old=a.node_count,
                new=b.node_count,
                entries=len(archive) * 7,
                sha256=sha256(json.dumps(archive).encode()).hexdigest(),
            )
        )
    print(json.dumps(tests, indent=1))


if __name__ == "__main__":
    verify()
