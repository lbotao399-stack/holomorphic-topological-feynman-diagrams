"""Second contraction of the one-form axis assignment using raw ordered minors."""

from fractions import Fraction as Q
from itertools import permutations, combinations
import numpy as np, json, math
from flint import fmpz_mat as Mat
from functools import lru_cache
from pathlib import Path


def draw():
    rng = np.random.RandomState(6365)
    sample = lambda n: int(rng.randint(2**32, dtype=np.uint32)) % n
    while True:
        bag = [i // 2 for i in range(13)]
        a = sample(2)
        bag.append(sample(7))
        for i in reversed(range(14)):
            j = sample(i + 1)
            bag[j], bag[i] = bag[i], bag[j]
        if any(i == x for i, x in enumerate(bag[:6])):
            continue
        den = []
        k = 6
        for u in range(2):
            t = bag[k : k + (5 - 2 * (u == a))]
            k += len(t)
            if a == u:
                t += [6]
            if len(set(t)) < len(t):
                break
            den.append((sorted(t), a == u))
        else:
            yield bag[:6], den


det = lru_cache(None)(lambda rows: int(Mat(rows).det()))


def d(*t):
    return det(t)


def sig(p):
    return (-1) ** sum(i > j for i, j in combinations(p, 2))


def dot(p, u):
    return sum(a * b for a, b in zip(p, u))


def eval7(waves, col):
    p, u = zip(*waves)
    f, ds = col
    m = [[dot(q, v) for q in p] for v in u]
    total = 0
    for order in permutations(range(6)):
        order += (6,)
        if not all(m[order[i]][order[j]] for i, j in enumerate(f)):
            continue
        v = math.prod(m[order[i]][order[j]] for i, j in enumerate(f))
        for s, flag in ds:
            v *= det(tuple(p[order[i]] for i in s) + ((u[6],) if flag else ()))
        total += sig(order) * v
    return total


def wave(i, j):
    return tuple(
        (int(i > 0) - int(i < 0)) * int(k == abs(i)) for k in range(1, 6)
    ), tuple(int(k == j) for k in range(1, 6))


w = [
    wave(i, j)
    for i, j in zip([1, 2, 3, 4, 5, -1, -2, -4, -3, -5], [2, 3, 4, 5, 2, 2, 1, 1, 1, 1])
]
E = [wave(i, i)[1] for i in range(1, 6)]


def j(x, alpha):
    p, u = zip(*x)
    return d(*p, alpha) * det(tuple(tuple(dot(q, v) for v in u) for q in p))


root = (
    Path(__file__).resolve().parents[2]
    / "explore/sugra-11d-qme/curvature-coupling/third-order/constant-forms"
)
arc = json.loads((root / "ward.json").read_text())
cases = []
tested = 0
ids = arc["rank_certificates"][6]["basis"]
nums = arc["positive_current_primitive"][0]["numerators"]
gen = draw()
columns = [next(gen) for _ in range(max(ids) + 1)]
for t in (4, 6):
    for s in combinations(range(1, 10), t):
        tested += 1
        selected = [w[i] for i in s]
        rest = [w[i] for i in range(1, 10) if i not in s]
        p = tuple(map(sum, zip(*(v for v, _ in selected))))
        if t == 4:
            k = tuple(j(selected, a) for a in E)
            data = [(p, k)] + rest + [w[0]]
        else:
            k = tuple(j([(p, a)] + rest, w[0][1]) for a in E)
            data = selected + [(tuple(-x for x in p), k)]
        if any(k):
            vals = [eval7(data, columns[n]) for n in ids]
            sign = sig(list(s) + [i for i in range(1, 10) if i not in s])
            nonzero = [[i, v, a] for i, v, a in zip(ids, vals, nums) if v]
            value = -sign * Q(
                dot(vals, nums), arc["positive_current_primitive"][0]["denominator"]
            )
            assert value == 0
            cases.append(
                dict(
                    inner=[j - 1 for j in s],
                    sign=sign,
                    momentum=list(p),
                    insertion=list(k),
                    serial_value_numerator=nonzero,
                    bracket=str(value),
                )
            )
assert tested == 210 and len(cases) == 3
# Previously integrated shape coefficients divided by pi, before the
# automorphism division. The mixed cycle is a separate input.
axis = (
    -(
        Q(-12644, 892812375) / 4
        + Q(-278323, 44895708000) / 2
        + Q(-4141, 1662804000) / 2
        + Q(-519697, 314269956000) / 4
        + Q(-35669, 62853991200) / 4
    )
    / 4096
)
cycle = json.loads((root / "detectors.json").read_text())
other = Q(cycle["graph_numerator"], cycle["graph_denominator"])
mixed = cycle["curvature"]
assert other + Q(mixed, 1024 * 24**3) == 0
out = dict(
    sewings=cases,
    axis_graph=str(axis),
    cycle_graph=str(other),
    cycle_mixed=mixed,
    determinant=str(axis * mixed),
)
assert out == json.loads((root / "planar-nine/one.json").read_text())
print(
    json.dumps(
        dict(
            sewings_checked=tested, ordered_products=720 * len(cases) * len(ids), **out
        ),
        indent=2,
    )
)
