"""Reconstruct the first twistor gauge cubic from every contact at string order two."""

from argparse import ArgumentParser
from functools import cache
from fractions import Fraction as F
from itertools import combinations, permutations, product
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "physics/anomalies/ks-exchange"))
import exchange

GENERATORS = tuple(combinations(range(8), 2))
LABELS = tuple(permutations(range(4)))
BASIS = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
ZERO = (0, 0, 0)
WAVES = exchange.WAVES


def add(*x):
    return tuple(map(sum, zip(*x)))


def scale(a, x):
    return tuple(a * b for b in x)


def det(x, y, z):
    return exchange.det(x, y, z)


@cache
def lie(X, Y):
    if not X or not Y:
        return 0, None
    i, j = X
    k, l = Y
    for a, b, weight in [
        (i, l, int(j == k)),
        (i, k, -int(j == l)),
        (j, l, -int(i == k)),
        (j, k, int(i == l)),
    ]:
        if weight and a != b:
            return (weight, (a, b)) if a < b else (-weight, (b, a))
    return 0, None


TRIANGLES = tuple(
    (i, j, k, s) for i, j in product(GENERATORS, repeat=2) for s, k in [lie(i, j)] if s
)
assert len(TRIANGLES) == 336


def ff(X, Y, Z, W):
    a, R = lie(X, Y)
    b, S = lie(Z, W)
    return -2 * a * b * int(R == S)


@cache
def theta_color(name, indices):
    sizes = {"133": (0, 2, 2), "223": (1, 1, 2)}[name]
    total = 0
    for i, j, k, sign in TRIANGLES:
        end = []
        offset = 0
        for v, s in zip((i, j, k), sizes):
            for X in indices[offset : offset + s]:
                f, v = lie(X, v)
                sign *= f
            end.append(v)
            offset += s
        a, b, c = end
        f, t = lie(a, b)
        if c == t:
            total += sign * f
    # Six trace vertices and seven inverse metrics leave one factor (-2)^(-1).
    return -F(total, 2)


# One representative per orbit of the simultaneous permutation of coordinate axes.
def orbits():
    a, b, c, d = (0, 1), (1, 2), (2, 3), (0, 3)
    yield (a, a, a, a)
    for p, q, r in [(1, 2, 3), (2, 1, 3), (3, 1, 2)]:
        for second in (b, c):
            yield tuple(a if j in (0, p) else second for j in range(4))
        words = [a] * 4
        words[p], words[q], words[r] = c, b, d
        yield tuple(words)


def evaluation(kernel, variables):
    # h_i^k maps to the falling factorial of the coupling at vertex i.
    # The momentum polynomial has total h-degree at most two.
    value = kernel(*variables)
    if not any(v for v in variables):
        return value
    zero = kernel(*([0] * len(variables)))
    for i, c in enumerate(variables):
        unit = [int(j == i) for j in range(len(variables))]
        value -= c * (kernel(*unit) + kernel(*scale(-1, unit)) - 2 * zero) / 2
    return value


@cache
def reducer(name):
    gr, vertices, aut = exchange.diagram(exchange.GRAPHS[name])
    assert aut == 4 and vertices == [1, 2, 3, 4]
    assert exchange.words(gr, vertices, ())[1] == -1
    return exchange.htk.sp_reduce(gr, D=3)


@cache
def theta(name, anchor, normal):
    # Give the non-anchor slots the three unit waves in slot order.
    ext = list(WAVES[:3])
    ext.insert(anchor, WAVES[3])

    def bare(*h):
        waves = [ZERO, *ext, ZERO]
        waves[anchor + 1] = add(WAVES[3], scale(-sum(h), normal))
        points = [add(v, scale(t, normal)) for v, t in zip(waves, h)]
        return F(reducer(name).integrate(points))

    if normal == ZERO:
        return bare(0, 0, 0, 0, 0, 0)
    return evaluation(bare, (1,) * 6)


def transformed(order, normal):
    # Map the non-anchor labels back to the ordered basis. The determinant
    # of this map occurs twice in each two-loop kernel.
    return order.index(3), tuple(normal[t] for t in order if t != 3)


def box(order, normal):
    def contact(*h):
        waves = list(WAVES)
        waves[3] = add(waves[3], scale(-sum(h), normal))
        ext = [waves[t] for t in order]
        a, b, c, d = [add(v, scale(x, normal)) for v, x in zip(ext, h)]
        y4 = add(a, scale(-2, b), scale(-1, c))
        return -F(det(a, b, c) * det(add(a, ext[0]), add(b, ext[1]), y4), 24)

    return evaluation(contact, (2, 2, 1, 1))


def kernels(order, normal):
    anchor, u = transformed(order, normal)
    a, b, c, d = [WAVES[j] for j in order]
    left = det(normal, a, b)
    right = det(normal, c, d)
    return [
        theta("133", anchor, u),
        theta("223", anchor, u),
        box(order, normal),
        2 * left * right,
        left**2,
    ]


def colors(order, original):
    t = tuple(original[j] for j in order)
    a, b, c, d = t
    metric = 4 * int(a == b and c == d)
    s = exchange.sign(order)
    # N=2, rho=1, H=1/2. Wick sign -1 times heat sign -1 at two loops.
    return [
        s * theta_color("133", t),
        s * theta_color("223", t),
        s * F(ff(c, b, a, d), 4),
        s * F(metric, 16),
        s * F(ff(a, b, c, d), 4),
    ]


def probes():
    return [
        ZERO,
        *BASIS,
        *[scale(-1, v) for v in BASIS],
        *[add(a, b) for a, b in combinations(BASIS, 2)],
    ]


def class_size(indices):
    seen = {v for X in indices for v in X}
    return {1: 28, 2: 336 if len(seen) == 3 else 420, 4: 1680}[len(set(indices))]


def color_orbits():
    # An axis flip kills every component with odd use of the corresponding index.
    # Simultaneous axis permutations can reverse individual generators, giving
    # the same exterior sign for all five columns at a fixed colour tuple.
    even = set()
    masks = {X: (1 << X[0]) | (1 << X[1]) for X in GENERATORS}
    for W, X, Y, Z in product(GENERATORS, repeat=4):
        if not masks[W] ^ masks[X] ^ masks[Y] ^ masks[Z]:
            even.add((W, X, Y, Z))
    found = set()
    for words in orbits():
        n = 1 + max(i for pair in words for i in pair)
        orbit = {
            tuple(tuple(sorted((perm[i], perm[j]))) for i, j in words)
            for perm in permutations(range(8), n)
        }
        assert not found.intersection(orbit)
        assert len(orbit) == class_size(words)
        found.update(orbit)
    assert even == found and len(even) == 7336
    return len(even)


def run():
    even = color_orbits()
    ratios = set()
    records = []
    values = []
    for normal in probes():
        cols = [kernels(order, normal) for order in LABELS]
        values.append(
            dict(
                normal=normal,
                theta_133=[str(theta("133", anchor, normal)) for anchor in range(4)],
                theta_223=[str(theta("223", anchor, normal)) for anchor in range(4)],
            )
        )
        for original in orbits():
            row = [
                sum(x * y for x, y in zip(v, w))
                for v, w in zip(zip(*cols), zip(*(colors(o, original) for o in LABELS)))
            ]
            t1, t2, loop, disk, gauge = row
            assert t1 == -disk / 2 + gauge / 6 and t2 == -disk / 2
            assert loop == -gauge / 3
            assert sum(row[:-1]) + gauge / 6 == 0
            if gauge:
                ratios.add(-sum(row[:-1]) / gauge)
            if any(row):
                records.append(dict(normal=normal, colors=original, terms=[str(x) for x in row]))
    assert ratios == {F(1, 6)} and len(records) == 18
    return dict(
        total_color_tuples=28**4,
        even_color_tuples=even,
        orbit_sizes=[class_size(w) for w in orbits()],
        probes=values,
        polynomial_colour_checks=len(probes()) * len(list(orbits())),
        columns=[
            "theta133",
            "theta223",
            "open_box_with_closed_edge",
            "disk_tree",
            "gauge_tree_unit",
        ],
        nonzero=records,
        alpha_in_N2_units=str(ratios.pop()),
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    options = parser.parse_args()
    data = run()
    path = Path(__file__).with_suffix(".json")
    text = json.dumps(data, indent=2) + "\n"
    if options.write:
        path.write_text(text)
    elif text != path.read_text():
        raise ArithmeticError("Two-loop twistor gauge receipt changed.")
    print(
        data["polynomial_colour_checks"],
        "coefficient tests,",
        len(data["nonzero"]),
        "nonzero rows,",
        "alpha at N=2:",
        data["alpha_in_N2_units"],
    )
