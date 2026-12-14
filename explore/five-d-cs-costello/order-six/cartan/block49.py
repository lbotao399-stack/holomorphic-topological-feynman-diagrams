"""Ten integrations on core 49 using two copies of the unmarked double star."""

from itertools import combinations, product
from math import prod, comb
from pathlib import Path
import json
import sympy as s
import tripod
import four_lengths

here = Path(__file__).resolve().parent
half = s.Rational(1, 2)


def D(x):
    return sum(a * b for a, b in combinations(x, 2))


def charts():
    edges = json.loads((here.parent / "census/receipt_10.json").read_text())["census"][
        "core_rows"
    ][49]["edges"]
    blocks = []
    left = (7, 8, 9)
    right = (4, 3, 2)

    def ix(a, b):
        return edges.index(sorted([a, b]))

    links = [ix(a, b) for a, b in zip(left, right)]
    for centers, vertices in [((0, 1), left), ((5, 6), right)]:
        blocks.append([[ix(c, v) for v in vertices] for c in centers])
    assert sorted(links + sum([r for b in blocks for r in b], [])) == list(range(15))
    cots = [
        [i for i in range(15) if tag >> i & 1] for tag, _ in four_lengths.cotrees(edges)
    ]
    assert len(cots) == 1728
    a = (1, 3, 5)
    b = (1, 4, 7)
    data = []
    determinants = []
    for row, X, t in zip(blocks, [a, b], [(half, 1, 3), (half / 2, 2, 5)]):
        other = [x - y for x, y in zip(X, t)]
        d = D(t) * D(other)
        data.append(
            {e: q / D(v) for r, v in zip(row, (t, other)) for e, q in zip(r, v)}
        )
        determinants.append(D(X) / d)
    tests = 0
    for r, x in product(range(1, 6), product([1, 2], repeat=3)):
        labels = data[0] | {j: r * t for j, t in data[1].items()} | dict(zip(links, x))
        U = sum(prod(labels[j] for j in cut) for cut in cots)
        val = (
            prod(determinants)
            * r**2
            * D(
                [
                    n + s.Rational(u, D(a)) + s.Rational(r * v, D(b))
                    for n, u, v in zip(x, a, b)
                ]
            )
        )
        assert val == U
        tests += 1
    R, b2, b3, z, v, w = s.symbols("R b2 b3 z v w", positive=True)
    beta = s.Matrix([1, b2, b3, z, v, w]) / R
    assert s.factor(beta.jacobian([R, b2, b3, z, v, w]).det()) == -1 / R**7
    return dict(
        blocks=blocks,
        links=links,
        cotrees=len(cots),
        checks=tests,
        block_determinants=list(map(str, determinants)),
    )


def connector():
    # Build the sharp 15/2 constant moment from the older 27/2 table.
    m = tripod.moments([1, 1, 1])
    coeff = tripod.add(
        *(
            tripod.scale(comb(6, i) * comb(6 - i, j), m[6 - i, 6 - j, i + j])
            for i in range(7)
            for j in range(7 - i)
        )
    )
    vals = [s.Rational(str(x)) for x in coeff]
    assert vals == [-s.Rational(254512, 3648645)] + [s.Rational(1, 39)] * 3
    return vals[0] / s.sqrt(3) + sum(vals[1:]) * s.pi / 6


def control():
    z, v, w = s.symbols("z v w", positive=True)
    d = D((z, v, w))
    h = D((1 - z, 1 - v, 1 - w))
    blocks = []
    length = 0
    for l, m in [(half, 3 * half), (half, half)]:
        F = z * (1 - v) * d**l * h**m
        assert all(F.subs({z: i, v: j}) == 0 for i, j in ((0, 0), (0, 1), (1, 1)))
        assert (
            s.simplify(F.subs({z: 1, v: 0}) ** 2 - w ** (2 * l) * (1 - w) ** (2 * m))
            == 0
        )
        A = s.simplify(s.gamma(1 + l) * s.gamma(1 + m) / s.gamma(2 + l + m))
        blocks.append(A)
        length += int(2 * (9 - l - m))
    assert blocks == [s.pi / 16, s.pi / 8] and length == 30
    r = s.symbols("r", positive=True)
    scale = s.integrate(r**6 / (1 + r) ** 12, (r, 0, s.oo))
    inner = connector()
    total = s.factor(prod(blocks) * scale * inner / 27)
    assert s.simplify(total - s.pi**2 * inner / 7983360) == 0
    return dict(
        cubes=list(map(str, blocks)),
        scale=str(scale),
        connectors=str(inner),
        ten=str(total),
    )


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                chart=charts(),
                monomials=comb(14, 4) - 3 * comb(7, 4),
                control=control(),
            ),
            indent=2,
        )
    )
