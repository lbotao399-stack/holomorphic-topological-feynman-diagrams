"""Exact controls for the examples, plus a structural audit of the compiled text.

Run ./build.sh and then python3 verify.py from this directory.
Uses the standard library. The proof of each general result is in the text.
"""

import math
import re
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, pairwise, permutations, product
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def expand(filename):
    source = (ROOT / filename).read_text()
    return re.sub(r"\\input\{([^{}]+)\}", lambda m: expand(m[1] + ".tex"), source)


def manuscript():
    text = expand("main.tex").split(r"\begin{document}")[1]
    body, index = text.split(r"\section{Notation}")
    definitions = re.findall(r"\\label\{([^}]+)\}", text)
    assert len(definitions) == len(set(definitions))
    references = set(re.findall(r"\\(?:eqref|pageref|ref)\{([^}#]+)\}", text))
    assert not references - set(definitions), references - set(definitions)
    labels = set(re.findall(r"\\newlabel\{([^}]+)\}", (ROOT / "main.aux").read_text()))
    assert set(definitions) <= labels
    assert not re.search(r"\\sum(?!_\{\\substack)", text)
    assert not re.search(r"\\(?:sim|approx|propto)\b", text)
    symbols = set()
    for row in (ROOT / "notation.tsv").read_text().splitlines():
        pattern, symbol, sites, meaning = row.split("\t")
        assert re.search(pattern, body), symbol
        assert symbol not in symbols
        symbols.add(symbol)
        assert set(sites.split("|")) <= labels, symbol
        expected = r"\notationrow{{{}}}{{{}}}{{{}}}".format(
            symbol, meaning, sites.split("|")[-1]
        )
        assert index.count(expected) == 1, expected
    assert len(symbols) == index.count(r"\notationrow{")
    problems = re.split(r"\\begin\{calculation\}\[Exercise \d+:", index)[1:]
    assert len(problems) == 13
    for problem in problems:
        assert problem.count(r"\begin{proof}[Solution]") == 1
    log = (ROOT / "main.log").read_text()
    assert "axiomatic: prose check passed" in log
    assert not re.search(r"Overfull|undefined|multiply defined|pdfTeX warning", log)
    print(
        "labels",
        len(definitions),
        "notation",
        len(symbols),
        "solved exercises",
        len(problems),
    )


def coefficients():
    # Expand the integrand in ordinary monomials, without using the beta recursion.
    for j in range(121):
        beta = sum(
            Fraction(2 * (-1) ** k * math.comb(j, k), 2 * k + 1) for k in range(j + 1)
        )
        assert 2 * beta / 2**j == Fraction(4 * 2**j, (2 * j + 1) * math.comb(2 * j, j))
    print("two-loop half-integral example, Taylor orders 0 through 120")


def d8():
    # Enumerate ordered complements, before collecting equivalent path lengths.
    weights = (-1, -1, 1, 1, 1)
    paths = Counter()
    totals = defaultdict(Fraction)
    for i in range(5):
        for j in range(5 - i):
            k = 4 - i - j
            signature = tuple(sorted((5 - i, 5 - j, 5 - k)))
            paths[signature] += 1
            parity = math.comb(4, 2) + (5 - i) * (5 - j) + 1 + (4 - j) * i + (4 - k)
            assert parity % 2 == 0
            a, b, c = (weights[h] for h in (i, j, k))
            assert 1 + a * b + b * c + c * a == 0
            totals[signature] += Fraction(
                2 * math.factorial(5) * math.factorial(4), 12 * math.factorial(10)
            ) * math.prod(math.comb(2 * h, h) for h in (i, j, k))
    assert sorted(paths.values()) == [3, 3, 3, 6]
    assert [totals[key] for key in sorted(totals)] == [
        Fraction(1, 36),
        Fraction(2, 63),
        Fraction(1, 70),
        Fraction(1, 105),
    ]
    assert sum(totals.values()) == Fraction(1, 12)
    assert Fraction(math.factorial(5), 3840) ** 2 == Fraction(1, 1024)
    print(
        "D8 multiplicities and contributions",
        *(f"{''.join(map(str, s))} x{paths[s]} {totals[s]}" for s in sorted(paths)),
    )
    print(
        "D8 ordered cases",
        sum(paths.values()),
        "sum",
        sum(totals.values()),
        "trace residual 0",
    )


def det(rows):
    result = 0
    for perm in permutations(range(len(rows))):
        sign = (-1) ** sum(x > y for x, y in combinations(perm, 2))
        result += sign * math.prod(rows[i][j] for i, j in enumerate(perm))
    return result


def split_orientation():
    """Compare the raw current form to a parallel merge at H=1, T=0.

    Ground the head and use the first edge in each ordering as tree.
    The two split edges have times (T/w,T/(1-w)). Set T=1 after
    differentiating, and keep s as the third time for the three-edge case.
    """
    assert r"o=\operatorname{sgn}\det\frac{\partial t}{\partial(\xi,t')}" in expand(
        "main.tex"
    )
    tested = 0
    for size in (2, 3):
        for order, lam, w, s in product(
            permutations(range(size)),
            (Fraction(1), Fraction(-7, 3)),
            (Fraction(1, 3), Fraction(3, 5)),
            (Fraction(1, 2), Fraction(3)),
        ):
            # Columns (w,T,s) on full times and (E,w,s) for the contraction.
            times = (1 / w, 1 / (1 - w), s)
            deriv = (
                (-1 / w**2, 1 / w, 0),
                (1 / (1 - w) ** 2, 1 / (1 - w), 0),
                (0, 0, 1),
            )
            dt = [deriv[e][:size] for e in order]
            full = det(dt)
            proj = det([(times[e], r[0], *r[2:]) for e, r in zip(order, dt)])
            assert proj == -full and full != 0
            # Raw Omega = wedge of psi divided by the cotree polynomial.
            weights = [1 / times[e] for e in order]
            y = [lam * a / sum(weights) for a in weights]
            u = math.prod(times[e] for e in order) * sum(weights)
            psi = [
                [y[i] * dt[i][j] - y[0] * dt[0][j] for j in (0, 2)[: size - 1]]
                for i in range(1, size)
            ]
            raw = det(psi) / u
            # Reduced form, then signed chord Jacobian in (w,ell').
            retained = lam * s / (1 + s) if size == 3 else lam
            omega = lam / (1 + s) ** 2 if size == 3 else 1
            currents = ((retained, -w), (-retained, w - 1), (0, 1))
            jac = det([currents[e][: size - 1] for e in order[1:]])
            oriented = raw * (1 if proj > 0 else -1)
            assert oriented == (1 if full > 0 else -1) * jac * omega
            assert oriented == retained * omega != 0
            tested += 1
    print(
        "parallel merges, signed permutations and projective negative controls", tested
    )


def theta_induced():
    """Enumerate actual induced edges, including length-one omitted paths."""
    cases = single = 0
    for d in range(1, 42):
        total = 0
        for i in range(1, d + 1):
            for j in range(i, d + 1):
                k = 2 * d + 1 - i - j
                if not j <= k <= d:
                    continue
                total += 1
                cases += 1
                lengths = (i, j, k)
                paths = [
                    [0] + [(a, v) for v in range(1, w)] + [1]
                    for a, w in enumerate(lengths)
                ]
                edges = [(x, y) for p in paths for x, y in pairwise(p)]
                assert len(edges) == 2 * d + 1
                for a, w in enumerate(lengths):
                    vertices = {v for b, p in enumerate(paths) if b != a for v in p}
                    count = sum(x in vertices and y in vertices for x, y in edges)
                    slack = d * len(vertices) - d - 1 - (d - 1) * count
                    assert slack == (d - w) * (w >= 2)
                    if w == 1:
                        assert count == len(edges)
                        single += 1
        assert total == ((d + 2) ** 2 + 6) // 12
    print("theta triples D=1..41", cases, "omitted single edges", single)


def wall_order():
    """Triangle 0→1→2→0, root 0, unit times, only direction 1 a wall.

    The real source pairs on vertices 1,2 are (0,1) and (1,0). The wall
    has eta=(-1,+1,+1). Suppress the common exponential exp(-4/3).
    """
    text = expand("main.tex")
    assert r"\bigwedge_{a=0}^{D-1}\Theta^\sigma_a" in text

    def direction(s, k):
        b = [(-s[0], 0), (1, -s[1]), (0, 1)]
        gram = [[sum(r[i] * r[j] for r in b) for j in range(2)] for i in range(2)]
        assert det(gram) == 3
        mean = [
            Fraction(gram[1 - i][1 - i] * k[i] - gram[i][1 - i] * k[1 - i], 3)
            for i in range(2)
        ]
        assert sum(x * y for x, y in zip(k, mean)) == Fraction(2, 3)
        # Mean divided by i. Each term uses just one entry per direction.
        flow = [sum(x * y for x, y in zip(row, mean)) for row in b]
        c = (1, s[0], s[0] * s[1])
        assert det([*zip(*b), c]) == 3
        return b, flow, [x * y for x, y in zip(c, flow)]

    total = defaultdict(Fraction)
    for s in product((-1, 1), repeat=3):
        data = [direction((1, 1, 1), (0, 1)), direction(s, (1, 0))]
        for pair in combinations(range(3), 2):
            rows = []
            for e in range(3):
                for a, (b, flow, _) in enumerate(data):
                    row = [0] * 4
                    row[2 * a : 2 * a + 2] = b[e]
                    rows.append(row + [-flow[e] * int(e == j) for j in pair])
            # Direct six-form: i squared, image weight, two half spaces,
            # then the inverse square roots of the two Gram determinants.
            raw = -s[0] * det(rows) / 12
            # Cycle formula: the exterior order sign is (-1)^(3+2).
            u, v = (d[2] for d in data)
            i, j = pair
            projected = s[0] * (u[i] * v[j] - u[j] * v[i]) / 12
            assert raw == projected and raw != 0
            total[pair] += raw
    assert list(total.values()) == [Fraction(-2, 9), Fraction(2, 9), Fraction(-2, 9)]
    print("wall triangle, 8 images, 3 time pairs, exp(-4/3) times", *total.values())


if __name__ == "__main__":
    manuscript()
    coefficients()
    split_orientation()
    theta_induced()
    wall_order()
    d8()
