"""Exact controls for the examples, plus a structural audit of the compiled text.

Run ./build.sh and then python3 verify.py from this directory.
Uses the standard library. The proof of each general result is in the text.
"""

import math
import re
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, permutations, product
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


def wall_order():
    """Triangle 0→1→2→0, root 0, unit times, only direction 1 a wall.

    The real source pairs on vertices 1,2 are (0,1) and (1,0). The wall
    has eta=(-1,+1,+1). Suppress the common exponential exp(-4/3).
    """
    text = expand("main.tex")
    assert r"\bigwedge_{a=0}^{D-1}\Theta^\sigma_a" in text

    def det(rows):
        result = 0
        for perm in permutations(range(len(rows))):
            sign = (-1) ** sum(x > y for x, y in combinations(perm, 2))
            result += sign * math.prod(rows[i][j] for i, j in enumerate(perm))
        return result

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
    wall_order()
    d8()
