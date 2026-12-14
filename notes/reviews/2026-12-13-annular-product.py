"""Check the ordered fan on scalar/fermion words from the heat Gaussian directly."""

from collections import Counter
from itertools import product, permutations
from math import factorial, prod
from fractions import Fraction as Q
from pathlib import Path
import json

point = (
    Path(__file__).resolve().parents[2]
    / "explore/twisted-holography-N4/annular-handle/unmarked"
)
source = json.loads((point / "product.json").read_bytes())


def inverse(rows):
    a = [
        list(map(Q, row)) + [Q(i == j) for j in range(len(rows))]
        for i, row in enumerate(rows)
    ]
    n = len(a)
    det = 1
    for i in range(n):
        j = next(j for j in range(i, n) if a[j][i])
        if j != i:
            a[i], a[j] = a[j], a[i]
            det = -det
        x = a[i][i]
        det *= x
        a[i] = [v / x for v in a[i]]
        for j in range(n):
            if j == i:
                continue
            x = a[j][i]
            if x:
                a[j] = [v - x * w for v, w in zip(a[j], a[i])]
    return det, [r[n:] for r in a]


def exterior(m):
    # Rows are ordered edge forms. The heat edge has two rows.
    pts = [(i + 1, 1 - i * i) for i in range(m)] + [(4, -7), (0, 0)]
    expected = prod(b * pts[m][1] - c * pts[m][0] for b, c in pts[:m])
    assert expected
    edges = [(i, k) for i in range(m) for k in (m, m + 1)] + [(m, m + 1)]
    for j in range(len(edges)):
        rows = []
        for k, (v, w) in enumerate(edges):
            incidence = [int(i == v) - int(i == w) for i in range(m + 1)]
            dx, dy = [pts[v][i] - pts[w][i] for i in range(2)]
            for f, g in ([(1, 0), (0, 1)] if k == j else [(-dy, dx)]):
                rows.append([t * u for t in incidence for u in (f, g)])
        assert inverse(rows)[0] * (-1) ** j == expected
    return len(edges)


def permanent(rows):
    # Positive Wick pairing sum, no determinant signs.
    state = {0: Q(1)}
    for row in rows:
        nxt = Counter()
        for mask, v in state.items():
            for j, w in enumerate(row):
                if w and not (mask >> j) & 1:
                    nxt[mask | 1 << j] += v * w
        state = nxt
    return state[(1 << len(rows)) - 1]


def wick(m):
    a = [2 * i + 3 for i in range(m)]
    b = [3 * i + 2 for i in range(m)]
    c = 7
    s = [Q(u * v, u + v) for u, v in zip(a, b)]
    H = Q(1, c) + sum(Q(1, u + v) for u, v in zip(a, b))
    precision = [[Q(0)] * (m + 1) for _ in range(m + 1)]
    precision[m][m] = Q(1, c)
    for i in range(m):
        precision[i][i] = Q(1, a[i]) + Q(1, b[i])
        precision[i][m] = precision[m][i] = -Q(1, a[i])
        precision[m][m] += Q(1, a[i])
    det, inv = inverse(precision)
    assert det == H / prod(s)
    cov = [[2 * x for x in row] for row in inv]
    total = Q(0)
    for choices in product((0, 1), repeat=m):
        # First and second complex components contract independently.
        col1 = [cov[m if v else i][:m] for i, v in enumerate(choices)]
        col2 = prod(cov[i if v else m][m] for i, v in enumerate(choices))
        total += (-1) ** sum(choices) * permanent(col1) * col2
    assert total == 4**m * prod(s) / H**m
    # Successive integrations of inverse powers on the positive orthant.
    weight = prod(Q(1, r) for r in range(2, m + 2))
    assert weight == Q(1, factorial(m + 1))
    pref = Q(
        (-8) ** (m + 1) * (-1) ** (2 * m + 1) * 2 ** (2 * m + 2), 32 ** (2 * m + 1)
    )
    assert pref == Q((-1) ** m, 32**m)
    return str(total), str(weight)


def trace(beta_order, n, mask):
    # Connecting matrix i=left input vertex -> j=right input exit.
    matrix = {("a", n): ("Y", ("a", 0)), ("b", n): ("Z", ("b", 0))}
    sign = 1
    for j, i in enumerate(beta_order):
        # fixed beta slot j, slot i of A is paired
        high = mask[j]
        matrix["a", i] = (j if high else None, ("b", j + 1))
        matrix["b", j] = (None if high else j, ("a", i + 1))
        sign *= (-1) ** high
    cycles = []
    while matrix:
        start = next(iter(matrix))
        word = []
        cur = start
        while cur in matrix:
            t, cur = matrix.pop(cur)
            if t is not None:
                word.append(t)
        assert cur == start
        cycles.append(word)
    # Two special slots first in every possible interpretation.
    order = [t for w in cycles for t in w if isinstance(t, int)]
    sign *= (-1) ** sum(a > b for i, a in enumerate(order) for b in order[i + 1 :])
    return (
        tuple("".join("p" if isinstance(t, int) else t for t in w) for w in cycles),
        sign,
    )


def probe(N, s):
    # Y=e01, Z=e_{s,s+1}; p is the remaining part of the odd six-cycle.
    p = {i: (i + 1) % 6 for i in range(6) if i not in (0, s)}
    full = sum(1 << i for i in p)
    src = Counter()
    for a, b, c in product(range(N), repeat=3):
        G = ((1, a), (a, b), (b, c), (c, 0))
        src[(s + 1) % 6, 0, tuple(sorted(G))] += 1
    sizes = []
    for step in range(4):
        nxt = Counter()
        for (i, mask, G), value in src.items():
            if not value:
                continue
            for k, (a, b) in enumerate(G):
                rem = G[:k] + G[k + 1 :]
                if p.get(i) == b and not mask >> i & 1:
                    nxt[a, mask | 1 << i, rem] += value * (-1) ** (
                        (mask >> (i + 1)).bit_count()
                    )
                if i == b and a in p and not mask >> a & 1:
                    nxt[p[a], mask | 1 << a, rem] -= value * (-1) ** (
                        (mask >> (a + 1)).bit_count()
                    )
        src = nxt
        sizes.append(sum(bool(v) for v in src.values()))
    result = src[s, full, ()]
    assert result == (-4 * N if s in (2, 4) else 0), (N, s, result)
    return result


def counts(m):
    by_empty = Counter()
    single = 0
    for sequence in permutations(range(m)):
        for mask in product(range(2), repeat=m):
            words, sign = trace(sequence, m, mask)
            if any(words[1:]):
                continue
            single += 1
            b = len(words) - 1
            assert words[0].startswith("Y") and "Z" in words[0]
            k = words[0].index("Z") - 1
            assert 2 * b <= m and (m - 1 - b) % 2 == 0
            by_empty[b, k] += sign
    answer = {
        str(b): [by_empty[b, j] for j in range(m + 1)] for b in range(m - 1, -1, -2)
    }
    assert answer == source["orders"][str(m)]["coefficients_by_empty"]
    assert single == source["orders"][str(m)]["one_nonempty"]
    return answer, single


def summary(m):
    values, accepted = counts(m)
    contraction, weight = wick(m)
    return dict(
        order=m,
        inverse_time_weight=weight,
        odd_moment=contraction,
        cut_determinants=exterior(m),
        ordered_words=accepted,
        channels=values,
    )


def cycle_test(d):
    coefficients = Counter()
    full = 0
    for rest in permutations(range(1, d)):
        row = (0,) + rest
        pi = {a: b for a, b in zip(row, row[1:] + row[:1])}
        rho = {j: pi[(j + 1) % d] for j in range(d)}
        polynomial = Counter({0: 1})
        cycles = 0
        while rho:
            cur = next(iter(rho))
            length = 0
            while cur in rho:
                cur = rho.pop(cur)
                length += 1
            polynomial.subtract({k + length: v for k, v in polynomial.items()})
            cycles += 1
        coefficients.update(polynomial)
        full += int(cycles == 1)
    assert full == Q((1 - (-1) ** d) * factorial(d - 1), d + 1)
    assert coefficients[0] == factorial(d - 1) and coefficients[d] == (
        -1
    ) ** d * factorial(d - 1)
    assert all(
        coefficients[j] == (-1) ** j * d * factorial(j - 1) * factorial(d - j - 1)
        for j in range(1, d)
    )
    return [d, full, [coefficients[i] for i in range(d + 1)]]


def maximal(m):
    # Reconstruct in original matrix slots, without testing the block
    # cycle condition before the trace calculation.
    d = (m + 1) // 2
    b = m // 2
    result = Counter()
    tested = accepted = 0
    for singleton in (range(d) if m % 2 else [None]):
        groups = []
        mask = []
        for j in range(d):
            t = len(mask)
            if j == singleton:
                groups.append([t])
                mask.append(0)
            else:
                groups.append([t + 1, t])
                mask.extend([0, 1])
        for order in permutations(groups):
            placed = [i for group in order for i in group]
            inverse_order = [placed.index(i) for i in range(m)]
            for orientation in (range(2) if m % 2 else (0,)):
                if m % 2:
                    mask[groups[singleton][0]] = orientation
                words, sign = trace(inverse_order, m, mask)
                tested += 1
                if len(words) == b + 1 and not any(words[1:]):
                    accepted += 1
                    result[words[0].index("Z") - 1] += sign
    factor = Q((1 - (-1) ** d) * factorial(d - 1), d + 1)
    values = [result[k] for k in range(m + 1)]
    assert values == [factor * ((-1) ** k if m % 2 else k % 2) for k in range(m + 1)], (
        m,
        values,
    )
    return dict(m=m, b=b, tested=tested, accepted=accepted, values=values)


if __name__ == "__main__":
    info = dict(
        gaussian=[summary(m) for m in range(1, 7)],
        direct=[[n] + [probe(n, s) for s in range(1, 6)] for n in range(6, 12)],
        cycle_determinants=[cycle_test(d) for d in range(1, 10)],
        maximal=[maximal(m) for m in range(1, 15)],
    )
    print(json.dumps(info, sort_keys=True, indent=2))
