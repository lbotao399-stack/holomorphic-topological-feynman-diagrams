"""All published forest jets as exact source polynomials from a simultaneous simplex."""

import gzip
import json
from collections import defaultdict
from itertools import product
from math import comb, factorial, prod

from flint import fmpq as Q

from global_chart import Chart, context, forest_key, forests, parse
from network import bracket
from tables import LIMITS, args, metadata, path


def words(width, limit):
    if width == 0:
        yield ()
    else:
        for r in range(limit + 1):
            for s in range(limit - r + 1):
                for remaining in words(width - 1, limit - r - s):
                    yield ((r, s),) + remaining


class Moments:
    def __init__(self, chart, root_sources=None):
        self.chart = chart
        self.scalars = {}
        self.root_integrals = {}
        self.n, self.k = n, k = chart.n, chart.k
        x = context(2 * n).gens()
        self.currents, self.density = chart.flow(x[:n], x[n:])
        self.axis = 2 * k if root_sources is None else 0
        self.R = context(self.axis + 2)
        vector = self.R.gens()
        if root_sources is None:
            self.sources = tuple(zip(vector[::2], vector[1::2], strict=True))
        else:
            self.sources = tuple(root_sources) + (vector,)
        self.base = prod(
            bracket(lam, self.sources[-1]) ** m
            for lam, m in zip(self.sources[:-1], chart.sizes, strict=True)
        )

    def scalar(self, parts):
        """Eliminate all non-root intervals and the full conductance simplex."""
        if parts in self.scalars:
            return self.scalars[parts]
        p = self.density
        for edge, (left, right) in zip(self.chart.external, parts, strict=True):
            a, b = self.currents[edge]
            if left:
                p = p * a**left
            if right:
                p = p * b**right
        coeff = defaultdict(Q)
        for exp, val in p.terms():
            powers = tuple(map(int, exp))
            nums = prod(factorial(j) for j in powers[self.n :])
            denominator = factorial(self.n + 1 + sum(powers[self.n :]))
            denominator *= prod(j + 1 for j in powers[: self.n - self.k])
            coeff[powers[self.n - self.k : self.n]] += val * Q(nums, denominator)
        self.scalars[parts] = tuple((e, c) for e, c in coeff.items() if c)
        return self.scalars[parts]

    def root_integral(self, powers, marks):
        key = powers, marks
        if key in self.root_integrals:
            return self.root_integrals[key]
        p = self.base
        for i, j in enumerate(marks):
            if j:
                p = p * self.sources[-1][i] ** j
        for index, degree in enumerate(powers):
            lam = self.sources[index]
            term = p * Q(1, degree + 1)
            p = term
            # Integral s^degree P(A+(1-s)lambda) ds, via the directional derivative.
            j = 1
            while True:
                term = lam[0] * term.derivative(self.axis) + lam[1] * term.derivative(
                    self.axis + 1
                )
                if not term:
                    break
                term = term * Q(1, degree + j + 1)
                p += term
                j += 1
        self.root_integrals[key] = p
        return p

    def polynomial(self, jets):
        answer = self.R.constant(0)
        locations = [
            (i, j, r) for i, row in enumerate(jets) for j, r in enumerate(row) if r
        ]
        for assignment in product(*(range(r + 1) for _, _, r in locations)):
            parts = [[0, 0] for _ in jets]
            marks = [0, 0]
            prefactor = self.R.constant(1)
            for (i, j, r), b in zip(locations, assignment, strict=True):
                a = r - b
                parts[i][0] += a
                parts[i][1] += b
                marks[j] += b
                if a:
                    v = self.chart.external[i][0]
                    prefactor *= comb(r, b) * self.sources[self.chart.owner[v]][j] ** a
            for powers, c in self.scalar(tuple(map(tuple, parts))):
                p = self.root_integral(powers, tuple(marks))
                answer += c * prefactor * p
        return answer


def until(stream, delimiter):
    """Read small JSON metadata fragments only. Terms are compared in bounded blocks."""
    block = bytearray()
    while not block.endswith(delimiter):
        x = stream.read(1)
        assert x and len(block) < 65536
        block.extend(x)
    return bytes(block[: -len(delimiter)])


def expect(stream, expected):
    block = stream.read(len(expected))
    if block != expected:
        i = next(
            (
                j
                for j, (a, b) in enumerate(zip(block, expected, strict=False))
                if a != b
            ),
            len(block),
        )
        raise AssertionError(
            (stream.tell() - len(block) + i, block[i : i + 100], expected[i : i + 100])
        )


def terms(stream, p):
    batch = bytearray()
    for i in range(len(p)):
        powers = repr(p.monomial(i))[1:-1].replace(" ", "")
        row = f'[[{powers}],"{p.coefficient(i)}"]'.encode()
        if i:
            batch.extend(b",")
        batch.extend(row)
        if len(batch) > 131072:
            expect(stream, batch)
            batch.clear()
    expect(stream, batch)


def record(stream, n, idx, limit, seen):
    key = f"{n}.{idx}"
    expect(stream, json.dumps(key).encode() + b":")
    meta = json.loads(until(stream, b',"moments":[') + b"}")
    assert meta["id"] == key
    forest = tuple(parse(t) for t in meta["forest"])
    seen.add(forest_key(forest))
    chart = Chart(forest)
    metadata(chart, meta)
    assert chart.n == n and [j + 1 for j in chart.roots] == meta["roots"]
    assert meta["sources"] == [f"lambda_{v + 1}" for v in chart.roots] + ["lambda_A"]
    assert meta["max_total_jet_order"] == limit
    engine = Moments(chart)
    total = count = size = 0
    for jets in words(len(chart.external), limit):
        total += 1
        p = engine.polynomial(jets)
        if not p:
            continue
        if count:
            expect(stream, b",")
        expected = json.dumps(jets, separators=(",", ":")).encode()
        expect(stream, b'{"jets":' + expected + b',"terms":[')
        terms(stream, p)
        expect(stream, b"]}")
        size += len(p)
        count += 1
    assert count == meta["nonzero_moments"] and total == comb(
        2 * len(chart.external) + limit, limit
    )
    expect(stream, b"]}")
    return total, count, size


def replay(folder, n):
    seen = set()
    count = len(forests(n))
    figures = []
    with gzip.open(path(folder, n, False), "rb") as stream:
        top = json.loads(until(stream, b',"records":{') + b"}")
        assert top["loops"] == n
        limit = LIMITS[n - 1]
        assert top["max_total_jet_order"] == limit
        for idx in range(1, count + 1):
            if idx > 1:
                expect(stream, b",")
            figures.append(record(stream, n, idx, limit, seen))
        expect(stream, b"}}")
        assert not stream.read(1)
    assert seen == forests(n)
    total, nonzero, size = map(sum, zip(*figures, strict=True))
    print(
        f"n={n} jet limit={limit} forests={count} words={total} nonzero={nonzero} zero={total - nonzero} source coefficients={size}",
        flush=True,
    )
    return count, total, nonzero, total - nonzero, size


if __name__ == "__main__":
    folder, loops = args()
    totals = tuple(map(sum, zip(*(replay(folder, n) for n in loops), strict=True)))
    print("totals (forests, words, nonzero, zero, coefficients) =", totals)
