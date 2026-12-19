"""Two abelian gauge factors, four chirals. No flavour singlet restriction."""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import factorial, prod
from pathlib import Path
import sys

import sympy as sp

ROOT = next(p for p in Path(__file__).resolve().parents if (p / ".htp-root").exists())
sys.path[:0] = [str(ROOT / "code"), str(ROOT / "explore/physics/3dN2-supercharge")]
from htk import graph, sp_reduce  # noqa: E402
from ht3d import Theory, Engine, padd, pscale, psum, pmul, mono  # noqa: E402

CHARGES = (1, 1, -1, -1)


def kernels(order=2):
    """Recompute the six labelled current integrals without serialized tables."""
    sources = sp.symbols("l0:3")
    z = sp.symbols("z0:5")
    pairs = list(combinations(range(4), 2))
    table = {}
    for missing in pairs:
        edges = tuple(p for p in pairs if p != missing)
        reduction = sp_reduce(graph.Graph(4, edges), prefer="large")
        series = reduction.taylor(
            [[x] for x in sources],
            {i: [y] for i, y in enumerate(z)},
            order,
            T=1,
            check=2,
        )
        values = {}
        for poly in series:
            for exponents, coeff in sp.Poly(sp.expand(poly / sp.pi), *z).terms():
                factor = (-1) ** sum(exponents) * prod(map(factorial, exponents))
                values[exponents] = {
                    powers: F(c) * factor
                    for powers, c in sp.Poly(coeff, *sources).terms()
                    if c
                }
        table[edges] = values, order
    return table


def model(levels, table):
    multiplets = [(1, [{(0, 0): q}, {(0, 0): -q}], 0) for q in CHARGES]
    theory = Theory(2, {}, multiplets)
    for i, level in enumerate(levels):
        padd(theory.I, (("c", i, 0), ("c", i, 1)), F(level, 2))
    theory.I_list = list(theory.I.items())
    return Engine(theory, table, M=2)


def quantum_numbers(letter):
    kind, _, j = letter
    if kind in ("c", "B"):
        return 4 * (j + (kind == "B")), 0, 4 * (kind == "c")
    dual = kind[0] == "s"
    return 4 * j + (3 if dual else 1), (-1 if dual else 1) * CHARGES[int(kind[1:])], 2


def basis(engine, weight, matter=False):
    letters = []
    for j in range(1 + weight // 4):
        for i in range(4):
            letters.extend([(f"p{i}", 0, j), (f"s{i}", 0, j)])
        if not matter:
            for i in range(engine.th.G):
                letters.append(("B", i, j))
                if j:
                    letters.append(("c", i, j))
    ordered = sorted(x for x in letters if quantum_numbers(x)[0] <= weight)
    labels = [(*quantum_numbers(x), engine.A.parity(x)) for x in ordered]

    def generate(start, left, charge, word):
        if not left:
            if not charge:
                yield word
            return
        if abs(charge) > left:
            return
        for j in range(start, len(labels)):
            d, q, _, odd = labels[j]
            if d <= left:
                yield from generate(j + odd, left - d, charge + q, word + (ordered[j],))

    return list(generate(0, weight, 0, ()))


def ranks(columns):
    """Exact column reduction, keys ordered by monomials."""
    pivots = {}
    for col in columns:
        row = col.copy()
        while row:
            i = min(row)
            if i not in pivots:
                pivots[i] = pscale(row, 1 / F(row[i]))
                break
            row = psum(row, pscale(pivots[i], -row[i]))
    return len(pivots)


def R(word):
    return sum(quantum_numbers(x)[2] for x in word) // 4


def cohomology(words, images):
    positions = set(words)
    count = Counter(R(w) for w in words)
    for w, image in zip(words, images, strict=True):
        assert all(u in positions and R(u) == R(w) + 1 for u in image)
    result = count.copy()
    for r in sorted(count):
        rank = ranks(c for w, c in zip(words, images, strict=True) if R(w) == r)
        result[r] -= rank
        result[r + 1] -= rank
    assert all(c >= 0 for c in result.values())
    return {a: b for a, b in sorted(result.items()) if b}


def covariant(engine, levels):
    A = engine.A
    connection = psum(
        mono(A, ("B", 0, 0), coeff=F(1, levels[0])),
        mono(A, ("B", 1, 0), coeff=F(-1, levels[1])),
    )

    @lru_cache(maxsize=None)
    def jet(letter):
        k, i, j = letter
        if not j:
            return mono(A, letter)
        prev = jet((k, i, j - 1))
        out = {}
        for word, c in prev.items():
            for a, (species, idx, d) in enumerate(word):
                term = word[:a] + ((species, idx, d + 1),) + word[a + 1 :]
                sign, key = A.canon(term)
                if sign:
                    padd(out, key, sign * c)
        q = quantum_numbers(letter)[1]
        return psum(out, pscale(pmul(A, connection, prev), -q))

    def lift(word):
        out = {(): F(1)}
        for x in word:
            out = pmul(A, out, jet(x))
        return out

    return lift


def full_check(levels, table, weight):
    eng = model(levels, table)
    all_words = basis(eng, weight)
    free = basis(eng, weight, True)
    q0 = [eng.Q0_mono(w) for w in all_words]
    assert all(not eng.Q0(c) for c in q0)
    full = cohomology(all_words, q0)
    lift = covariant(eng, levels)
    reps = [lift(w) for w in free]
    images = [eng.Q0(c) for c in reps]
    reduced = []
    for value in images:
        reduced.append(
            {w: c for w, c in value.items() if all(x[0] not in ("c", "B") for x in w)}
        )
    assert all(
        psum(*(pscale(lift(u), c) for u, c in col.items())) == v
        for col, v in zip(reduced, images, strict=True)
    )
    assert full == cohomology(free, reduced)
    if levels[0] == -levels[1]:
        assert not any(images)
        assert ranks(q0 + reps) == ranks(q0) + len(free)
    if weight == 8:
        assert len(free) == 135
        assert sum(full.values()) == (135 if levels[0] == -levels[1] else 103)
    print(
        "levels",
        levels,
        "4J",
        weight,
        "raw",
        len(all_words),
        "neutral matter",
        len(free),
        "rank on dressed matter",
        ranks(reduced),
        "H(Q0) by R",
        full,
        flush=True,
    )
    return eng, all_words, free, reps


def check_two_loop(eng, words, reps):
    table = {w: eng.Q2_mono(w) for w in words}

    def q2(poly):
        return psum(*(pscale(table[w], c) for w, c in poly.items()))

    assert all(not q2(poly) for poly in table.values())
    zero = [eng.Q0_mono(w) for w in words]
    assert cohomology(words, zero) == cohomology(
        words, [psum(eng.Q0_mono(w), table[w]) for w in words]
    )
    assert all(not q2(w) for w in reps)
    assert all(not psum(eng.Q0(table.get(w, {})), q2(eng.Q0_mono(w))) for w in words)
    print(
        "two-loop columns",
        len(table),
        "nonzero raw columns",
        sum(map(bool, table.values())),
        "dressed zero",
        len(reps),
        "anticommutator zero",
        len(words),
        flush=True,
    )
    return table


def main():
    if not __debug__:
        raise RuntimeError("Replay requires Python assertions")
    table = kernels()
    print(
        "labelled kernels",
        len(table),
        "symbols incl. moments",
        sum(len(t[0]) for t in table.values()),
    )
    for levels in ((1, -1), (3, -3), (1, 1), (2, -3)):
        eng, words, free, reps = full_check(levels, table, 8)
        q2 = check_two_loop(eng, words, reps)
        assert not any(q2.values())
    for w in (2, 4, 6, 10, 12):
        eng, words, free, reps = full_check((2, -2), table, w)
    q2 = check_two_loop(eng, words, reps)
    raw = mono(eng.A, ("B", 0, 0), ("p0", 0, 1), ("s0", 0, 0))
    active = psum(mono(eng.A, ("c", 0, 1)), mono(eng.A, ("c", 1, 1), coeff=-1))
    derivative = psum(mono(eng.A, ("c", 0, 2)), mono(eng.A, ("c", 1, 2), coeff=-1))
    assert eng.Q2(raw) == pscale(pmul(eng.A, active, derivative), F(1, 6))
    assert q2[next(iter(raw))] == eng.Q2(raw)
    print("nonzero control Q2hat(B0 dphi0 psi0) = (dc0 - dc1)(d2c0 - d2c1)/6")


if __name__ == "__main__":
    main()
