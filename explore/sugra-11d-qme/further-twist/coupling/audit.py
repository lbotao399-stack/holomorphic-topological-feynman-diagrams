"""Audit the two Laurent minors using only Python's standard library.

Pass the compiled replay executable as the first argument. By default the
two input files are read from this script's directory. The full elimination
supplies the pivot products. Here we independently calculate the permutation
signs, check every test and column, and compare selected signed integers
before modular reduction.
"""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, permutations, product
from math import factorial, prod
from pathlib import Path
from subprocess import check_output

# The recorded pivot products are inputs from the full elimination.
# The permutation sign below depends only on the ordered pivot indices.
SIZE = {5: 20144, 6: 4622}
PIVOT_PRODUCT = {5: 91, 6: 128}
PRIME = 251

# Zero-based row and column numbers. Include both signs and zero for
# each compatible pair of row and column cost profiles. Then use the same
# one-mark column on different row types, including the final two blocks.
SAMPLES = {
    5: (
        (7, 18423),
        (138, 18460),
        (531, 18447),
        (7, 18485),
        (793, 18481),
        (1317, 18516),
        (7, 18598),
        (138, 18606),
        (924, 18596),
        (7, 18616),
        (138, 18620),
        (2365, 18622),
        (0, 9553),
        (128, 9681),
        (1934, 11486),
        (2595, 12240),
        (7, 11884),
        (924, 12143),
        (2663, 18598),
        (5021, 18597),
        (8774, 18596),
        (2663, 18616),
        (3711, 18626),
        (5021, 18622),
        (5648, 11873),
        (6779, 13341),
        (2794, 11921),
        (2662, 6554),
        (3149, 7047),
        (5676, 7416),
        (12284, 18838),
        (12778, 19332),
        (12103, 7009),
        (13526, 9564),
        (13657, 9601),
        (13919, 9675),
        (13526, 11884),
        (14050, 12032),
        (16408, 12698),
        (13526, 6565),
        (13657, 6602),
        (14312, 6787),
        (13521, 0),
        (14247, 728),
        (14975, 1456),
        (6597, 6554),
        (12557, 6554),
        (19556, 6554),
        (2019, 9601),
        (18222, 9601),
        (10255, 12698),
        (17535, 12698),
        (2102, 20073),
        (15767, 20073),
        (9341, 20143),
        (17985, 20143),
        (20066, 6547),
        (20072, 6553),
    ),
    6: (
        (4618, 4618),
        (4619, 4619),
        (531, 4621),
        (1, 0),
        (256, 256),
        (513, 513),
    ),
}
MARK_CONTROLS = {(13521, 0), (14247, 728), (20066, 6547), (20072, 6553)}
SIGN_CONTROLS = {
    5: {(138, 18460), (924, 12143), (13657, 9601), (20066, 6547)},
    6: {(256, 256)},
}


def row(b, code):
    """Each test is an ordinary monomial times a vector or a skew pair."""
    mark = tuple(map(int, code[: 2 * b]))
    assert b in (0, 1) and (not b or 0 <= mark[0] < mark[1] < 5)
    jets = []
    i = 2 * b
    while i < len(code):
        cost = int(code[i])
        assert 1 <= cost <= 6
        j = i + 2 + cost // 2
        k = j + 1 + cost % 2
        assert k <= len(code)
        d = tuple(map(int, code[i + 1 : j]))
        v = tuple(map(int, code[j:k]))
        assert all(0 <= a < 5 for a in d + v) and tuple(sorted(d)) == d
        if len(v) == 1:
            assert v[0] not in d  # divergence-free
        else:
            assert v[0] != v[1] and set(d) <= set(v)  # closed
        jets.append((d, v))
        i = k
    return mark, jets


def column(code):
    """Volume labels occur five times. Every other label is a contraction."""
    assert code[0] in "ABC"
    marks, volumes = (ord(c) - ord("A") for c in code[:2])
    assert 0 < volumes <= 8
    upper = Counter(range(volumes, volumes + 2 * marks))
    lower = Counter()
    slots = []
    i = 2
    while i < len(code):
        cost = int(code[i])
        assert 1 <= cost <= 8
        j = i + 3 + cost // 2 + cost % 2
        assert j <= len(code)
        labels = tuple(ord(c) - ord("A") for c in code[i + 1 : j])
        assert all(0 <= a < 12 for a in labels)
        slots.append((cost, labels))
        if cost % 2 == 0:
            upper[labels[0]] += 1
            labels = labels[1:]
        lower.update(labels)
        i = j
    assert volumes + len(upper) <= 12
    assert upper == Counter(range(volumes, volumes + len(upper)))
    assert lower == Counter({i: 5 for i in range(volumes)}) + upper
    return marks, volumes, slots


def profile(q, b, costs):
    costs = tuple(sorted(costs))
    x = sum(c % 2 == 0 for c in costs)
    assert len(costs) == q + 5 + b and sum(costs) + b == 15
    assert len(costs) <= 11
    assert q - 5 - x < -1
    return b, costs


def entry_bound(target, source):
    """Return zero on incompatible profiles, an integer majorant otherwise."""
    b, costs = target
    marks, desired = source
    factor = 0
    for i, c in enumerate(costs):
        rest = list(costs)
        rest.pop(i)
        if marks == b + 1 and c > 1 and tuple(sorted([*rest, c - 1])) == desired:
            # A vector has four possible constant partners. A skew pair
            # admits three complementary pairs in the wedge.
            factor += 4 * (1 + c // 2) if c % 2 == 0 else 3
        if marks == b:
            for j in range(i, len(rest)):
                joined = rest.copy()
                joined[j] += c
                if tuple(sorted(joined)) == desired:
                    # At most r differentiations of order r-1, or a single
                    # order-r wedge. The Taylor factors cost at most r!.
                    factor += factorial(2 + c // 2 + rest[j] // 2)
    factor *= 2**marks * factorial(marks)
    for c, count in Counter(desired).items():
        orientations = factorial(c // 2 + 1) * 2 ** (c % 2)
        assert count * orientations <= 64
        factor *= factorial(count) * orientations**count
    return factor


def sign(indices):
    return (-1) ** sum(i > j for i, j in combinations(indices, 2))


def multiplicity(d):
    return prod(factorial(n) for n in Counter(d).values())


def bracket(left, right):
    """Polarize the vector commutator, the wedge and minus d i_X F."""
    (d, u), (e, v) = left, right
    if len(u) == len(v) == 1:
        for i, a in enumerate(e):
            if a == u[0]:
                yield d + e[:i] + e[i + 1 :], v, -1
        for i, a in enumerate(d):
            if a == v[0]:
                yield e + d[:i] + d[i + 1 :], u, 1
    elif len(u) == len(v) == 2:
        if len(set(u + v)) == 4:
            (a,) = set(range(5)) - set(u + v)
            yield d + e, (a,), sign((a,) + u + v)
    else:
        if len(u) == 2:
            u, v = v, u
        if u[0] in v:
            k = v.index(u[0])
            # Differentiate the entire contraction, using closedness.
            for i, a in enumerate(d + e):
                if a != v[1 - k]:
                    yield (d + e)[:i] + (d + e)[i + 1 :], (a, v[1 - k]), (-1) ** (k + 1)


def polarize(marks, exchange):
    # The two ordered assignments are distinct even on repeated inputs.
    for ordered in permutations(marks) if exchange else [marks]:
        for pairs in product(*[(m, m[::-1]) for m in ordered]):
            yield sum(pairs, ()), prod(sign(m) for m in pairs)


def entry(b, test, code, *, exchange=True, graded=True):
    external, jets = row(b, test)
    marks, volumes, slots = column(code)
    odd = frozenset(i for i, (_, v) in enumerate(jets) if len(v) == 1)
    all_ids = frozenset(range(len(jets)))
    raw = defaultdict(Counter)

    def put(ids, d, v, coeff, active=False, bound=()):
        cost = 2 * len(d) + len(v) - 3
        if cost < 1:
            return
        coeff *= multiplicity(d)
        for p in sorted(set(permutations(d))):
            if len(v) == 1:
                raw[cost][active, ids, v + p, bound] += coeff
            else:
                raw[cost][active, ids, p + v, bound] += coeff
                raw[cost][active, ids, p + v[::-1], bound] -= coeff

    # Evaluate the product of linear slots with exactly one active slot.
    # All powers here are ordinary monomials. Divide by the test Taylor
    # factorials once, after extracting the coefficient on every test.
    for i, (d, v) in enumerate(jets):
        put((i,), d, v, 1)
    kept = [external] if external else []
    if marks == b + 1:
        for f in combinations(range(5), 2):
            for i, jet in enumerate(jets):
                for d, v, coeff in bracket(jet, ((), f)):
                    for labels, s in polarize([f, *kept], exchange):
                        put((i,), d, v, coeff * s, True, labels)
    else:
        assert marks == b
        for i, j in combinations(range(len(jets)), 2):
            for d, v, coeff in bracket(jets[i], jets[j]):
                for labels, s in polarize(kept, exchange):
                    put((i, j), d, v, coeff * s, True, labels)

    # Reduce every individual slot first, keeping the occupied components
    # for each volume and the forced component for each paired index.
    blocks = []
    for cost, labels in slots:
        block = Counter()
        for (active, ids, digits, bound), coeff in raw[cost].items():
            if not coeff:
                continue
            pieces = defaultdict(tuple)
            for k, a in enumerate(bound, start=volumes):
                pieces[k] += (a,)
            for k, a in zip(labels, digits, strict=True):
                pieces[k] += (a,)
            data = []
            for k, values in sorted(pieces.items()):
                if k < volumes:
                    if len(set(values)) != len(values):
                        break
                    coeff *= sign(values)
                    data.append((k, tuple(sorted(values))))
                elif len(set(values)) == 1:
                    data.append((k, values[:1]))
                else:
                    break
            else:
                block[active, ids, tuple(data)] += coeff
        blocks.append([(state, z) for state, z in block.items() if z])

    @lru_cache(maxsize=8192)
    def expand(j, used, changed, state):
        if j == len(slots):
            return int(changed and used == all_ids)
        total = 0
        before = odd & used
        for (active, ids, data), coeff in blocks[j]:
            if (changed and active) or not used.isdisjoint(ids):
                continue
            # Move the odd derivation past earlier vectors. Then put the
            # vector test labels and the occupied volume entries in order.
            power = active * len(before) if graded else 0
            power += sum(i > t for i in before for t in ids if t in odd)
            update = list(state)
            for k, values in data:
                old = state[k]
                if k >= volumes:
                    if old and old != values:
                        break
                    update[k] = values
                else:
                    if any(t in old for t in values):
                        break
                    power += sum(i > t for i in old for t in values)
                    update[k] = tuple(sorted(old + values))
            else:
                total += (
                    (-1) ** power
                    * coeff
                    * expand(j + 1, used.union(ids), active or changed, tuple(update))
                )
        return total

    value = expand(0, frozenset(), False, ((),) * 12)
    expand.cache_clear()
    scale = prod(multiplicity(d) for d, _ in jets)
    assert value % scale == 0
    return value // scale


def permutation_sign(pivots):
    # Each cycle of length k contributes k-1 transpositions.
    assert sorted(pivots) == list(range(len(pivots)))
    seen = set()
    cycles = 0
    for i in range(len(pivots)):
        if i not in seen:
            cycles += 1
            while i not in seen:
                seen.add(i)
                i = pivots[i]
    return cycles, (-1) ** (len(pivots) - cycles)


def check(q, root, executable, logs):
    name = f"into{q}"
    lines = (root / f"{name}.txt").read_text(encoding="ascii").splitlines()
    n = SIZE[q]
    assert lines[0].split() == [str(q), str(n)] and len(lines) == 1 + 2 * n
    tests, columns, pivots = [], [], []
    targets, sources = [], []
    for line in lines[1 : n + 1]:
        count, code = line.split()
        b = int(count)
        _, jets = row(b, code)
        costs = [2 * len(d) + len(v) - 3 for d, v in jets]
        targets.append(profile(q, b, costs))
        tests.append((b, code))
    for line in lines[n + 1 :]:
        pivot, code = line.split()
        marks, _, slots = column(code)
        sources.append(profile(q - 1, marks, (c for c, _ in slots)))
        pivots.append(int(pivot))
        columns.append(code)

    cycles, parity = permutation_sign(pivots)
    assert parity == {5: 1, 6: -1}[q]
    counts = Counter(b for b, _ in sources)
    sizes = " ".join(str(counts[b]) for b in range(3))
    value = PIVOT_PRODUCT[q]
    det = (parity * value) % PRIME
    print(name, "rows", n, "columns by mark count", sizes)
    print(
        "cycles",
        cycles,
        "pivot sign",
        parity,
        "recorded product",
        value,
        "signed determinant",
        det,
        "mod",
        PRIME,
    )
    if logs:
        log = (root / f"{name}.log").read_text(encoding="ascii").splitlines()
        assert log[-2] == f"columns by marks {sizes}"
        assert (
            log[-1] == f"rank {n} pivot product {value} determinant {det} mod {PRIME}"
        )

    # Determine every Python value before requesting the C++ integers.
    coverage = defaultdict(set)
    predictions = {}
    marks_changed, signs_changed = {}, {}
    queries = []
    for i, j in SAMPLES[q]:
        b, test = tests[i]
        word = columns[j]
        assert (i, j) not in predictions
        z = entry(b, test, word)
        predictions[i, j] = z
        coverage[targets[i], sources[j]].add((z > 0) - (z < 0))
        if q == 5 and (i, j) in MARK_CONTROLS:
            altered = entry(b, test, word, exchange=False)
            assert sources[j][0] == 2 and z != altered
            marks_changed[i, j] = altered
        if (i, j) in SIGN_CONTROLS[q]:
            altered = entry(b, test, word, graded=False)
            assert z != altered
            signs_changed[i, j] = altered
        queries.append(f"{q} {b} {test} {word}\n")
    bounds = {(t, s): entry_bound(t, s) for t in set(targets) for s in set(sources)}
    expected = {key for key, bound in bounds.items() if bound}
    assert set(coverage) == expected
    assert all(outcomes == {-1, 0, 1} for outcomes in coverage.values())
    assert q == 6 or set(marks_changed) == MARK_CONTROLS
    assert set(signs_changed) == SIGN_CONTROLS[q]
    assert max(bounds.values()) < 2**62
    assert (PRIME - 1) + n * (PRIME - 1) ** 2 < 2**32
    print("absolute profile bound", max(bounds.values()))
    actual = check_output([executable, "--entries"], input="".join(queries), text=True)
    print("row column row_marks column_marks signed_value")
    for ((i, j), z), cpp in zip(
        predictions.items(), map(int, actual.split()), strict=True
    ):
        assert z == cpp, (name, i, j, z, cpp)
        print(i, j, targets[i][0], sources[j][0], z)
    print(
        "signed agreements", len(predictions), "compatible profile pairs", len(expected)
    )
    for (i, j), altered in marks_changed.items():
        print("without mark exchange", i, j, predictions[i, j], "becomes", altered)
    for (i, j), altered in signs_changed.items():
        print(
            "without odd derivation sign", i, j, predictions[i, j], "becomes", altered
        )


def main():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument(
        "directory", type=Path, nargs="?", default=Path(__file__).resolve().parent
    )
    parser.add_argument(
        "--logs",
        action="store_true",
        help="also compare the last two lines of each full replay log",
    )
    args = parser.parse_args()
    for q in (5, 6):
        check(q, args.directory, args.executable.resolve(), args.logs)


if __name__ == "__main__":
    main()
