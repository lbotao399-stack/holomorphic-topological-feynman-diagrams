"""Dual evaluation of the third curvature term without choosing primitive coefficients."""

from collections import Counter
from fractions import Fraction
from math import factorial
from functools import cache
from itertools import chain, combinations
import json
from pathlib import Path
from random import Random
import runpy
import subprocess
import sys

from flint import fmpz_mat, nmod_mat

base = Path(__file__).resolve().parents[2] / "explore/sugra-11d-qme"
curvature = base / "curvature-coupling"
current = base / "collaboration/current_complex"
columns = list(runpy.run_path(str(curvature / "weight-two/orbits.py"))["candidates"](6, True))
axes = tuple(tuple(int(i == j) for i in range(5)) for j in range(5))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def scale(c, v):
    return tuple(c * x for x in v)


def sumv(*vec):
    return tuple(map(sum, zip(*vec)))


def unshuffle(items, k):
    for left in combinations(range(len(items)), k):
        right = [j for j in range(len(items)) if j not in left]
        sign = (-1) ** sum(i > j for i in left for j in right)
        yield sign, tuple(items[i] for i in left), tuple(items[i] for i in right)


@cache
def curvature_wave(fields):
    p, u = zip(*fields)
    m = sumv(*p)
    c = int(fmpz_mat([[dot(a, b) for b in u] for a in p]).det())
    if not c:
        return m, (0,) * 5
    # First row = potential. Remaining rows are the original four momenta.
    v = tuple(c * int(fmpz_mat([e, *p]).det()) for e in axes)
    assert not dot(m, v)
    return m, v


def append(terms, weight, six, c):
    if not weight or not any(c) or any(not any(u) or not any(p) for p, u in six):
        return
    assert all(not dot(p, u) for p, u in six)
    # Order the arguments after each insertion.
    neg = sum(a > b for j, a in enumerate(six) for b in six[j + 1 :])
    terms[tuple(sorted(six)), c] += weight * (-1) ** neg


def equation(fields, c):
    terms = Counter()
    if len(fields) == 6:
        append(terms, 1, fields, c)
        return terms, 0
    # [Q_tree,Q_P] on X. The odd derivatives act from the left.
    for s, ((p, u),), rest in unshuffle(fields, 1):
        append(terms, s, rest, scale(sum(dot(u, t) for t, v in rest), c))
        append(terms, -s, rest, scale(dot(u, c), p))
    for s, ((p, u), (q, v)), rest in unshuffle(fields, 2):
        bracket = sumv(scale(dot(u, q), v), scale(-dot(v, p), u))
        append(terms, -s, ((sumv(p, q), bracket),) + rest, c)
    rhs = 0
    for s, left, right in unshuffle(fields, 4):
        j = curvature_wave(left)
        if any(j[1]):
            rhs += s * dot(c, curvature_wave((j,) + right)[1])
    return terms, rhs


def probes():
    rng = Random(7919)

    def draw():
        return tuple(rng.randrange(-1, 2) for i in range(5))

    def wave():
        while True:
            p = draw()
            a, b, d, e = rng.sample(range(5), 4)
            v = [0] * 5
            v[a], v[b], v[d], v[e] = p[b], -p[a], p[e], -p[d]
            if any(v):
                return p, tuple(v)

    for n, count in [(7, 164), (6, 185)]:
        for _ in range(count):
            yield equation(tuple(wave() for i in range(n)), draw())


def samples():
    fixture = runpy.run_path(str(current / "mixed_six_conserving.py"))
    sets = [
        [(a, 0, i) for i, a in enumerate(fixture["WEIGHTS"]) if a],
        [
            tuple(map(int, line.split()))
            for line in (current / "mixed_six_weights.tsv").read_text().splitlines()
        ],
    ]
    assert list(map(len, sets)) == [60, 77]
    transverse = [
        [(1, 0, 0), (0, 1, 0), (0, 0, 1), (0, 1, 1), (1, 1, 0), (1, 0, 1)],
        [(1, 0, 0), (1, 1, 1), (0, 1, 0), (1, 1, -1), (0, 0, 1), (1, 0, 1)],
    ]
    x, y = axes[:2]
    for h, data in enumerate(sets):
        out = [Counter(), Counter()]
        for weight, choice, mask in data:
            triples = transverse[h]
            p = [scale(s, v) for s, v in zip((1, 1, -1, 1, -1, -1), triples)] if not h else triples
            r = scale(-1, sumv(*p)) if not h else ((1, 0, -1), (0, 1, 1))[choice]
            waves = []
            for i, u in enumerate(triples):
                t = i // 2 if h else next(j for j, a in enumerate(u) if a)
                d = (t + 1 + ((mask >> i) & 1)) % 3
                v = [0] * 3
                v[t], v[d] = -u[d], u[t]
                waves.append(((0, 0, *p[i]), (0, 0, *v)))
            # For the marked momentum use symmetric coefficient extraction.
            for a in (-1, 1):
                vectors = ((x, y), (y, scale(-1, x)), ((a, 0, *r), y), *waves)
                for s, j, b in unshuffle(vectors, 4):
                    append(out[0], a * weight * s, (curvature_wave(j),) + b, x)
                for s, j, b in unshuffle(vectors, 6):
                    q = sumv(*(p for p, u in j))
                    pair = tuple(dot(x, curvature_wave(((q, e),) + b)[1]) for e in axes)
                    append(out[1], a * weight * s, j, pair)
        yield out[0], 0
        yield out[1], 0


def txt(x):
    return " ".join(map(str, x)) + "\n"


def evaluate(file, fn):
    header = txt([len(columns)]) + "".join(map(txt, columns))
    outputs = []
    for terms, right in fn:
        cases = [(case, z) for case, z in terms.items() if z]
        data = header
        for (six, c), z in cases:
            p, u = zip(*six)
            data += txt(chain(*p, *u, c))
        rows = subprocess.check_output([file], input=data, text=True).splitlines()
        assert len(rows) == len(cases)
        out = [0] * len(columns)
        for (_, z), row in zip(cases, rows):
            for i, x in enumerate(map(int, row.split())):
                out[i] += z * x
        outputs.append(out + [right])
    return outputs


def pivots(m):
    a, r = m.rref()
    return [next(i for i, x in enumerate(row) if x) for row in a.tolist()[:r]]


def main(file):
    equations = evaluate(file, probes())
    responses = evaluate(file, samples())
    tests = [r[:-1] for r in equations[:164]]
    evaluation = [r[:-1] for r in equations[164:]]
    H = nmod_mat(evaluation, 65537)
    # The 368 columns span this entire 164-dimensional current space.
    assert (
        H.rank() == 164 == json.loads((curvature / "weight-two/ranks.json").read_text())["current"][6]
    )
    n = nmod_mat(tests, 65537)
    rs = pivots(n.transpose())
    cs = pivots(n)
    assert len(rs) == len(cs) == 140
    # Recover all four individual functionals using only values of the differential.
    pairings = [r[:-1] for r in responses]
    square = fmpz_mat([[tests[i][j] for i in rs] for j in cs])
    target = fmpz_mat([[pair[j] for pair in pairings] for j in cs])
    dual = square.solve(target).transpose()
    assert dual * fmpz_mat([tests[i] for i in rs]) == fmpz_mat(pairings)
    raw = [a / 2 for a in (dual * fmpz_mat([[equations[i][-1]] for i in rs])).entries()]
    factor = (-7) * factorial(3) * factorial(6) * factorial(2)
    values = [-factor * sum(raw[j : j + 2]) for j in (0, 2)]
    ratio = runpy.run_path(str(current / "mixed_six_conserving.py"))["CLASS_RATIO"]
    assert values[1] == ratio * values[0]
    # Pi^10 stripped, physical coupling stripped. Use the five amplitudes only here.
    graph = (
        -sum(
            map(
                Fraction,
                [
                    "3568529267/12168702",
                    "390374345071/1338557220",
                    "130687286941/514829700",
                    "1673839750871/20078358300",
                    "344930551643/4015671660",
                ],
            )
        )
        / 4096
    )
    k = int(str(values[0]))
    response = Fraction(k, 4 * 256 * 24**3)
    assert graph + response == 0 and graph - response == Fraction(-63, 128)
    print(
        json.dumps(
            dict(
                oscillatory_total=str(graph + response),
                real_exponential_total=str(graph - response),
                columns=len(columns),
                probe_rows=H.nrows(),
                rank_mod_65537=H.rank(),
                differential_minor_size=square.nrows(),
                minor_mod_65537=int(square.det()) % 65537,
                dual_identities=len(pairings) * len(columns),
                samples=[60, 77],
                raw_insertions=list(map(str, raw)),
                normalized=list(map(str, values)),
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    main(sys.argv[1])
