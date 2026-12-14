"""Graph family 59. All exact coefficients plus signed colour and label checks."""

from collections import Counter
from functools import cache
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
from itertools import combinations, permutations
import sys, json
from flint import fmpq as Q, fmpq_mat
import periods, direct, complete, census
from complete import HERE

spec = spec_from_file_location("prism", HERE.parent / "unaligned/assemble.py")
prism = module_from_spec(spec)
sys.path.insert(0, str(HERE.parent / "unaligned"))
spec.loader.exec_module(prism)
sys.path.pop(0)
read, lines, shown, signs, ORD, PAIR, EVEN = (
    prism.read,
    prism.lines,
    prism.shown,
    prism.signs,
    prism.ORD,
    prism.PAIR,
    prism.EVEN,
)
IDS = range(59, 62)
COLUMNS = ("1", "pi^2", "zeta(3)", "pi^2 log(2)", "K", "pi^4")


@cache
def intervals():
    ivs = prism.intervals()
    return ivs + [(ivs[1][0] ** 2, ivs[1][1] ** 2)]


def normalize(row):
    a, b, c, d, e, f, g, h, i, j = row
    assert not any((a, e, f, g)) and 2 * h + 21 * i == 0
    return (b, c, h, i, j, d)


def stats(values):
    digest = sha256()
    w = []
    least = Q(1)
    scale = 10**36
    bounds = [(Q(int(scale * a), scale), Q(int(scale * b) + 1, scale)) for a, b in intervals()]
    for p in sorted(values):
        row = normalize(values[p])
        digest.update((str(p) + str(row) + "\n").encode())
        low = sum(c * iv[int(c < 0)] for c, iv in zip(row, bounds, strict=True))
        assert low > 0
        least = min(least, low)
        if len(w) < 5 and fmpq_mat(
            [list(normalize(values[k])) for k in w] + [list(row)]
        ).rank() > len(w):
            w.append(p)
    cols = [0, 1, 2, 4, 5]
    pivots = []
    for k in cols:
        if fmpq_mat([[normalize(values[j])[i] for i in pivots + [k]] for j in w]).rank() > len(
            pivots
        ):
            pivots.append(k)
    mat = fmpq_mat([[normalize(values[j])[i] for i in pivots] for j in w])
    return dict(
        count=len(values),
        digest=digest.hexdigest(),
        min_lower_scaled_1e24=int(least * 10**24),
        rank=len(w),
        columns=pivots,
        witnesses=w,
        minor=str(mat.det()),
    )


def geometric(coeffs, p, base):
    def cross(i, j):
        a, b = base[p[i]]
        c, d = base[p[j]]
        return a * d - b * c

    return [
        sum(
            Q(v[k]) * cross(0, 1) ** (6 - a - b) * cross(3, 2) ** a * cross(0, 2) ** b
            for a, b, *v in coeffs
        )
        for k in range(6)
    ]


def color(polynomials):
    colors = read("census/six_loop_colors.json")
    graphs = read("census/graphs_10.json")
    # Single word is tested by E12,E23,E34,E41. A pair of traces
    # uses E12,E34,E21,E43 in the same external order.
    outputs = {d: [Q(0)] * 6 for d in EVEN}
    pair = {d: [Q(0)] * 6 for d in range(7)}
    original = {}
    for i in IDS:
        labels = {}
        for p in permutations(range(4)):
            sign = (-1) ** sum(a > b for a, b in combinations(p, 2))
            a = geometric(polynomials[i], p, ORD)
            b = geometric(polynomials[i], p, PAIR)
            labels["".join(map(str, p))] = list(map(str, a))
            for row in colors[i]["bare"]:
                words = row["trace"]
                if not all(
                    (p[u] + len(words)) % 4 == p[v]
                    for t in words
                    for u, v in zip(t, t[1:] + t[:1])
                ):
                    continue
                for d, n in row["rank_coefficients"]:
                    weight = Q(sign * n, graphs[i]["aut"])
                    for k in range(6):
                        if d % 2 == 0:
                            outputs[d][k] += weight * a[k] / 64
                        pair[d][k] += weight * b[k] / 2
        original[i] = labels
    shifted = {d: list(pair[d]) for d in (2, 4, 6)}
    for k in range(6):
        assert pair[1][k] == -pair[0][k]
        shifted[2][k] -= pair[0][k] * 13 / 6 + pair[3][k] + 20 * pair[5][k]
    return outputs, pair, shifted, original


def report(raw, audit):
    scalar = {v: normalize(t) for v, t in raw.items()}
    audit["support"] = dict(
        Counter(" ".join(str(i) for i, t in enumerate(row) if t) for row in scalar.values())
    )
    audit["scalar"] = stats(raw)
    coeff = [[Q(0)] * 6 for _ in range(22)]
    data = complete.original()
    for v, *rows in data["rows"]:
        for i, c in enumerate(Q(x) for row in rows for x in row):
            for j, t in enumerate(scalar[tuple(v)]):
                coeff[i][j] += c * t
    audit["source_rank"] = fmpq_mat(coeff[:18]).rank()
    graph = {}
    for i in IDS:
        graph[i] = [
            [a, b, *map(str, row)]
            for (a, b), row in zip(data["basis"], coeff[(i - 59) * 6 : (i - 58) * 6], strict=True)
            if any(row)
        ]
    old, pair, shifted, labels = color(graph)
    assert all(old[d] == [v / 64 for v in coeff[18 + i]] for i, d in enumerate(EVEN))
    short = list(lines("paired-extra/smaller.jsonl"))
    prior = read("unaligned/evaluate.json")["shifted_finite_with_pi4_last"]
    finite = {}
    for d, row in shifted.items():
        check = [Q(0)] * 6
        for i, p, w in short:
            if i in IDS:
                for k, u in enumerate(geometric(graph[i], p, PAIR)):
                    check[k] += u * Q(dict(w).get(d, 0))
        assert row == check
        finite[d] = [a + Q(b) for a, b in zip(row, prior[str(d)], strict=True)]
    for path, record in (("paired/contacts.json", pair), ("paired-extra/shift.json", shifted)):
        for d in set(record).intersection(EVEN):
            check = [Q(0)] * 6
            for v, entries in read(path)["mixed"]["59"]:
                for k, u in enumerate(scalar[tuple(v)]):
                    check[k] += Q(dict(entries).get(d, 0)) * u
            assert check == record[d]
    mixed = (*IDS, 286, 287, 288, 383, 384, 385)
    remaining = [r for r in short if r[0] not in mixed]
    assert len(remaining) == 8971 and len(set(r[0] for r in remaining)) == 3966
    ivs = intervals()
    return dict(
        audit=audit,
        channels=COLUMNS,
        polynomial=graph,
        original_values=labels,
        original_divided_by_64=shown(old),
        paired_divided_by_two=shown(pair),
        shifted_increment=shown(shifted),
        shifted_finite=shown(finite),
        original_signs=signs(old, ivs),
        shifted_signs=signs(shifted, ivs),
        remaining=len(remaining),
        remaining_graphs=len(set(r[0] for r in remaining)),
        full_i6_computed=False,
    )


def rows(raw):
    return "".join(
        json.dumps([p, list(map(str, normalize(v)))], separators=(",", ":")) + "\n"
        for p, v in raw.items()
    )


def run():
    raw, audit = periods.scalar_values()
    labels = census.counts(direct.basis(), periods.interior())
    audit["labelled_diagonal"], audit["labelled_interior"] = labels
    audit["diagonal"] = stats(direct.basis())
    audit["interior"] = stats(periods.interior())
    return rows(raw), json.dumps(report(raw, audit), indent=2) + "\n"


if __name__ == "__main__":
    scalars, out = run()
    if sys.argv[1:] == ["--check"]:
        assert scalars == (HERE / "periods.jsonl").read_text()
        assert out == (HERE / "evaluate.json").read_text()
        print("Verified all 433 scalar periods and all graph coefficients.")
    elif sys.argv[1:] == ["--rows"]:
        print(scalars, end="")
    else:
        assert len(sys.argv) == 1
        print(out, end="")
