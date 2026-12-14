"""Independent 19-segment and ordered radial tests at core 41."""

from collections import Counter
from itertools import product
from pathlib import Path
from hashlib import sha256
import runpy
import json
from flint import fmpq as Q

HERE = Path(__file__).resolve().parent
test = runpy.run_path(str(HERE / "2026-12-14-wheels.py"))
source = runpy.run_path(str(HERE / "2026-12-14-stars.py"))
DB = test["DIR"] / "smaller.jsonl"
w = (3, 0, 0, 3, 0, 0, 0, 0, 0, 3, 3, -4, -4, 0, -4)


def face():
    from flint import fmpz_mpoly_ctx
    from math import prod

    T = fmpz_mpoly_ctx.get([f"T{i}" for i in range(15)]).gens()
    x, y, z, u = T[4], T[6], T[7], T[8]
    chart = (
        T[1]
        * T[2] ** 3
        * T[11] ** 4
        * T[12] ** 5
        * T[14] ** 5
        * (T[1] * T[2] + T[1] * T[5] + T[2] * T[5]) ** 3
    )
    chart *= x * u * (x + z + u) ** 2 * (y * (x + z + u) + 3 * x * u + z * u)
    coeff = {tuple(map(int, a)): int(b) for a, b in chart.to_dict().items()}
    signed = [
        [tuple(x + 1 for x in k), str(Q(v, 36)), str(Q(v, 144))]
        for k, v in sorted(coeff.items())
    ]
    rows = []
    for pt in [
        [i + 1 for i in range(15)],
        [1 + (i * i + 2 * i + 3) % 11 for i in range(15)],
    ]:
        sums = Counter()
        for i, word, Z in map(json.loads, DB.read_text().splitlines()):
            if source["G"][i]["core"] != 41 or i < 302:
                continue
            data = source["evaluate"](i, word, (w, -56), pt)
            val = sum((Q(a) for _, a in data["face"]), Q(0))
            assert bool(val) == (i == 303)
            rows.append([i, word, pt, data["partitions"], str(val)])
            for j, k in Z:
                sums[j] += Q(k) * val
        num = sum(t * prod(x**n for x, n in zip(pt, e)) for e, t in coeff.items())
        assert sums[2] == 4 * sums[4] == Q(num, 36)
    return rows, signed


def radial(a, b, c, d, j, k, l):
    assert a + b + c + d == 10 and j + k + l == 4 and b <= 2
    rim = (5 + 2 * j, 5 + 2 * l + 2 * b, 13, 13)
    hub = (2 * a, 2 * c, 2 * d, 2)
    n, m, path, mincut = test["radial"](rim, hub, 3 - k)
    v = test["evaluate"](n, m)
    assert not v[0]
    # Gamma factors before the three merges. The three
    # conjugate pairs at vertex two cancel.
    nums = [13, 2, 2, 2 * a, 2 * c, 2 * d, 2, 2, 2 * b, 3 + 2 * j, 3 + 2 * k, 5 + 2 * l]
    scale = 8 * (1 if 0 in (j, k, l) else 2) * test["quotient"](nums, rim, 0)
    return [v[2 * i + 2] * scale for i in range(3)], path, mincut


def evaluate(groups):
    controls = []
    counts = 0
    totals = [[Q(0)] * 3 for _ in range(2)]
    for (a, b, c, d), weights in sorted(groups.items()):
        for j, k, l in product(range(3), repeat=3):
            if j + k + l != 4:
                continue
            values, n, minimum = radial(a, b, c, d, j, k, l)
            controls.append([a, b, c, d, j, k, l, n, minimum, *map(str, values)])
            counts += n
            for t, A in enumerate(weights):
                for i, z in enumerate(values):
                    totals[t][i] += A * z
    return controls, counts, [list(map(str, v)) for v in totals]


def signs(signed):
    assert len(signed) == 190
    groups = {}
    for a, t, u in signed:
        h = 2 * (a[1] + a[2]) - 15
        assert h + 2 * a[0] + 2 * a[5] == 13
        assert [a[i] for i in [0, 3, 9, 10, 11, 12, 13, 14]] == [1, 1, 1, 1, 5, 6, 1, 6]
        scale = test["quotient"](
            [15 - 2 * a[1], 15 - 2 * a[2], h, 2 * a[0], 2 * a[5]], [15 - h, 13], 2
        )
        key = tuple(a[i] for i in (4, 6, 7, 8))
        v = groups.setdefault(key, [Q(0), Q(0)])
        v[0] += scale * Q(t)
        v[1] += scale * Q(u)
    assert len(groups) == 19
    return groups


def result(rows, signed):
    terms, n, totals = evaluate(signs(signed))
    return dict(
        labels=rows,
        term_hash=sha256(json.dumps(signed, default=int).encode()).hexdigest(),
        ordered=n,
        tests=terms,
        combined=totals,
    )


if __name__ == "__main__":
    print(json.dumps(result(*face()), indent=2, default=int))
