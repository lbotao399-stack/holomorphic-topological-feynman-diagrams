"""Direct segment extraction and ordered chambers for core 59, rank six."""

from collections import Counter
from itertools import combinations, product
from functools import cache
from pathlib import Path
from math import factorial, prod
import json, runpy
from flint import fmpq as Q

HERE = Path(__file__).resolve().parent
steps = runpy.run_path(str(HERE / "2026-12-14-wheels.py"))
source = runpy.run_path(str(HERE / "2026-12-14-stars.py"))
input_links = (
    "02",
    "01",
    "12",
    "34",
    "13",
    "14",
    "46",
    "26",
    "24",
    "25",
    "35",
    "23",
    "56",
    "45",
    "03",
)


def remove(graph, point):
    others = [p.replace(point, "") for p in graph if point in p]
    pairs = list(combinations(sorted(others), 2))
    assert len(pairs) == 3
    power = sum(v for p, v in graph.items() if point in p) // 2 - 15
    assert power >= 0
    delta = [(1, 1, 0), (1, 0, 1), (0, 1, 1)]
    terms = Counter(
        tuple(map(sum, zip(*items))) if items else (0, 0, 0)
        for items in product(delta, repeat=power)
    )
    for vals, mult in terms.items():
        R = {k: v for k, v in graph.items() if point not in k}
        num = []
        den = []
        for (i, j), r in zip(pairs, vals):
            k = next(h for h in others if h not in (i, j))
            f = 15 - graph["".join(sorted((point, k)))] + 2 * r
            assert f > 0
            key = i + j
            if key in R:
                num.extend([f, R[key]])
                den.append(f + R[key])
            R[key] = R.get(key, 0) + f
        yield R, mult * steps["quotient"](num, den, 0)


def prism(data):
    D = {k: v for k, v in data.items() if "2" not in k}
    for i in "1345":
        D["0" + i] = 30 - sum(v for k, v in data.items() if i in k)
    faces = ["130", "140", "540", "530", "534", "134"]
    graph = {}
    for k, v in D.items():
        ij = "".join(str(i) for i, F in enumerate(faces) if set(k) <= set(F))
        assert len(ij) == 2
        graph[ij] = 15 - v
    # On the prism graph, 5 is the face 134, hub 4 is the face 534.
    factor = steps["quotient"](list(data.values()), list(D.values()), 4)
    for T, z in remove(graph, "5"):
        rim = tuple(T[k] for k in ("01", "12", "23", "03"))
        hub = tuple(T[k] for k in ("04", "14", "24", "34"))
        assert len(T) == 8
        yield (rim, hub), z * factor


@cache
def ordered(rim, hub):
    p, q, count, margin = steps["radial"](rim, hub, 0)
    v = steps["evaluate"](p, q)
    mult = 8 * steps["quotient"](hub, [], 2)
    assert v[4] == 0 and v[6] == 0
    return count, margin, v[0] * mult, v[2] * mult


def run():
    w = [-int(i in (0, 1, 14, 6, 7, 12)) for i in range(15)]
    answer = source["evaluate"](3691, [0, 3, 1, 2], (w, -28))
    assert len(answer["face"]) == 6
    totals = [Q(0), Q(0)]
    controls = []
    charts = 0
    minimum = 10**6
    terms = 0
    for powers, y in answer["face"]:
        modes = Counter()
        for A, u in remove(
            dict(zip(input_links, [2 * int(z + 1) for z in powers])), "0"
        ):
            for B, v in remove(A, "6"):
                for key, t in prism(B):
                    modes[key] += u * v * t
                    terms += 1
        current = [Q(0), Q(0)]
        for key, z in modes.items():
            new = ordered.cache_info().misses
            c, m, b, d = ordered(*key)
            if new != ordered.cache_info().misses:
                charts += c
            minimum = min(m, minimum)
            current[0] += z * b
            current[1] += z * d
        for i, r in enumerate(current):
            totals[i] += Q(y) * r
        controls.append(list(map(str, current)))
    return dict(
        face=answer,
        terms=terms,
        wheels=ordered.cache_info().misses,
        paths=charts,
        margin=minimum,
        controls=controls,
        value=list(map(str, totals)),
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, default=int))
