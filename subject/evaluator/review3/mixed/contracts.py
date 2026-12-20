"""Check admission by signed row ranks, cost counts and invalid requests."""

import sys
from contextlib import contextmanager
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial

import sympy as sp
from forms import api, request


def direct_admission(edges, dirs):
    # Compute the rank of each restriction directly. This enumerates JOINT
    # sign patterns and does not extend partial bases or optimize per axis.
    n = len(edges)
    vertices = range(max(map(max, edges)) + 1)
    choices = [tuple(product((-1, 1), repeat=n)) if "eta" in d else [(1,) * n] for d in dirs]
    masks = [s for size in range(1, n) for s in combinations(range(n), size)]
    outcomes = []
    for joint in product(*choices):
        losses = [0] * len(masks)
        for d, signs in zip(dirs, joint, strict=True):
            free = [v for v in vertices if v not in d["fixed"]]
            mat = sp.Matrix(
                n,
                len(free),
                lambda e, k, free=free, signs=signs: (
                    int(free[k] == edges[e][0]) - signs[e] * int(free[k] == edges[e][1])
                ),
            )
            if mat.rank() != len(free):
                break
            for i, s in enumerate(masks):
                losses[i] += len(s) - mat.extract(s, range(len(free))).rank()
        else:
            outcomes.append(all(m < len(s) for m, s in zip(losses, masks, strict=True)))
    return outcomes


@contextmanager
def determinants():
    mod = sys.modules["htk_mixed_heat"]
    counts = {"_minors": 0, "_images": 0, "_support_checks": 0}
    original = mod.det

    def count(*args, **kw):
        frame = sys._getframe(1)
        while frame.f_code.co_name not in counts:
            frame = frame.f_back
        counts[frame.f_code.co_name] += 1
        return original(*args, **kw)

    try:
        mod.det = count
        yield counts
    finally:
        mod.det = original


def admission():
    determinants_used = 0
    counts = {"admitted": 0, "rejected": 0, "singular": 0, "pattern-dependent": 0}
    graphs = [
        [(0, 1), (1, 2)],
        [(0, 1), (1, 2), (2, 0)],
        [(0, 1), (1, 2), (2, 0), (0, 1)],
        [(0, 1), (1, 2), (2, 3), (3, 0)],
    ]
    for edges in graphs:
        n, nv = len(edges), 1 + max(map(max, edges))
        vertices = range(nv)
        for nh in range(nv + 1):
            nr = 2 * nv - n - 1 - nh
            if not 0 <= nr <= nv:
                continue
            for fh, fr in product(combinations(vertices, nh), combinations(vertices, nr)):
                h = {
                    "kind": "hol",
                    "fixed": {v: (0, 0) for v in fh},
                    "source": {v: v + 1 for v in vertices if v not in fh},
                }
                r = {"kind": "real", "fixed": {v: 0 for v in fr}, "eta": 1}
                kw = request(edges, [h, r], "local")
                outcomes = direct_admission(edges, [h, r])
                bound = api.cost_estimate(**kw, level=2)["bound"]
                assert bound["subset_tests"] == 2**n - 2
                assert bound["joint_images"] == 2**n
                assert bound["series_cells"] == 3 * factorial(n) * 2**n
                per = bound["admission_minors_per_direction_image"]
                assert per == [comb(n, nv - nh), comb(n, nv - nr)]
                try:
                    with determinants() as actual:
                        result = api.evaluate(**kw)
                except ValueError as err:
                    assert "(MA)" in str(err) and not all(outcomes), (kw, err)
                    counts["rejected"] += 1
                    counts["pattern-dependent"] += int(any(outcomes))
                else:
                    assert all(outcomes)
                    if outcomes:
                        counts["admitted"] += 1
                    else:
                        assert (
                            result.series.interval(0).lower == result.series.interval(0).upper == 0
                        )
                        counts["singular"] += 1
                limit = per[0] + 2**n * per[1]
                determinants_used += actual["_support_checks"]
                assert actual["_support_checks"] <= limit
                if outcomes:
                    assert actual["_support_checks"] == limit
    assert all(counts.values())
    print("local admission determinants counted:", determinants_used)
    print("direct joint-image rank checks:", counts)


def fibre_cost():
    # All images have full column rank, so the count is attained.
    edges = [(0, 1), (1, 2), (2, 0)]
    for b in range(3):
        d = {"kind": "real", "fixed": {v: v for v in range(b, 3)}, "eta": (1, -1, 1)}
        row = request(edges, [d], "fibre", word={(0, 0): 2, (1, 0): 1}, t=(1, 2, 3))
        bound = api.cost_estimate(**row)["bound"]
        with determinants() as counts:
            api.evaluate(**row)
        assert counts["_support_checks"] == 0
        assert bound["admission_minors_per_direction_image"] == [0]
        assert counts["_minors"] == 8 * bound["minors_per_direction_image"][0]
        assert counts["_images"] == 8 * bound["exterior_minors_per_direction_image"][0]
        assert counts["_images"] == 8 * comb(6 - b, 3 - b)
        assert bound["wick_states_per_minor"] == [2**6]
        print(
            f"fibre cost b={b}: {counts['_minors']} scalar, {counts['_images']} exterior determinants"
        )


def errors():
    d = {"kind": "real", "fixed": {1: 0}, "source": {0: 1}}
    edge = [(0, 1)]
    kw = request(edge, [d], "uv", limits=(1, 2))
    bad = [
        kw | update
        for update in (
            {"cutoffs": (0, 1)},
            {"cutoffs": (2, 1)},
            {"cutoffs": (1, None)},
            {"cutoffs": (1, 1.5)},
            {"method": "exact"},
            {"width": 0},
            {"width": True},
            {"lam": []},
            {"boundary": {}},
            {"fixed": []},
            {"kappa": []},
            {"word": {(1, 0): 1}},
            {"word": {(0, 1): 1}},
            {"word": {(0, 0): F(1, 2)}},
        )
    ]
    bad.extend(
        [
            request(edge, [d], "local", word={(0, 0): 1}),
            request(edge, [d], "local", limits=(1, 2)),
            request(edge, [dict(d, source={1: 1})], "local"),
            request(edge, [dict(d, fixed={1: 3})], "local"),
            request(edge, [dict(d, eta=0)], "local"),
            request(edge, [dict(d, anti={0: 1})], "local"),
            request(edge, [dict(d, source={True: 0})], "local"),
            request(edge, [dict(d, source={2: 0})], "local"),
            request(edge, [dict(d, source={0: 1.0})], "local"),
            request(edge, [d], "fibre", t=[0]),
            request(edge, [d], "fibre", t=[1, 1]),
            request(edge, [d], "local", exterior=[(0, 1), (0, 1)]),
            request(edge, [d], "local", exterior=[(0, 0)]),
            request(edge, [d], "box", limits=(1, 2)),
        ]
    )
    for row, fn in product(bad, (api.evaluate, api.cost_estimate)):
        try:
            fn(**row)
        except (ValueError, TypeError, api.UnsupportedCase):
            continue
        raise AssertionError((row, fn))
    print(f"invalid mixed requests: {len(bad)} rejected by each public dispatcher")


if __name__ == "__main__":
    errors()
    fibre_cost()
    admission()
