"""Independent checks for the paired detector and restricted optimum."""

from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import subprocess
from flint import nmod_mat

src = Path(__file__).resolve()
BASE = src.parents[2] / "explore/five-d-cs-costello/order-six"
PRIME = 1000003
D = (0, 2, 4, 6)


def read(name):
    return json.loads((BASE / (name + ".json")).read_text())


def lines(name):
    return list(map(json.loads, (BASE / (name + ".jsonl")).read_text().splitlines()))


def rank(pending):
    graphs = read("census/graphs_10")
    masks = Counter()
    for i, p, terms in pending:
        bit = 1 << p.index(p[0] ^ 1)
        assert masks[i] & bit == 0
        masks[i] |= bit
    wire = []
    for i, m in sorted(masks.items()):
        edges = [e for c in graphs[i]["chains"] for e in zip(c, c[1:])]
        wire.append(" ".join(map(str, [i, m] + [a for e in edges for a in e])))
    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / "w"
        subprocess.run(
            ["g++", "-O3", "-std=c++17", src.with_suffix(".cpp"), "-o", exe], check=True
        )
        out = subprocess.run(
            [exe], input="\n".join(wire) + "\n", text=True, capture_output=True, check=True
        ).stdout
    hist = Counter()
    for i, row in zip(sorted(masks), out.splitlines(), strict=True):
        g, *v = list(map(int, row.split()))
        n = masks[i].bit_count()
        assert i == g and len(v) == 3 * n
        m = nmod_mat(3, n, v, PRIME)
        assert m.rank() == n
        hist[n] += 1
    return dict(
        prime=PRIME,
        graphs=len(masks),
        modes=len(pending),
        full_rank_histogram=dict(sorted(hist.items())),
        witness_sha256=sha256(out.encode()).hexdigest(),
    )


def channel_check(r, tensor, tagged):
    # A mode must be present if and only if some placement has a
    # nonzero matching difference in that channel before integration.
    active = set()
    for name, kind in [("one_order_two", "square"), ("two_order_one", "pair")]:
        for placement in tensor[name]:
            weights = Counter()
            for t in placement["tensor"]:
                terms = t["trace"]
                if len(terms) != 1 + tagged:
                    continue
                if len(terms) == 1 and terms[0][1] > terms[0][3]:
                    continue
                partner = terms[0][1 if tagged else 2]
                for j, v in t["rank_coefficients"]:
                    weights[partner, j] += v
            for k in range(1, 4):
                a, b = [x for x in range(1, 4) if x != k]
                for j in range(-1, 5):
                    if weights[a, j] != weights[b, j]:
                        active.add((k, kind, j))
    actual = set()
    for w, (kind, d), *_ in r["mode_checks"]:
        k = w.index([-x for x in w[0]])
        actual.add((k, kind, d))
    assert len(actual) == len(r["mode_checks"]) and actual == active


def sums():
    contacts = read("paired/contacts")
    f = read("paired/formula")
    components = read("tensor/components")["rows"]
    odd = read("paired-extra/double_lower")
    checks = Counter()
    colors = read("census/four_loop_quadratic_colors")
    for j in range(7):
        t = f if j % 2 == 0 else odd
        assert list(map(Q, t["tree_theta"][str(j)])) == [
            -Q(x) - (Q(1, 720) if not j and not k else 0)
            for k, x in enumerate(components[j][0] + ["0"])
        ]
    for odd_rank in (False, True):
        t = odd if odd_rank else f
        rows = lines("paired-extra/double_four" if odd_rank else "paired/quadratic_all")
        assert len(rows) == 50
        totals = Counter()
        for i, r in enumerate(rows):
            assert r["graph"] == i and r["placements"] == 55
            channel_check(r, colors[i], odd_rank)
            checks["placements"] += r["placements"]
            checks["witnesses"] += len(r["mode_checks"])
            grid = Counter()
            for s in r["sectors"]:
                checks["scalar_orbits"] += s["terms"]
                for n in range(4, 8):
                    z = -(10 + 3 * n * n) if s["kind"] == "square" else -5 * n * n
                    for k, q in enumerate(s["normalized"]):
                        grid[n, k] += Q(z, 20) * Q(n) ** s["rank"] * Q(q)
            for j in range(int(odd_rank), 7, 2):
                for k, q in enumerate(r["combined"][str(j)]):
                    for n in range(4, 8):
                        grid[n, k] -= n**j * Q(q)
                    totals[j, k] += Q(q) / 2
            assert not any(grid.values())
        for j in range(int(odd_rank), 7, 2):
            h = str(j)
            assert [totals[j, k] for k in range(3)] == list(map(Q, t["four_loop"][h]))
            for k, r in enumerate(t["tree_theta"][h]):
                a = totals[j, k] + Q(r)
                if not odd_rank:
                    a += Q(contacts["solved_bare"][h][k])
                assert a == Q(t["lower" if odd_rank else "finite"][h][k])
    return dict(checks)


def substitution(pending):
    f = read("paired/formula")
    a, b, c = map(Q, f["pending_constant"])
    assert [a + Q(1, 720), b, c] == [-Q(x) for x in f["finite"]["0"]]

    def angle(x, n):
        return sum(Q((-1) ** k, (2 * k + 1) * x ** (2 * k + 1)) for k in range(n))

    lo, hi = [(4 * (angle(2, n) + angle(3, n))) ** 2 for n in (48, 49)]
    assert 9 < lo < hi < 10 and b > 0 > c
    low = (a + b * lo + c * hi**2) * 10**18
    high = (a + b * hi + c * lo**2) * 10**18
    floors = [low.numerator // low.denominator, 1 + high.numerator // high.denominator]
    assert floors[0] < low < high < floors[1] and floors[1] == floors[0] + 1
    assert floors == f["pending_constant_times_10_18"]
    for x, y, z in zip(f["finite"]["2"], f["short_finite"]["2"], (a, b, c), strict=True):
        assert (Q(y) - Q(x)) * 3 == 4 * z
    groups = Counter()
    q = []
    for i, w, pairs in pending:
        v = Counter({j: Q(x) for j, x in pairs})
        if v[0]:
            groups[tuple(v[d] / v[0] for d in D[1:])] += 1
        v[2] -= 4 * v[0] / Q(3)
        z = [[j, str(v[j])] for j in D[1:] if v[j]]
        if z:
            q.append([i, w, z])
    assert q == lines("paired/short")
    assert groups.most_common(1)[0] == ((Q(4, 3), 0, 0), 194)
    return dict(
        before=len(pending),
        after=len(q),
        largest=[m for w, m in groups.most_common(2)],
        interval_10_18=floors,
    )


if __name__ == "__main__":
    pending = lines("paired/pending") + read("paired/contacts")["mixed_modes"]
    print(
        json.dumps(
            dict(rank=rank(pending), substitution=substitution(pending), four_loop=sums()),
            indent=2,
        )
    )
