"""Whole-orthant signs and strict sign reversals on the supported disks."""

from collections import Counter, defaultdict
from flint import fmpz_mat as Z
import json
import networkx as nx
import disk_map as dm
import moving_sign as ms


def odd(disks, classes):
    q = dm.receipt("height")["quotients"]
    target = {}
    out = defaultdict(list)
    for k, d in q.items():
        assert d["W"][1] * d["W"][2] > 0 and any(
            str(row["index"]) == k for row in d["rows"]
        )
        t = disks[classes[k]["disks"][0]]
        [(s, z)] = dm.support.separator_sets(t)
        assert len(z) == 1
        hit = [c for c in t if z.intersection(c)]
        assert len(hit) == 3
        H = dm.dual(t)[1]
        a, b, c = [t.index(tr) for tr in hit]
        target[k] = nx.contracted_nodes(
            nx.contracted_nodes(H, a, b, self_loops=False), a, c, self_loops=False
        )
        assert len(target[k]) == 11 and target[k].number_of_edges() == 15
    for h in [1, 3, 5]:
        for j, T in enumerate(dm.tri.tri(h)):
            if dm.support.separators(T):
                continue
            E = dm.tri.diags(T)
            if h == 1:
                out["triangle"].append(j)
            elif h == 3:
                assert all(
                    sum(i in e and min(e) < 3 for e in E) == 2 for i in range(3, 6)
                )
                assert all(sum(i in e for e in E) == 2 for i in range(3))
                out["octahedron"].append(j)
            else:
                H = dm.dual(T)[1]
                [k] = [i for i, y in target.items() if nx.is_isomorphic(H, y)]
                C = Z(
                    [[int(a == i) - int(b == i) for a, b in E] for i in range(3, h + 3)]
                )
                assert int((C * C.transpose()).det()) == q[k]["cotrees"]
                assert any(H.degree(i) == H.degree(j) == 3 for i, j in H.edges)
                out[k].append(j)
    assert sorted(map(len, out.values())) == [1, 1, 3, 3, 6]
    return dict(out)


def fixed():
    data = {}
    for path in (
        "fan",
        "patch",
        "patch_end",
        "terminal",
        "internal_pair",
        "quartic",
        "offset",
        "last_pole",
        "shift_apex",
        "twin",
    ):
        z = dm.receipt(path)
        if path == "fan":
            z = z["checks"]
        if path == "last_pole":
            z = {str(k): [r for r in z["checks"] if r["disk"] == k] for k in (551, 581)}
        if path == "shift_apex":
            z = {"1009": z["checks"]}
        if path == "twin":
            z = {"1082": z}
        for k, r in z.items():
            v = [int(q["direct"]) for q in r]
            assert len(v) >= 3 and all(x * v[0] > 0 for x in v)
            assert int(k) not in data
            data[int(k)] = (path, v[0])
    assert len(data) == 29
    return data


def main():
    disks = dm.tri.tri(6)
    classes = dm.receipt("disk_map")["classes"]
    elementary = odd(disks, classes)
    inputs = dm.receipt("../planar/triangle/moving_sign_inputs")["corner"]
    assert len(inputs) == 23
    tests = fixed()
    seen = set()
    signed = Counter()
    rows = {}
    cuts = {}
    saved = dm.receipt("height")
    for k, r in classes.items():
        assert r["cut"] in ("irreducible", "one-1", "one-3", "one-5")
        out = defaultdict(list)
        for i in r["disks"]:
            assert i not in seen and dm.support.classification(disks[i]) == r["cut"]
            seen.add(i)
            if str(i) in inputs:
                assert r["cut"] == "irreducible" and i not in tests
                n, p = inputs[str(i)]
                assert len(n) == len(p) == 18 and min(n + p) > 0
                assert ms.cleared(disks[i], n) < 0 < ms.cleared(disks[i], p)
                name = "changing"
            else:
                val = ms.cleared(disks[i], [1] * 18)
                assert val != 0
                name = "positive" if val > 0 else "negative"
                if r["cut"] == "irreducible":
                    assert val == tests[i][1]
                else:
                    assert i not in tests
                    cuts[i] = val
                    if i in saved["positive"] + saved["negative"]:
                        assert i in saved[name]
                    elif i in (1055, 1385):
                        assert val < 0
                    else:
                        assert i in dm.receipt("disk_map")["marked"]
                        assert (val > 0) == (k in ("232", "295"))
            signed[(r["cut"], name)] += 1
            out[name].append(i)
        rows[k] = dict(out)
    assert len(seen) == 97 and len(cuts) == 45
    groups = ("irreducible", "one-1", "one-3", "one-5")
    assert len(disks) == 2530 and seen == {
        i for i, t in enumerate(disks) if dm.support.classification(t) in groups
    }
    counts = {
        g: [signed[g, n] for n in ("positive", "negative", "changing")] for g in groups
    }
    return dict(odd=elementary, counts=counts, classes=rows, cut_values=cuts)


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
