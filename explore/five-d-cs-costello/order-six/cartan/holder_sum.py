"""Check all marked weights and combine whole-period enclosures."""

from hashlib import sha256
import json
from pathlib import Path
import sys
import fold
import periods5
import soft

here = Path(__file__).resolve().parent


def support(path):
    data = Path(path).read_bytes()
    assert (
        sha256(data).hexdigest()
        == json.loads((here / "fold.json").read_text())["outputs_sha256"]
    )
    five = [z for row in data.splitlines() if isinstance(z := json.loads(row), dict)]
    reps, groups = fold.marked_groups(five)
    assert set(groups) == set(range(4))
    rows = []
    for g in range(4):
        active = []
        for r, h, _, perm, edge, _ in groups[g]:
            (term,) = r["terms"]
            _, _, labels, _, _ = periods5.fractions5.paths(r, reps[g], h)
            p = soft.mom[labels[perm[edge]]]
            x, y, z = term["vectors"][-1]
            assert soft.bracket(x, p) == soft.bracket(y, p)
            v = 3 * soft.bracket(x, p) + soft.bracket(z, p)
            if v:
                active.append([term["j"], v])
        rows.append(dict(core=g, placements=len(groups[g]), active=sorted(active)))
    assert sum(r["placements"] for r in rows) == 149
    return rows


def combine(rows, ceilings, floors):
    up = {r["placement"]: r for r in ceilings}
    low = {r["j"]: r for terms in floors.values() for r in terms}
    total_lo = total_hi = 0
    for g, row in enumerate(rows):
        a = b = 0
        if g in (0, 2):
            assert row["active"] == []
        else:
            name = "cube" if g == 1 else "triangle"
            ref = json.loads((here / (name + "_sign.json")).read_text())
            assert ref["denominator"] == 1596672000
            expected = [j for j, _ in row["active"]]
            assert expected == sorted(x["placement"] for x in ref["placements"])
            for r in ref["placements"]:
                j = r["placement"]
                U, L = up.pop(j), low.pop(j)
                assert U["terms"] == L["terms"] == r["terms"] and not L["omitted"]
                z = L["lower35"]
                w = U["upper11"] * 10**24
                assert 0 < z < w
                if r["max_coefficient"] < 0:
                    a += z
                    b += w
                else:
                    assert r["min_coefficient"] > 0
                    a -= w
                    b -= z
            assert 0 < a < b
        row["negative_over_pi35"] = [a, b]
        total_lo += a
        total_hi += b
    assert not up and not low
    return dict(cores=rows, negative_over_pi35=[total_lo, total_hi])


if __name__ == "__main__":
    result = combine(
        support(sys.argv[1]),
        json.loads((here / "holder.json").read_text()),
        json.loads((here / "gaussian.json").read_text()),
    )
    print(json.dumps(result, indent=2))
