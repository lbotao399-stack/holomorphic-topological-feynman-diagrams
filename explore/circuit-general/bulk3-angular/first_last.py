"""First tensors, complementary one-square ranks, and direct mean certificates."""

from pathlib import Path

from one_square import chart, g
from z5_end_square import rank
from direct_means import table
import json

HERE = Path(__file__).resolve().parent
extra = (109, 152, 154, 196)


def local(i):
    d = g.load(i)
    sq = json.loads((HERE / f"unit_{i}.json").read_bytes())
    f, r = sq["forest"], sq["integral"]
    assert f["index"] == i and f["slot"] == r["slot"]
    assert f["cut"] == dict(subsets=102, minimum=2)
    proof = rank(i, r["channels"], [])
    assert json.loads(json.dumps(proof)) == sq["rank"]
    assert d["rank"] == 33 and d["equations"] == 36
    assert len(d["integrals"]) == 14
    assert not any(t["diagonal_terms"] for t in d["integrals"] + [r])
    assert len(d["checks"]["signs"]) == 48 and not d["checks"]["signs"].count(0)
    return dict(
        index=i,
        first=[d["original"]["terms"]]
        + [
            sum(t[k] for t in d["integrals"])
            for k in ["series_terms", "scalar_terms", "plane_rows"]
        ],
        positive=d["checks"]["signs"].count(1),
        square=[r["steps"][0]["input"], r["scalar_terms"], r["plane_rows"]],
        mean=table(i),
        rank=proof["ranks"],
    )


def summary():
    direct = list(
        json.loads((HERE / "direct_fifteen.json").read_bytes())["indices"]
    ) + list(extra)
    ids = sorted(direct + [82, 116])
    assert len(set(ids)) == 21
    discs = []
    rows = []
    for i in ids:
        doc, _, _, _, result = chart(i, discs)
        rows.append(dict(index=i, chart=result, real=result["real"] + int(i == 82)))
    assert sum(r["chart"]["degree"] for r in rows) == 209
    return dict(
        extra=[local(i) for i in extra],
        profiles=rows,
        real=sum(r["real"] for r in rows),
        direct=sorted(direct),
        signs=g.products(discs),
    )


if __name__ == "__main__":
    print(json.dumps(summary(), indent=1))
