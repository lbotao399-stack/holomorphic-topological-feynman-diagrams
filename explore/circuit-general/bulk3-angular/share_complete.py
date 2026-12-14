"""Reconcile the 410 exact share ranks and construct the current-to-share map."""

from collections import Counter
from pathlib import Path
import json

from flint import fmpq_mat

from share_rank import ROWS, graph_data

HERE = Path(__file__).resolve().parent
REV = HERE.parents[2] / "notes/reviews"


def read(name):
    return json.loads((REV / ("2026-12-13-" + name + ".json")).read_text())


def local(name):
    return json.loads((HERE / ("share_" + name + ".json")).read_text())


def share_readers(row):
    """Read R_j s_j from C diag(R) times the twelve last segment currents."""
    data = graph_data(row)
    pins = data[-4:]
    columns = [
        [data[i][e] * (int(a == j) - int(j == 3)) for j, (e, u, v) in enumerate(pins)]
        for i in range(5)
        for a in range(3)
    ]
    left = fmpq_mat(columns).transpose()
    echelon, rank = left.rref()
    assert rank == 4
    pivot = [next(k for k in range(15) if echelon[j, k]) for j in range(4)]
    sub = fmpq_mat([columns[k] for k in pivot])
    reader = sub.inv()
    assert reader * sub == fmpq_mat([[int(i == j) for j in range(4)] for i in range(4)])
    return dict(
        rows=pivot,
        determinant=int(sub.det()),
        inverse=[[str(reader[i, j]) for j in range(4)] for i in range(4)],
    )


def reconcile():
    a, b = local("rank"), read("share-ranks")
    lower = a["lower"]
    assert len(ROWS) == len(lower) == 410
    assert lower == b["modular"]["computed"] and min(lower) > 0
    upper = read("share-faces")["upper"]
    assert len(upper) == 410
    labels = ["faces"] * 410

    def assign(i, value, label):
        assert 0 <= i < 410 and labels[i] == "faces"
        assert value <= upper[i]
        upper[i] = value
        labels[i] = label

    for i, rank in enumerate(read("current-cuts")["ranks"]):
        assign(i, rank, "cut")
    squares = read("current-squares")
    for r in squares["lower"]:
        assign(r["index"], squares["upper"]["after_identity"], "square")
    for r in read("current-triangles")["cases"]:
        assign(r["index"], r["expected"], "triangle")
    for r in read("current-stars")["cases"]:
        assign(r["index"], r["rank"], "star")
    full = local("exact")
    for r in full:
        assert r["maximum_mass"] < 2**27 and r["terms"] >= r["groups"] >= r["rank"]
        assign(r["index"], r["rank"], "minor")
    assert lower == upper
    assert Counter(labels) == dict(
        cut=69, square=2, triangle=3, star=17, faces=228, minor=91
    )
    readers = [share_readers(row) for row in ROWS]
    return dict(
        total=sum(lower),
        ranks=lower,
        methods=labels,
        method_totals={
            s: sum(n for n, label in zip(lower, labels) if label == s)
            for s in sorted(set(labels))
        },
        terms=sum(r["terms"] for r in full),
        groups=sum(r["groups"] for r in full),
        max_mass=max(r["maximum_mass"] for r in full),
        reader_determinants=dict(
            sorted(Counter(x["determinant"] for x in readers).items())
        ),
        readers=readers,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    print(json.dumps(reconcile(), separators=(",", ":")))
