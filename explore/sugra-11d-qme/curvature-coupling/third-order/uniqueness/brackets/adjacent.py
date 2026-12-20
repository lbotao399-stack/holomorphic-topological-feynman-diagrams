"""Assemble the constant-form and bracket certificates, after their replays."""

import json
from collections import Counter
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve().parent


def load(stem):
    return json.loads((HERE.parent / f"{stem}.json").read_text())


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    rows = {v["m"]: v for v in load("orbit")}
    raw = load("bounds")
    upper = load("top")[-1]
    lower = load("penultimate")[-1]
    for record in (upper, lower):
        assert record["minor"] % record["prime"]
    assert lower["volumes"] == 7
    assert lower["dimension"] == upper["source_profile"]
    assert lower["outgoing"] == upper["rank"] == upper["target"]
    assert lower["dimension"] == lower["incoming"] + lower["outgoing"]
    assert rows[10]["positive"][0]["left"] == 1
    assert not any(row["left"] for m in range(11, 16) for row in rows[m]["positive"])
    print("m raw quotient discarded combined incoming")
    incoming = {}
    for m in range(9, 16):
        dim = sum(
            t
            for r, b, w, t in raw["B20"]["profiles"]
            if r == m - 5 and not b and len(w) == m
        )
        quotient = rows[m]["degree_zero"]
        discarded = dim - quotient
        if m < 14:
            with (HERE / f"minor{m}.txt").open() as stream:
                length, combined, first = map(int, stream.readline().split())
                assert m == length and discarded == first
                assert sum(1 for _ in stream) == 2 * combined
        elif m == 14:
            assert dim == lower["dimension"]
            combined = lower["incoming"]
        else:
            assert dim == upper["target"] and not discarded
            combined = upper["rank"]
        incoming[m] = combined - discarded
        assert 0 <= incoming[m] <= rows[m - 1]["degree_zero"]
        print(m, dim, quotient, discarded, combined, incoming[m])
    incoming[16] = 0
    mid = {
        m + 5: rows[m]["degree_zero"] - incoming[m] - incoming[m + 1]
        for m in range(9, 16)
    }
    assert mid == {j: int(j == 15) for j in range(14, 21)}
    print("unmarked middle bounds", mid)
    chi = sum(
        (-1 if r % 2 else 1) * t
        for tag in ("M15", "B20")
        for r, _, _, t in raw[tag]["profiles"]
    )
    # Only degree 13 remains undetermined by the ranks.
    assert chi == -1
    assert sum((-1) ** j * t for j, t in mid.items()) - chi == 0
    print("relative Euler", chi, "remaining dimension in degree 13", 0)
    dims = Counter(15 + sum(x) for k in range(5) for x in combinations((3, 5, 7, 9), k))
    assert sum(dims.values()) == 16
    print("absolute dimensions", dict(sorted(dims.items())))


if __name__ == "__main__":
    verify()
