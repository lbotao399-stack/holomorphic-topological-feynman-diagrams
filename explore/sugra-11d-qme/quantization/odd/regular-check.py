"""Rational reconstruction of the regular slice action using the spatial lift."""

import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import regular

sys.path.insert(
    0,
    str(
        Path(__file__).resolve().parents[2]
        / "curvature-coupling"
        / "fourth-order"
        / "pencils"
    ),
)
import lift as spatial


def main():
    rows = [x for d in (14, 15) for _, x in regular.basis(d)]
    outputs = {l for w, u in rows for l in (*w, *[m for m, _ in u])}
    assert max(p for g, p, s in outputs if g == "Y") == 3
    assert max(s for g, p, s in outputs if g == "Y") == 8
    assert max(p for g, p, s in outputs if g != "Y") == 4
    assert max(s for g, p, s in outputs if g != "Y") == 4
    spatial.H = {(p, s, (("Y", p, s),)): 1 for p in range(5) for s in range(1, 10)}
    inputs = [
        (g, p, s)
        for g in "AD"
        for p in range(5)
        for s in range(9)
        if (g, p, s) != regular.K and (s <= 5 or p <= 1 or s <= 8 - p)
    ]
    fields = {}
    found = defaultdict(dict)
    for letter in inputs:
        delta, fields[letter] = spatial.lift(letter)
        for (p, s, h), c in delta.items():
            if ("Y", p, s) in outputs and len(h) > 1:
                found["Y", p, s][(letter,) + h] = -c

    def act(left, right):
        a, b, u = fields[left]
        for species, target in zip(("A", "D"), fields[right][:2]):
            for i, field in target.items():
                for j in u:
                    for (p, s, h), c in spatial.add(
                        (spatial.product(a[j], spatial.dz(field)), 1),
                        (spatial.product(b[j], spatial.dy(field)), 1),
                        (spatial.product(u[j], field), 2 * i),
                    ).items():
                        if s == 0 and h:
                            yield (species, p, i + j), h, c

    def order(v):
        return v[0] != "D" or v[2] != 0, v

    for left in inputs:
        for right in inputs:
            if left == right:
                continue
            for dst, h, c in act(left, right):
                if dst not in outputs:
                    continue
                if order(left) < order(right):
                    key = left, right, *h
                else:
                    key = right, left, *h
                    c = -c
                found[dst][key] = found[dst].get(key, 0) - c
    counts = defaultdict(int)
    for dst in outputs:
        d = {
            seq: regular.ratio(c.numerator, c.denominator)
            for seq, c in found[dst].items()
            if c
        }
        assert d == regular.corrections(dst), (dst, d, regular.corrections(dst))
        counts[dst[0]] += len(d)
    print("generators", len(outputs), "spatial lifts", len(fields))
    print(
        "matched nonlinear coefficients",
        sorted(counts.items()),
        "total",
        sum(counts.values()),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions")
    main()
