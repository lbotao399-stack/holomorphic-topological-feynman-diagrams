"""Gauge degrees in the three-term seventh-vector comparison."""

import sys
from pathlib import Path
from runpy import run_path

assert __debug__
here = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).parent
counts = run_path(str(here / "../spin-ten/endpoint.py"))["counts"]

for q in (17, 18, 19):
    high, normal = set(), set()
    for x, b, c, s, r in counts(q):
        if x == 0 and (b + c) % 2 and b + c + 2 * s + 2 * r >= 17:
            normal.add((b, c, s, r))
    for x, b, c, s, r in counts(q + 1):
        m = x + b + c
        for j in range(m - 6):
            if (m - j) % 2:
                high.add(2 * (s + r) + m + j)
    assert max(high) < 17
    assert normal == ({(1, 0, 8, 0)} if q == 19 else set())
    print(
        "gauge",
        q,
        "maximum discarded in next degree",
        max(high),
        "normal at least 17",
        sorted(normal),
    )

# Only unshifted first-family representatives are needed for the h8 source.
r = run_path(str(here / "../spin-ten/first.py"))
for f in (-1, 1, 3, 5):
    types = r["supports"](f, 8)
    assert not types if f < 5 else set(types) == {(0, 0)}
    W = types.get((0, 0), set())
    assert all(w[0] <= 5 and sum(w) in (15, 16, 17) for w in W)
    print(
        "gauge 15 quotient grade", f, "types", len(W), "sizes", sorted(set(map(sum, W)))
    )

sys.argv = [sys.argv[0], str(here)]
hi = run_path(str(here / "high-ten.py"))
for h in (8,):
    for s, r in ((0, 0), (1, 0), (2, 0), (0, 1)):
        for key in ("middle", "edges", "free"):
            W = hi[key](h, s, r)
            if s or r or key != "middle":
                assert not W
            else:
                assert all(w[0] <= 5 and sum(w) in (15, 16) for w in W)
                print(
                    "gauge 15 grade at least 7 types",
                    len(W),
                    "sizes",
                    sorted(set(map(sum, W))),
                )
