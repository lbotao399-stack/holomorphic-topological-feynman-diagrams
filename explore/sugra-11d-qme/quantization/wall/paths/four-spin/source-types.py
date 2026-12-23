"""Passive cone, current and root support for the sourced four-vector equation."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

assert __debug__
root = Path(__file__).resolve().parent
bounds = run_path(str(root / "transport.py"))["bounds"]


def weights():
    yield 0, (9,) * 5, 1
    yield 1, (10, 9, 9, 9, 7), 1
    for name in ["passive.log", "fifth.log"]:
        for line in (root / name).read_text().splitlines():
            row = line.split()
            if len(row) != 7 or row[0] not in ("2", "4", "5", "6", "7"):
                continue
            e, *mu, m = map(int, row)
            assert len(mu) == 5 and sum(mu) == 45 - e
            yield e, tuple(mu), m


rows = tuple(weights())
assert len(rows) == 186
assert len(set((e, mu) for e, mu, _ in rows)) == len(rows)
for e in (0, 1, 2, 4, 5, 6, 7):
    r = [w for k, w, _ in rows if k == e]
    print(
        "weight",
        e,
        "types",
        len(r),
        "multiplicity",
        sum(m for k, _, m in rows if k == e),
    )
    print("minimum last row sums", *(min(sum(w[-i:]) for w in r) for i in range(1, 6)))

for h, selected in [(4, {1, 4}), (5, {0, 2, 5, 6, 7})]:
    mus = [mu for e, mu, _ in rows if e in selected]
    q = 18 - h
    print("transport", h, "cone", q, "types", len(mus))
    for mu in mus:
        assert max(mu) <= 9 + h
        assert mu[2] >= 6
        if h == 4:
            assert all(x >= y for x, y in zip(mu, (9, 8, 7, 0, 0)))
        if h == 5:
            for s, r in ((0, 0), (1, 0), (2, 0), (0, 1)):
                assert not any(bounds(s, r, 13, 14, mu))
        for n in range(3):
            assert sum(mu[n:]) > 14 - n
        assert sum(mu[3:]) >= 8
    if h == 5:
        print("family A", 4 * len(mus), "ordinary tests empty")
    print("first shear bound and at least three positive currents verified")

    # Torsion on the degree-15 section. The last factor is a single
    # symmetric strip from the relative derivative. Frozen words have
    # exterior lengths 3 and 5. Test their contributions to initial rows.
    survivors = Counter()
    for k3, k5, s, r in product(range(5), range(3), range(5), range(3)):
        if k3 + k5 not in {2, 4} or 1 + 3 * k3 + 5 * k5 + 2 * s + 4 * r != 15:
            continue
        n = s + r + 1
        count = 0
        for mu in mus:
            if all(
                sum(mu[n : n + j]) <= (k3 + r) * min(3, j) + k5 * j + s
                for j in range(1, 6 - n)
            ):
                count += 1
        if count:
            survivors[k3, k5, s, r] = count
    print("torsion k3 k5 s r, possible types", sorted(survivors.items()))
    assert set(survivors).issubset(
        {(2, 0, 4, 0), (2, 0, 2, 1), (2, 0, 0, 2), (1, 1, 3, 0)}
    )
    if h == 4:
        # Non-torsion sections only start at nine open letters.
        for s, r in product(range(4), range(2)):
            q = 15 - 2 * s - 4 * r
            if q < 9:
                continue
            n = s + r
            for mu in mus:
                if sum(mu[n:]) <= 15 - n:
                    assert (q, s, r) == (9, 3, 0)
                    assert sum(mu[n:]) > 6 + s
        print("no torsion-free section")
    # Two triples and a triple with a quintuple at zero relative order.
    for mu in mus:
        assert sum(mu[3:]) > 2 + 2 + 3
    print("no undifferentiated triple-quintuple product with three two-forms")
