"""Last three-slot profiles and upper signed-length endpoint."""

from contextlib import redirect_stdout
from io import StringIO
from itertools import combinations
from pathlib import Path
from runpy import run_path

path = Path(__file__).with_name
with redirect_stdout(StringIO()):
    src = run_path(str(path("one-fourth.py")))
profiles, fits = [src[k] for k in ("profiles", "fits")]


def fields(kind):
    # (cost, power, exponent, vertical or current).
    for p in range(4):
        for k in range(10):
            d = 3 * p + k - 1
            if 1 <= d <= 8 and (kind in ("cusp", "tangent") or k == 0):
                yield (d, p, k, "Z")
            if kind in ("tangent", "transverse") and 1 <= d + 1 <= 8:
                yield (d + 1, p, k, "Y")


def choices(cs, kind, n):
    avail = [v for v in fields(kind) if v[0] in cs]
    yield from (ls for ls in combinations(avail, n) if fits(cs, ls))


remaining = {}
for k, cs, f, b, sigma in profiles():
    if k >= 4 and sigma >= 7:
        if sum(d > 1 for d in cs) <= 1 or cs == (2, 2, 2, 2):
            assert not any(choices(cs, "tangent", 4))
            assert not any(choices(cs, "smooth", 2))
            for kind in ("cusp", "transverse"):
                assert not any(choices(cs, kind, 3))
            for (v,) in choices(cs, "smooth", 1):
                if cs == (2, 2, 2, 2):
                    assert f == 1 and not b
                else:
                    assert v[0] in (2, 5)
                    assert cs.count(1) <= 8
        else:
            remaining.setdefault(sigma, []).append(
                "".join(map(str, cs)) + "-" + str(f) + str(b)
            )

    if k == 3 and sigma > 6:
        assert sigma == 7 and not f and not b
        sm = []
        for (v,) in choices(cs, "smooth", 1):
            rem = list(cs)
            rem.remove(v[0])
            if sum(rem) + 4 >= 11:
                assert v[0] == 2 and sum(rem) + 4 == 12
                sm.append(tuple(rem))
        if any(choices(cs, "smooth", 2)):
            assert cs == (2, 3, 5)
        print("three slots", cs, "generic remainders", sm)
        if cs == (2, 3, 5):
            continue
        for ts in choices(cs, "cusp", 3):
            assert any(t[1] == 0 and t[2] <= 5 for t in ts)
        for ts in choices(cs, "transverse", 3):
            assert any(t[1] == 0 and t[3] == "Y" for t in ts)
            if all(t[3] == "Y" for t in ts):
                assert 2 * sum(cs) - 14 - 2 * sum(t[1] for t in ts) > -5
    if sigma >= 13:
        print("upper", sigma, cs, f, b)
        assert not f and not b
        assert not any(choices(cs, "tangent", 4))
        assert not any(choices(cs, "smooth", 2))
        for kind in ("cusp", "transverse"):
            assert not any(choices(cs, kind, 3))
        for (v,) in choices(cs, "smooth", 1):
            assert v[0] == 2 and cs.count(2) == 1 and cs.count(1) == 8


for sigma in sorted(remaining):
    print("remaining", sigma, *remaining[sigma])
print("remaining profiles", sum(map(len, remaining.values())))
# The script exports functions sharing a module namespace for the chosen prime.
matrix_module = run_path(str(path("one-block.py")))
build, rank = [matrix_module[k] for k in ("build", "rank")]
for prime in (1009, 1013):
    build.__globals__["prime"] = prime
    assert rank.__globals__["prime"] == prime
    print("prime", prime)
    top = build((2, 3, 5))
    H = 10
    hi = max(4 * (H - h) - w for h, w in top[0].values())
    assert hi == 32
    total = sum(rank(top, H, W, 7, False) for W in range(8, hi + 1))
    print("a=b=c=0 W=8 through", hi, "summed dimension and rank", total)
    print("c=0 H W dimension rank deficit")
    for W in range(8, 12):
        rank(top, H, W, 4)
