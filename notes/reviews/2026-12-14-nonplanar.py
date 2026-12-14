"""Independent signed linear combinations of the measured directions."""

from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
from math import ceil, floor, prod
import json

base = (
    Path(__file__).resolve().parents[2] / "explore/five-d-cs-costello/order-six/cartan"
)


def read(name):
    return json.loads((base / (name + ".json")).read_text())


def det(x, y, z):
    a, b, c = x
    d, e, f = y
    g, h, i = z
    return a * (e * i - f * h) + b * (f * g - d * i) + c * (d * h - e * g)


def upper(rows, v):
    # Combine three recorded two-sided inequalities. The signs of Cramer's
    # rule determine which of the two available bounds to take in each.
    best = None
    for i, j, k in combinations(range(len(rows)), 3):
        A, B, C = (rows[l][0] for l in (i, j, k))
        den = det(A, B, C)
        if not den:
            continue
        w = (det(v, B, C), det(A, v, C), det(A, B, v))
        if den < 0:
            w = tuple(-x for x in w)
            den = -den
        top = sum(x * rows[l][2 if x >= 0 else 1] for x, l in zip(w, (i, j, k)))
        if best is None or top * best[1] < den * best[0]:
            best = (top, den, (i, j, k), w)
    top, den, idx, w = best
    assert all(
        sum(x * rows[l][0][i] for x, l in zip(w, idx)) == den * v[i] for i in range(3)
    )
    return Q(top, den)


def tables():
    for source, meta in [
        ("primal_prices", "nonplanar_merge"),
        ("rank_prices", "cube_rank"),
        ("triangle_prices", "triangle_merge"),
    ]:
        a = read(source)
        assert a["denominator"] == 14370048000 * 2**112
        if source == "rank_prices":
            streams = {"1:11": a["streams"][0]}
            check = {"1:11": read(meta)}
        else:
            prefix = "3:" if source == "triangle_prices" else ""
            streams = {prefix + k: v["stream"] for k, v in a["streams"].items()}
            check = {prefix + k: v for k, v in read(meta).items()}
        assert check.keys() == streams.keys()
        for name, r in streams.items():
            c = check[name]["merged"]
            assert c["rows"] == r["rows"] == r["used"] and c["sha256"] == r["sha256"]
            assert r["missed"] == 0
            rows = []
            for v, (a0, b0, a1, b1) in zip(a["directions"], r["prices"], strict=True):
                assert 0 <= a0 <= a1 and 0 <= b0 <= b1
                rows.append((v, a0 - b1, a1 - b0))
            if source == "primal_prices":
                assert c["negative"][2] == c["positive"][2] == 0
                rows.append(([0, 0, 1], 0, 0))
            yield name, rows


def run():
    tabs = dict(tables())
    assert len(tabs) == 11
    scale = Q(10**12, 14370048000 * 2**112)
    star = tabs["0:8"]
    initial = [floor(-upper(star, [-1, -s, 0]) * scale) for s in [0, 9]]
    assert initial == [47015590, 84675]
    x, y = 1831, 50
    out = []
    raw = []
    for d, v in [(y * y, [y * y, x * y, x * x]), (y, [0, y, 2 * x]), (1, [0, 0, 1])]:
        z = sum(upper(r, v) for r in tabs.values()) * scale / d
        assert z < 0
        raw.append(z)
        out.append(ceil(z))
    main = read("marked_prices")["0123"]
    assert out == [main["value"][1], main["slope"][1], main["powers"][2][1]]
    cuts = read("mesh_cuts")
    marked = set(read("disk_map")["marked"])
    assert len(marked) == 12
    assert marked == set(i for k in ["0", "1", "2", "6"] for i in cuts[k]["disks"])
    assert cuts["3"]["disks"] == [1385]

    def add(name, field):
        return sum(row[field] for row in read(name).values())

    J = (
        (add("star_bl", "upper96") << 16)
        - add("beta_merge", "lower112")
        - add("beta_extra", "lower112")
    )
    assert J < 0
    H = sum(c["upper11"] for c in read("height_upper")["classes"])
    l, u = (Q(x, 10**20) for x in (314159265358979323846, 314159265358979323847))
    a = Q(J, 512 << 112) / u**3 + Q(H, 10**11) / l**2
    b = a - Q(read("three_lower")["floor20"], 10**20)
    c = (
        b
        + Q(66299461, 13791878100000)
        - Q(198413239, 1506440871936000) * l**2
        - Q(741019, 20404701757440) * l**4
    )
    T = c + raw[-1] / u**2 / 10**12
    sixth = (
        T / 6
        - Q(3261482016059593, 1482902733312000000)
        + Q(101866583257931, 482061079019520000) * u**2
    )
    seventh = sixth + Q(50851, 40824000) - Q(130727, 1114767360) * l**2
    caps = [ceil(z * 10**20) for z in (a, b, c, T, sixth, seventh)]
    d = read("loop_split")
    assert caps == [
        d["other83_upper20"],
        d["other84_20"][1],
        d["other85_20"][1],
        *[d["phase"][k][1] for k in ("T20", "sixth20", "seventh20")],
    ]
    return dict(edge8_lower=initial, marked_upper=out, loop_upper=caps)


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
