"""Signed bounds for all 97 disks. Isolate the four real phases with integer tests."""

from math import ceil, floor
import json

from mesh_sign import Q, scale, read, pi_interval, leading, centered


def records():
    full, cuts, extra = map(read, ("mesh_total", "mesh_cuts", "mesh_extra"))

    def disks(rows, count):
        labels = [k for row in rows.values() for k in row["disks"]]
        assert len(labels) == len(set(labels)) == count
        return set(labels)

    e, c, a = disks(full, 52), disks(cuts, 45), disks(extra, 23)
    assert not e & c and a < c and a == set(read("height")["negative"])
    assert {1055, 1385} <= c - a
    assert e == set(map(int, read("atlas")["disks"])) | set(
        map(int, read("atlas_negative")["disks"])
    )
    assert c == set(map(int, read("atlas_cuts")["disks"]))
    marked = {873, 1150} | {
        i for row in read("disk_split")["classes"].values() for i, _ in row["flags"]
    }
    pos = set(read("height")["positive"])
    assert len(marked) == 12 and len(pos) == 8
    assert c == a | marked | pos | {1055, 1385}
    assert read("three_lower")["floor20"] == 116825872196
    assert (
        read("height_upper")["all_one_plus_five_negative_floor35"]
        == 219622050512641742485146905928
    )
    assert all(row["positive"] == 0 for row in extra.values())
    assert cuts["3"]["disks"] == [1385]

    def count(meta, stem, sign, field, omit=()):
        p = read(stem)
        assert set(meta) == set(p)
        for i, row in p.items():
            for k in ("sha256", sign):
                assert meta[i][k] == row[k]
            assert row[field] >= 0
        return sum(row[field] for i, row in p.items() if i not in omit)

    return dict(
        full_positive96=count(full, "star_bl", "positive", "upper96"),
        full_negative112=count(full, "beta_merge", "negative", "lower112"),
        other_negative112=count(extra, "beta_extra", "negative", "lower112"),
        full_negative96=count(full, "affinity", "negative", "upper96"),
        cuts_without_1385_negative96=count(
            cuts, "affinity_cuts", "negative", "upper96", ("3",)
        ),
    )


def interval(r):
    l, u = pi_interval()

    def exact(x):
        return (
            Q(66299461, 13791878100000)
            - Q(198413239, 1506440871936000) * x**2
            - Q(741019, 20404701757440) * x**4
        )

    # The signs of these two coefficients determine which end of the pi
    # interval is needed.
    negative = -(r["full_negative96"] + r["cuts_without_1385_negative96"])
    joint = (
        (r["full_positive96"] << 16) - r["full_negative112"] - r["other_negative112"]
    )
    low = Q(negative, 512 << 96) / l**3 + exact(u)
    high = (
        Q(joint, 512 << 112) / (u if joint < 0 else l) ** 3
        - Q(219622050512641742485146905928, 10**35) / u**2
        - Q(116825872196, scale)
        + exact(l)
    )
    assert low < high < 0
    return low, high, joint


def phase_bounds(low, high):
    l, u = pi_interval()
    # Both top coefficients and the sixth Taylor coefficient of A
    # increase in pi^2.
    assert Q(101866583257931, 482061079019520000) > Q(130727, 92897280 * 8)
    k = leading(low, l)
    K = leading(high, u)
    t, f, g = centered(high, u)
    _, F, G = centered(low, l)
    assert t == Q(1, 20) and t * t < f < F < t / 4 and F * F < t * g < t * G

    # Isolate the two squared distances using outward bounds on the
    # quadratic at each rational argument x.
    def bound(x, upper):
        a, b = (F, f) if upper else (f, F)
        h = G if (x < t) == upper else g
        return a * x * (x + t) - t * t * x * x - b * b + (t - x) * h

    det = (Q(1, 4) - t) * (f / 4 - G) - (t / 4 - f) ** 2
    assert det > bound(Q(1, 4), False) > 0

    def bracket(i, upper):
        # A decreasing crossing on the left, increasing on the right.
        n = 10**12
        lo, hi = (0, n // 20) if i == 1 else (n // 20, n // 4)

        def v(k):
            return (-1) ** i * bound(Q(k, n), upper)

        assert v(lo) < 0 < v(hi)
        while hi - lo > 1:
            m = (hi + lo) // 2
            if v(m) > 0:
                hi = m
            else:
                lo = m
        return lo, hi

    a = bracket(1, False)[0]
    b = bracket(1, True)[1]
    c = bracket(2, True)[0]
    d = bracket(2, False)[1]
    n = 10**12
    assert 0 < a < b < n // 20 < c < d < n // 4
    ra = Q(c - n // 20, c - a)
    rb = Q(d - n // 20, d - b)
    assert 0 < ra < rb < 1
    return dict(
        T20=[floor(low * scale), ceil(high * scale)],
        sixth20=[floor(k[1] * scale), ceil(K[1] * scale)],
        seventh20=[floor(k[2] * scale), ceil(K[2] * scale)],
        m6_20=[floor(g * scale), ceil(G * scale)],
        even_det20=floor(scale * (f - t * t)),
        odd_det20=floor(scale * (t * g - F * F)),
        endpoint_det20=floor(scale * det),
        u1_12=[a, b],
        u2_12=[c, d],
        w1_12=[floor(n * ra), ceil(n * rb)],
    )


def verify():
    r = records()
    low, high, v = interval(r)
    return dict(**r, combined_upper112=v, **phase_bounds(low, high))


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
