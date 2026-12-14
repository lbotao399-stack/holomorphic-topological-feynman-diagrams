"""Independent signs of the two loop contributions and consequences for finite rank."""

import json
from math import floor, ceil, factorial
from mesh_bounds import records, interval, phase_bounds, Q, pi_interval, read, scale
from marked_prices import load, enclose

L, U = pi_interval()


def polynomial(coeffs):
    return [
        sum(op(a * L ** (2 * j), a * U ** (2 * j)) for j, a in enumerate(coeffs))
        for op in (min, max)
    ]


def bracket(v):
    assert v[0] < v[1]
    return [floor(scale * v[0]), ceil(scale * v[1])]


def inputs():
    atlas = read("disk_map")
    H = read("height")
    cuts = read("mesh_cuts")
    ids = {int(i) for i in atlas["classes"]}
    blocks = {int(i): set(r["disks"]) for i, r in atlas["classes"].items()}
    assert (
        len(ids) == 39
        and len(set.union(*blocks.values())) == sum(map(len, blocks.values())) == 97
    )
    J = {97, 106, 204, 232, 286, 292, 295}
    marked = set.union(*(blocks[i] for i in J))
    assert len(marked) == 12 and marked == set(atlas["marked"])
    assert marked == set().union(*(cuts[i]["disks"] for i in ("0", "1", "2", "6")))
    assert cuts["3"]["disks"] == [1385]
    unmarked = set.union(*(blocks[i] for i in ids - J)) - {1385}
    assert len(unmarked) == 84 and 1055 in unmarked
    assert (
        set.union(*(set(row["disks"]) for row in read("mesh_total").values()))
        | set(H["negative"])
        | set(H["positive"])
        | {1055}
        == unmarked
    )
    assert atlas["known"]["disk"] == 1385
    star = [list(map(Q, row)) for row in read("star")["finite"]]
    exact = list(map(Q, atlas["known"]["coefficients"]))
    assert [a - b / 6 for a, b in zip(star[-1], exact)] == [
        -Q(3261482016059593, 1482902733312000000),
        Q(101866583257931, 482061079019520000),
        0,
    ]
    return list(map(polynomial, star)), polynomial(exact)


def signed():
    finite, exact = inputs()
    r = records()
    joint = interval(r)[2]
    costs = read("affinity_cuts")
    cut = sum(costs[i]["upper96"] for i in ("4", "5", "7", "8", "9", "10"))
    positive = read("height_upper")
    value = sum(c["upper11"] for c in positive["classes"])
    assert value == positive["joint_upper11"] == 25318
    small = read("three_lower")["floor20"]
    low = -Q(cut + r["full_negative96"], 512 << 96) / L**3
    top = Q(joint, 512 << 112) / U**3 + Q(value, 10**11) / L**2
    high = top - Q(small, scale)
    assert joint < 0 and low < high < top < 0
    mark = enclose(load([1, 3]), [0, 0, 1])
    assert mark[0] < mark[1] < 0
    a = mark[0] / 10**12 / L**2
    b = mark[1] / 10**12 / U**2
    estimates = phase_bounds(low + a + exact[0], high + b + exact[1])
    old = read("mesh_bounds")
    for key in ("T20", "sixth20", "seventh20", "m6_20", "u1_12", "u2_12", "w1_12"):
        l, h = estimates[key]
        assert old[key][0] < l < h < old[key][1]
    s = dict(
        cut_negative96=cut,
        joint_upper112=joint,
        marked_raw12=list(map(str, mark)),
        marked20=bracket((a, b)),
        other83_upper20=ceil(scale * top),
        other84_20=bracket((low, high)),
        other85_20=bracket((low + exact[0], high + exact[1])),
        phase=estimates,
    )
    return s, finite, (low, high)


def thresholds(p, q, r):
    assert r < 0

    def price(N, j):
        return sum(
            c * (factorial(i) // factorial(i - j)) * N ** (i - j)
            for c, i in zip((p, q, r), (2, 4, 6))
            if i >= j
        )

    out = []
    for j in range(7):
        a, b = 0, 1
        while price(b, j) >= 0:
            b *= 2
        while b - a > 1:
            m = (b + a) // 2
            if price(m, j) < 0:
                b = m
            else:
                a = m
        assert price(b, j) < 0 and (b == 1 or price(b - 1, j) >= 0)
        out.append(b)
    return out


def main():
    s, finite, other = signed()
    six = read("../paired-extra/strand_condition")["limits"]
    phase = s["phase"]
    p, q = (Q(six[d]["limits_milli"][1], 1000) for d in ("2", "4"))
    s["sixth_rank"] = thresholds(p, q, Q(phase["sixth20"][1], scale))
    all_t = load([0, 1, 2, 3])
    bound = []
    for v, f in zip([(1, 0, 0), (0, 1, 0), (0, 0, 1)], finite, strict=True):
        r = enclose(all_t, v)
        assert r[0] < 0
        den = 6 * 10**12
        bound.append(
            [f[0] + r[0] / den / L**2, f[1] + r[1] / den / (L if r[1] > 0 else U) ** 2]
        )
    assert all(a < b < 0 for a, b in bound)
    s["finite_marked20"] = [bracket(x) for x in bound]
    s["other_sixth_rank"] = thresholds(p - bound[0][0], q - bound[1][0], other[1] / 6)
    s["other_leading20"] = bracket([v / 6 for v in other])
    return s


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
