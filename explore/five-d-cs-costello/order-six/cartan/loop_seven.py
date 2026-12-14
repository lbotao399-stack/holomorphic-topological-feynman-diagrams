"""Use the signed sixth-order loop bounds in the seventh-order equation."""

import argparse
import json
from hashlib import sha256
from pathlib import Path

from area_seven import channels, coefficients, count, generate
import rank_seven as base
from loop_split import thresholds, Q, scale, read


def certify(colors, volumes):
    assert sha256(colors.encode()).hexdigest() == read("rank_seven")["digest"]
    assert sha256(volumes.encode()).hexdigest() == read("area_seven")["volume_digest"]
    phase = read("loop_split")["phase"]
    six = read("../paired-extra/strand_condition")["limits"]
    t = Q(147, 250)
    k, _ = base.coefficients()
    k[6] = (
        [Q(1, 720)]
        + [Q(max(map(abs, six[i]["limits_milli"])), 1000) for i in ("2", "4")]
        + [Q(max(map(abs, phase["sixth20"])), scale)]
    )
    chi = {h: list(base.channels(h, k)) for h in (2, 4)}
    data = iter(colors.splitlines())
    rows = {h: [Q()] * 4 for h in (2, 4, 6)}
    for (h, aut, _), line in zip(base.census(), volumes.splitlines(), strict=True):
        coeff = coefficients(h, data, chi)
        v = channels(h, line, t)
        for i in range(4):
            rows[h][i] += count(coeff[i::4], v) / aut
    assert next(data, None) is None
    D = 1 - t**7 - (1 - t) ** 7
    trees = [Q()] * 4
    for i in range(1, 4):
        v = base.multiply(k[i], k[7 - i])
        for j in range(4):
            trees[j] += v[j] * ((1 - t) ** i + (1 - t) ** (7 - i))
    raw = [
        (trees[i] + sum(w[i] * (2 - t) ** (7 - h) for h, w in rows.items())) / D
        for i in [1, 2]
    ]
    top = Q(phase["seventh20"][1], scale)
    return dict(
        t=str(t),
        divisor=str(D),
        trees=list(map(str, trees)),
        sums={h: list(map(str, w)) for h, w in rows.items()},
        bounds=list(map(str, raw)),
        upper=[-(-v // 1) for v in raw],
        rank=thresholds(*raw, top),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--cached", nargs=2, type=Path, metavar=("COLORS", "VOLUMES"))
    args = parser.parse_args()
    v = (
        certify(*(p.read_text() for p in args.cached))
        if args.cached
        else certify(base.tensors(), generate())
    )
    print(json.dumps(v, indent=2))
