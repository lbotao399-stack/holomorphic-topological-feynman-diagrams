"""Complete axial polynomial, with both endpoint assignments and all graph pairs."""

import argparse
from itertools import combinations, product
from pathlib import Path
import json
from flint import fmpq as Q, fmpq_mat

from signs import factors
from transfer import ZERO, UNIT, scalar, reverse, suffix, net


def indices():
    for x, y, z in product(
        combinations(range(9), 3), combinations(range(7), 3), range(7)
    ):
        if sum(x) == 8 and sum(y) == 6 and [*x, *y, z].count(0) < 2:
            yield x, y, z


def calculate():
    pairs, coverage = factors()
    print(coverage, "color checks,", len(pairs), "pairs", flush=True)
    weights = [p["factors"] for p in pairs if p["placements"]]
    assert weights == [
        ["1", "1"],
        ["-1", "-1"],
        ["1", "1"],
        ["-1", "-1"],
        ["1", "1"],
        ["-1", "0"],
    ]
    rows, matrix = [], []
    for x, y, z in indices():
        jets = (ZERO, *UNIT, (2, 0, 0))
        waves = tuple((v, 0, 0) for v in x) + tuple((0, v, 0) for v in y) + ((0, 0, z),)
        end = (0, 0, 6 - z)
        raw = [[f(jets, waves, end, b) for f in (scalar, reverse)] for b in range(6)]
        weighted = [
            sum(Q(w) * v for w, v in zip(ww, rr)) for ww, rr in zip(weights, raw)
        ]
        assert sum(weighted) == 0, (x, y, z, weighted)
        matrix.append(weighted)
        rows.append(
            dict(
                powers=[*x, *y, z, 6 - z],
                raw=[[str(v) for v in rr] for rr in raw],
                weighted=list(map(str, weighted)),
            )
        )
        print(
            "powers",
            rows[-1]["powers"],
            "nonzero",
            sum(map(bool, weighted)),
            "residual 0",
            flush=True,
        )
        suffix.cache_clear()
        net.cache_clear()
    assert len(rows) == 56
    minor = [
        i
        for i, r in enumerate(rows)
        if r["powers"][:6] == [1, 2, 5, 1, 2, 3] and all(r["powers"])
    ]
    determinant = fmpq_mat([matrix[i][:5] for i in minor]).det()
    assert determinant and fmpq_mat(matrix).rank() == 5
    print("positive-power minor", determinant)
    return dict(
        color_checks=coverage,
        pairs=pairs,
        coefficients=rows,
        minor_rows=minor,
        first_five_determinant=str(determinant),
        rank=5,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = calculate()
    dest = Path(__file__).with_name("axial.json")
    if args.write:
        dest.write_text(json.dumps(result, indent=2) + "\n")
    else:
        assert result == json.loads(dest.read_text())
    print("All graph entries and all 56 polynomial orbits agree.")
