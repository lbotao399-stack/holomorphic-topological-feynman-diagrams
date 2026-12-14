"""Separate the 19 root intervals and 19 discriminants on each signed ray."""

from pathlib import Path
from fractions import Fraction as Q
from flint import fmpz_poly
import json
import moving_weights as weights
import moving_sign as ms


def determinants(T, n, p):
    C, _, _, _ = ms.system(T)
    polys = []
    for i in range(-1, 18):
        y = []
        for s in range(1, 8):
            t = ms.add(n, p, s)
            if i >= 0:
                t[i] = 0
            y.append(
                int(
                    (
                        ms.Z([[r[j] * t[j] for j in range(18)] for r in C.tolist()])
                        * C.transpose()
                    ).det()
                )
            )
        f = fmpz_poly(ms.coefficients(y))
        assert f.degree() == 6 and f.gcd(f.derivative()).degree() == 0
        assert all(g.gcd(f).degree() == 0 for g in polys)
        polys.append(f)
    return ms.digest([list(map(int, f.coeffs())) for f in polys])


def samples(V, d, n, p):
    paths = weights.geometry(V, d)
    for i in range(-1, 18):
        y = []
        for s in range(1, 7):
            t = ms.add(n, p, s)
            row = []
            for disk, group in zip(d["disks"], paths):
                for _, q in group:
                    z = [t[k] for k in q]
                    if i < 0:
                        row.append(ms.cleared(V[disk], z, False))
                    else:
                        row.append(ms.beta(V[disk], z, q.index(i), False))
            y.append(row)
        yield y


def run():
    root = Path(__file__).resolve().parent
    inputs = json.loads((root / "moving_sign_inputs.json").read_text())["centroid"]
    original = json.loads((root / "moving_sign.json").read_text())["centroid"]
    integrated = json.loads((root / "moving_single.json").read_text())
    V, classes = weights.setup()
    out = {}
    for j, (n, p) in inputs.items():
        intervals = [original[j]["root"]] + integrated[j]["brackets"]
        v = sorted((Q(a), Q(b), i - 1) for i, (a, b) in enumerate(intervals))
        assert len(v) == 19 and all(l[1] < r[0] for l, r in zip(v, v[1:]))
        assert v[0][2] >= 0 and v[-1][2] >= 0
        matrices = [ms.Z(y) for y in samples(V, classes[j], n, p)]
        assert len(matrices) == 19 and all(
            B.nrows() == B.ncols() == 6 and B.det() for B in matrices
        )
        out[j] = dict(
            rank_tests=ms.digest([int(B.det()) for B in matrices]),
            order=[r[2] for r in v],
            determinants=determinants(V[original[j]["disk"]], n, p),
        )
    return out


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
