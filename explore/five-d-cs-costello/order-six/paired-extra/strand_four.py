"""Joint fourth-moment test and a finite sixth-rank sign threshold."""

from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import sys, json

import sweep

here = Path(__file__).resolve().parent


def estimate(rows, p, F):
    totals = Counter()
    digest = sha256()
    masses = Counter()
    for j, ((i, w, x), (idx, lo, full, part, rej, rec)) in enumerate(
        zip(p, rows, strict=True)
    ):
        assert j == idx
        R, S = sweep.b.dual(sweep.b.sc.GRAPHS[i], w)
        assert sum(R) * sum(S) == lo + full + part + rec
        assert rec == R[1] * S[2] + R[2] * S[1]
        assert 0 <= rej <= 10**6 * part
        totals.update(
            dict(
                product=lo + full + part + rec,
                reciprocity=rec,
                nonpositive=lo,
                excluded=full,
                moment_cells=part,
                moment_excluded_millionths=rej,
            )
        )
        digest.update(
            (
                json.dumps([i, w, lo, full, part, rej, rec], separators=(",", ":"))
                + "\n"
            ).encode()
        )
        y, q = sweep.b.prim(x)
        masses[y] += q * Q((lo + part) * 10**6 - rej, 720**2 * 10**6)
    reference = json.loads((here / "sweep.json").read_text())
    for k in ["product", "reciprocity", "nonpositive", "excluded", "moment_cells"]:
        assert totals[k] == reference["counts"][k]
    assert (
        totals["moment_excluded_millionths"]
        > reference["counts"]["moment_excluded_millionths"]
    )
    mesh = json.loads((here.parent / "cartan" / "mesh_bounds.json").read_text())
    lower, upper = [Q(z, 10**20) for z in mesh["sixth20"]]
    assert lower < upper < 0

    intervals = sweep.b.enclosure()
    answers = {}
    for h in [4, 5]:
        rank = str(2 * h - 6)
        shifts = list(map(Q, reference["answers"][rank]["shift"]))

        def shifted(row):
            return row[h] + sum(c * r for c, r in zip(shifts, row))

        radius = sum(abs(shifted(y)) * q for y, q in masses.items())
        center = [shifted(row) for row in zip(*F)]
        lo, hi = sweep.b.bound(center, intervals)
        lo -= max(z * shifts[3] for z in (lower, upper)) + radius
        hi += radius - min(z * shifts[3] for z in (lower, upper))
        answers[rank] = dict(
            shift=list(map(str, shifts)),
            center=list(map(str, center)),
            radius=str(radius),
            limits_milli=[lo * 1000 // 1, -((-hi * 1000) // 1)],
        )

    def sign(n):
        return (
            answers["2"]["limits_milli"][1] * 10**17
            + answers["4"]["limits_milli"][1] * 10**17 * n * n
            + mesh["sixth20"][1] * n**4
        )

    n = next(n for n in range(1, 2508) if sign(n) < 0)
    return dict(
        rows=len(p),
        digest=digest.hexdigest(),
        counts=totals,
        answers=answers,
        threshold=n,
        scaled_upper_at_start=sign(n),
        scaled_upper_before=sign(n - 1),
    )


if __name__ == "__main__":
    p, F = sweep.b.terms()
    print(json.dumps(estimate(sweep.cells(sys.argv[1], p), p, F), indent=2))
