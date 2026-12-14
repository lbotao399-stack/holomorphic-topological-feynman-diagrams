"""Alternate quadrature and exact one-point tests on the signed core 1 integral."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json, sys
from flint import arb, ctx, fmpq as Q

root = (
    Path(__file__).resolve().parents[2] / "explore/five-d-cs-costello/order-six/cartan"
)
sys.path.insert(0, str(root))
import signed5 as test


def main(rows):
    ref = json.loads((root / "signed5.json").read_bytes())
    for record, (den, f) in zip(ref["coefficients"], rows, strict=True):
        assert record["denominator"] == den
        raw = json.dumps(
            sorted((int(i), int(j), str(v)) for (i, j), v in f.to_dict().items())
        )
        assert sha256(raw.encode()).hexdigest() == record["sha256"]
    ctx.prec = 384
    err = 8 * test.bound * Q(1, 4) ** 126 * Q(4, 3)
    assert err < Q(1, 10**46)
    pts = test.nodes(16, 63)
    intervals = []
    for side in range(2):
        grid, rate = test.bound_data(side, rows)
        assert rate < Q(3, 10)
        val = test.integrate(grid, pts) + arb(0, arb(err / 2))
        intervals.append(val)
    assert [test.enclosure(x) for x in intervals] == ref["sectors"]
    total = sum(intervals)
    assert test.enclosure(total) == ref["without_pi"]
    assert test.enclosure(total * arb.pi()) == ref["with_pi"]
    return dict(
        parts=16,
        order=63,
        bits=384,
        settings=2 * len(pts) ** 2,
        error=str(err),
        denominator=10**40,
        bare=test.enclosure(total),
        marked=test.enclosure(total * arb.pi()),
    )


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("path")
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--polynomials", type=Path)
    args = parser.parse_args()
    coeff = test.read(args.path, args.cache)
    if args.polynomials:
        rows = []
        for t in range(4):
            den, terms = json.loads((args.polynomials / f"phyall{t}.json").read_bytes())
            rows.append((den, test.ctx.from_dict({(i, j): Q(v) for i, j, v in terms})))
    else:
        rows = [test.poly(coeff, i) for i in range(4)]
    assert len(test.check(coeff, rows)) == 5
    print(json.dumps(main(rows), indent=1))
