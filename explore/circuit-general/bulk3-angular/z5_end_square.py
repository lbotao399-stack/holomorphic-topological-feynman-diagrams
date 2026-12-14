"""Two-forest integral in one slot, rank after completion of the square."""

from argparse import ArgumentParser
from pathlib import Path
from itertools import combinations
import json
from one_square import chart, Matrix, P, g, m, new, prior
from z5_112 import jobs, read

indices = (156, 157, 149)


def rank(i, channels, discs):
    d, S, f, h, fields = chart(i, discs)
    x = P([0, 1])
    one = P([1])
    if tuple(m.base.DATA[i]["edges"][15]) == (9, 10):
        u, v = x, one + h
    else:
        u, v = (x + one, h) if jobs(i)[0] == "11" else (x, one)

    def row(j):
        return [
            sum(c * t for c, t in zip(r, (x, one, h)))
            for r in zip(*(g.vector(e) for e in d["currents"][j]))
        ]

    K = [P([c]) for c in g.vector(d["bare"])]
    for edges in combinations(S, 3):
        A = [K] + [row(j) for j in edges]
        L = [
            (-1) ** j * m.cofactor([w[:j] + w[j + 1 :] for w in A]) % f
            for j in range(5)
        ]
        if any(L):
            break
    assert any(L) and all(
        not (sum(c * z for c, z in zip(t, L)) % f)
        for t in [K] + [row(j) for j in range(16)]
    )

    def expand(t):
        return [[r[j] for j in range(f.degree())] for r in (l * t % f for l in L)]

    unknown = expand(v * v) + expand(2 * u * v)
    fixed = Matrix([g.vector(channels)]) * Matrix(expand(u * u))
    ranks = [
        Matrix(z).rank()
        for z in (
            expand(one),
            unknown,
            unknown + fixed.tolist(),
            unknown + expand(u * u),
        )
    ]
    assert ranks == [4, 7, 8, 9]
    return dict(
        index=i,
        **fields,
        edges=edges,
        ranks=ranks,
        digest_fixed=m.digest(list(map(str, fixed.entries()))),
    )


def verify(root):
    records = [read(i, root) for i in indices]
    discs = []
    cases = [rank(r["index"], r["integral"]["channels"], discs) for r in records]
    for i in new + prior:
        chart(i, discs)
    return dict(records=records, cases=cases, sign_primes=g.products(discs))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--index", type=int, choices=indices)
    parser.add_argument("--worker", choices=("scalar", "angular"))
    args = parser.parse_args()
    if args.worker:
        import z5_squares

        assert args.index in indices
        if args.index == 149:
            from z5_blocked import blocked

            z5_squares.star = blocked
        slot = jobs(args.index)[0]
        z5_squares.main(
            args.index, args.root, slot if args.worker == "angular" else "scalar", False
        )
    else:
        print(json.dumps(verify(args.root), indent=1))
