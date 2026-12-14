"""Signed matching bounds on irreducible disks under corner motion."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import permutations
from math import prod, isqrt
from flint import fmpz_mat as Mat
from pathlib import Path
from tempfile import TemporaryDirectory
import itertools, json, subprocess
from tri import tri, diags, orientation, sign, chord
from matching import assignments, pair_bound
from support import classification
from ternary import laws

here = Path(__file__).resolve().parent


def signs(t):
    e = diags(t)
    ori = orientation(t)
    for p in assignments(t):
        a0 = ori * sign(
            [e.index(chord((i + 3, k))) for i, g in enumerate(p) for k in g]
        )
        # Only a root assigned the mobile edge can absorb its derivative.
        for root, r in enumerate(p, 3):
            if 1 not in r or 0 in r:
                continue
            c = [
                tuple(k for k, r in enumerate(p, 3) if i in r) if i != root else (1,)
                for i in range(3, 9)
            ]
            for pred in itertools.product(*c):
                reached = [1]
                for a in reached:
                    reached.extend(i for i, b in enumerate(pred, 3) if b == a)
                if len(reached) != 7:
                    continue
                # Surviving indicators determine which mates are allowed.
                allowed = [[k for k in (x, *g) if k >= 3] for x, g in zip(pred, p)]
                for target in itertools.product(*allowed):
                    if any(target[k - 3] != i for i, k in enumerate(target, 3)):
                        continue
                    s = -a0
                    triples = []
                    for i, (x, f, j) in enumerate(zip(pred, p, target), 3):
                        # Replace the derivative column at the root by minus corner A.
                        seq = [
                            x,
                            *([a if a != 1 else 0 for a in f] if i == root else f),
                        ]
                        h = seq.index(j)
                        del seq[h]
                        s *= (-1) ** (1 + h) * sign(seq)
                        triples.append(tuple(sorted(seq)))
                    yield target, pred, s, tuple(triples)


def emit(stream):
    ndisks = total = tests = labeled = active = probes = nonzero = 0
    for disk, t in enumerate(tri(6)):
        if classification(t) != "irreducible":
            continue
        ndisks += 1
        neighbors = [
            {j for a, b in diags(t) if i in (a, b) for j in (a, b) if j != i}
            for i in range(9)
        ]
        weight = len(neighbors[1] - neighbors[0])
        match = defaultdict(set)
        full = list(signs(t))
        for target, _, s, rows in full:
            match[target].add((s, rows))
        checked = check(t, full)
        probes += len(checked)
        nonzero += sum(w != 0 for w in checked)
        total += len(match)
        tests += sum(map(len, match.values()))
        for p in permutations(range(1, 7)):
            labels = [0, 7, 8, *p]
            faces = [tuple(labels[i] for i in e) for e in t]
            if any(
                8 in r and r[(r.index(8) + 1) % 3] > r[(r.index(8) + 2) % 3]
                for r in faces
            ):
                continue
            labeled += 1
            active += len(match)
            print(
                disk,
                weight,
                len(match),
                *[v for row in faces for v in row],
                *[labels[m[p.index(i)]] for m in match for i in range(1, 7)],
                file=stream
            )
            for q in match.values():
                print(
                    len(q),
                    *[
                        x
                        for s, tags in sorted(q)
                        for x in [s, *[labels[i] for row in tags for i in row]]
                    ],
                    file=stream
                )
    return dict(
        disks=ndisks,
        matchings=total,
        forests=tests,
        labeled=labeled,
        candidates=active,
        determinant_checks=probes,
        nonzero=nonzero,
    )


def check(t, full):
    """Compare whole signed tree sums with unexpanded corner derivatives."""
    E = diags(t)
    length = {e: 1 + ((i + 2) ** 3 + 7 * i) % 103 for i, e in enumerate(E)}
    C = Mat([[int(a == i) - int(b == i) for a, b in E] for i in range(3, 9)])
    W = Mat([[int(i == j) * length[E[j]] for i in range(18)] for j in range(18)])
    B = Mat([[int(a == i) - int(b == i) for i in [1, 2]] for a, b in E])
    M = C * W * C.transpose()
    U = int(M.det())
    Y = [[0, 0], [U, 0], [0, U]] + [
        [int(u * U) for u in r] for r in (-M.inv() * C * W * B).tolist()
    ]

    def bracket(abc):
        (a, b), (c, d), (e, f) = [Y[i] for i in abc]
        return (c - a) * (f - b) - (d - b) * (e - a)

    totals = defaultdict(int)
    for target, pred, s, rows in full:
        totals[target] += (
            s
            * prod(length[chord((i, x))] for i, x in enumerate(pred, 3))
            * prod(map(bracket, rows))
        )
    for m in itertools.permutations(range(3, 9)):
        if any(
            j == i or m[j - 3] != i or chord((i, j)) not in length
            for i, j in enumerate(m, 3)
        ):
            continue
        cols = []
        for a, b in E:
            z = [0] * 18
            for i, k in [(a, b), (b, a)]:
                if i < 3:
                    continue
                j = m[i - 3]
                r = 3 * (i - 3)
                z[r] = int(M[i - 3, i - 3]) * int(k == j) - length[chord((i, j))]
                z[r + 1] = Y[k][0] - Y[i][0]
                z[r + 2] = Y[k][1] - Y[i][1]
            cols.append(z)
        assert not Mat(cols).det()
        v = 0
        for e, (a, b) in enumerate(E):
            if a != 1:
                continue
            col = [0] * 18
            col[3 * (b - 3) + 1] = U
            v += int(Mat(cols[:e] + [col] + cols[e + 1 :]).det())
        assert orientation(t) * v == totals[m]
    return list(totals.values())


def run():
    costs = [
        228109,
        -199120,
        -39530,
        17252,
        21276,
        -79075,
        500118,
        127269,
        -144522,
        132470,
        228157,
    ]
    with TemporaryDirectory() as root:
        base = Path(root)
        (base / "moving.hpp").write_text(
            (here / "ternary.cpp").read_text().split("int main()")[0]
        )
        exe = base / "moving"
        with (base / "input").open("w") as stream:
            print(*costs, file=stream)
            stats = emit(stream)
        subprocess.run(
            [
                "g++",
                "-I",
                str(base),
                "-I",
                str(here),
                "-O3",
                "-std=c++17",
                "-fsanitize=signed-integer-overflow",
                "-fno-sanitize-recover=all",
                str(here / "moving_hermite.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        with (base / "input").open("rb") as stream:
            n, s, c, k, gap = map(
                int, subprocess.check_output([exe], stdin=stream).split()
            )
    assert n == 330948 and k == 55239
    expected = sum(p * a for p, a in zip(costs, laws(6), strict=True))
    mass = (expected + Q(gap, 6)) / 1000
    J = Q(61396825, 10**9)
    assert pair_bound() < J
    square = 15 * J**3 * mass
    micro = 1 + isqrt(int(10**12 * square))
    assert 0 < micro < 2600000
    return dict(
        **stats,
        states=n,
        admissions=s,
        largest=c,
        orbits=k,
        maximum_gap=gap,
        mean_price=str(expected),
        mean_squares=str(mass),
        upper_1e6=micro
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
