"""Reconstruct both integer word columns from independent polarization tensors."""

from itertools import permutations, product
from math import prod
from pathlib import Path

from flint import fmpq_mat

from heat import LETTERS, MOMENTA, dot
from restriction import det, spin


def values(labels, words):
    x, a, o, *row = labels
    polar = [LETTERS[k][i] for k, i in zip([0] * x + [1] * a + [2] * o, row)]
    res = [0] * len(words)
    active = [
        (i, p, d)
        for i, (types, p, d) in enumerate(words)
        if types == "X" * x + "A" * a + "O" * o
    ]
    if not active:
        return res
    for X, A, O in product(
        permutations(range(x)),
        permutations(range(x, x + a)),
        permutations(range(x + a, 4)),
    ):
        sign = (-1) ** sum(
            i > j for t in (X, A) for k, i in enumerate(t) for j in t[k + 1 :]
        )
        s = spin([polar[i][1] for i in A], [polar[i][2] for i in O])
        if not s:
            continue
        low = [MOMENTA[i] for i in X + A + O] + [polar[i][1] for i in O]
        for i, p, d in active:
            v = prod(dot(polar[k][1], low[j]) for k, j in zip(X, p))
            res[i] += sign * s * v * prod(det(low[j], low[k], low[l]) for j, k, l in d)
    return res


def solve():
    table = Path("currents.txt").read_text().splitlines()
    assert [l.split()[:3] for l in table[:2]] == [
        ["AOO", "-", "013,014"],
        ["XOO", "1", "013,014"],
    ]
    # Read the contractions, withholding the two integer coefficient columns.
    terms = []
    for line in table[2:]:
        types, p, d = line.split()[:3]
        pairing = tuple(map(int, p.replace("-", "")))
        wedges = [tuple(map(int, v)) for v in d.split(",")]
        assert len(types) == 4 and len(pairing) == types.count("X")
        assert len(wedges) == 1 + types.count("O") // 2
        used = pairing + tuple(j for tr in wedges for j in tr)
        assert all(i in used for i in range(len(pairing)))
        assert all(used.count(i) == 1 for i in range(4, 4 + types.count("O")))
        terms.append((types, pairing, wedges))
    assert len(terms) == 57
    rows = [
        list(map(int, s.split()))
        for s in Path("ward/frame.in").read_text().splitlines()
    ]
    M = [values(r[:7], terms) for r in rows]
    F = [r[7:] for r in rows]
    H, n = fmpq_mat([x + y for x, y in zip(M, F)]).rref()
    assert len(rows) == 1021 and n == 57 and fmpq_mat(M).rank() == 57
    lifts = [r[57:] for r in H.tolist()[:57]]
    assert fmpq_mat(M) * fmpq_mat(lifts) == fmpq_mat(F)
    # Set the last independent pair of boundary coordinates to zero.
    picks = []
    for i in reversed(range(57)):
        if fmpq_mat([lifts[k][2:] for k in picks + [i]]).rank() > len(picks):
            picks.append(i)
            if len(picks) == 2:
                break
    correction = fmpq_mat([lifts[i][2:] for i in picks]).solve(
        -3 * fmpq_mat([lifts[i][:2] for i in picks])
    )
    change = fmpq_mat([[3, 0], [0, 3]] + correction.tolist())
    coeff = fmpq_mat(lifts) * change
    assert all(z.q == 1 for z in coeff.entries())
    print(
        "frame rows", len(rows), "word rank", n, "zero coordinates (zero-based)", picks
    )
    print("two lifts and two doubled boundary coefficients")
    print(change)
    for name, col in zip("PQ", coeff.transpose().tolist()):
        print(name, *(int(v) for v in col))
    assert coeff == fmpq_mat([list(map(int, s.split()[3:])) for s in table[2:]])
    assert fmpq_mat(M) * coeff == fmpq_mat(F) * change


if __name__ == "__main__":
    solve()
