"""Exact checks of the mixed derivative, operator block signs and trace counts."""

from collections import Counter
from fractions import Fraction as F
from itertools import product

assert __debug__


def add(*terms):
    out = Counter()
    for term in terms:
        out.update(term)
    return {k: v for k, v in out.items() if v}


def scale(x, t):
    return {k: t * v for k, v in x.items() if t * v}


def mul(*terms):
    ans = {(): 1}
    for x in terms:
        q = Counter()
        for a, r in ans.items():
            for b, t in x.items():
                if set(a).intersection(b):
                    continue
                sign = (-1) ** sum(i > j for i in a for j in b)
                q[tuple(sorted(a + b))] += sign * r * t
        ans = {k: v for k, v in q.items() if v}
    return ans


def left(x, i):
    return {
        a[:j] + a[j + 1 :]: v * ((-1) ** j)
        for a, v in x.items()
        for j, slot in enumerate(a)
        if slot == i
    }


def right(x, i):
    return {
        a[:j] + a[j + 1 :]: v * ((-1) ** (len(a) - 1 - j))
        for a, v in x.items()
        for j, slot in enumerate(a)
        if slot == i
    }


def check_hessian():
    # The adjoint representation of two commuting copies of so(3).
    # Two copies let a symmetric coefficient give a nonzero fourth exterior power.
    indices = range(6)

    def f(i, j, k):
        if len({i, j, k}) < 3 or i // 3 != j // 3 or i // 3 != k // 3:
            return 0
        return 1 if (i - j) % 3 == 2 else -1

    psi = [{(i,): 1} for i in indices]
    k = [[int(i == j) + (1 + i) * (1 + j) for j in indices] for i in indices]
    q = [
        add(
            *(
                scale(mul(psi[j], psi[slot]), F(f(i, j, slot), 2))
                for j, slot in product(indices, indices)
            )
        )
        for i in indices
    ]
    kq = [add(*(scale(q[j], k[i][j]) for j in indices)) for i in indices]
    mark = scale(add(*(mul(q[i], kq[i]) for i in indices)), F(1, 2))
    assert mark
    b = [[right(q[i], j) for j in indices] for i in indices]
    c = [
        [add(*(scale(psi[slot], -f(i, j, slot)) for slot in indices)) for j in indices]
        for i in indices
    ]
    for i, j in product(indices, indices):
        assert b[i][j] == scale(c[j][i], -1)
        bc = add(*(mul(b[i][slot], c[slot][j]) for slot in indices))
        assert bc == add(*(scale(q[slot], f(i, slot, j)) for slot in indices))
        grad = left(mark, i)
        assert grad == add(*(mul(c[i][slot], kq[slot]) for slot in indices))
        cross = add(
            *(
                scale(mul(c[i][a], b[r][j]), k[a][r])
                for a, r in product(indices, indices)
            )
        )
        same = add(*(scale(kq[slot], -f(i, slot, j)) for slot in indices))
        assert right(grad, j) == add(cross, same)
    print(
        "nonzero four-spinor coefficients",
        len(mark),
        "mixed and diagonal Hessian entries",
        len(indices) ** 2,
    )


def blocks():
    # Noncommuting words, b,c odd.  V denotes the adjoint of v.
    odd = set("bcvV")
    D = {"u": {}, "v": {"u": -1}, "V": {"u": 1}, "k": {"v": 1, "V": 1}}
    h = {
        "u": {"v": -F(1, 2), "V": F(1, 2)},
        "v": {"k": F(1, 2)},
        "V": {"k": F(1, 2)},
        "k": {},
    }

    def op(A, T):
        ans = Counter()
        for (i, j, s), v in A.items():
            for t, x in enumerate(s):
                sig = (-1) ** sum(y in odd for y in s[:t])
                for a, b in T.get(x, {}).items():
                    ans[i, j, s[:t] + a + s[t + 1 :]] += sig * v * b
        return add(ans)

    def multiple(A, B):
        ans = Counter()
        for (i, j, s), v in A.items():
            for (k, slot, t), u in B.items():
                if j == k:
                    ans[i, slot, s + t] += v * u
        return add(ans)

    def action(A, neg=-1):
        return add(multiple(L, A), scale(multiple(A, L), neg))

    L = {(0, 1, "b"): 1, (1, 0, "c"): 1}
    H0 = {(0, 0, "u"): 1}
    H1 = {(0, 1, "Vb"): -1, (1, 0, "cv"): 1}
    H2 = {(1, 1, "ckb"): 1}
    M = {(0, 1, "kb"): -1}
    assert not op(H0, D)
    assert op(H1, D) == action(H0)
    assert action(H1) == add(op(H2, D), {(0, 0, "bcv"): 1, (0, 0, "Vbc"): 1})
    assert scale(action(M, 1), -1) == {(0, 0, "kbc"): 1, (1, 1, "ckb"): 1}
    for A in (H0, H1, H2, M):
        assert not op(op(A, D), D)
        assert add(op(op(A, D), h), op(op(A, h), D)) == A
    print("operator differential square and contraction", 4, "block identities", 4)


def bounds():
    for s in (4, 3):
        for n in range(5):
            R = 2 * s + 2 + n
            assert (R + 5) // 2 <= 9
        for n in range(4):
            L = 2 * s + 2 * n + 1
            assert L <= 13 or (L == 15 and s == 4 and 2 * n == 6)
        print(
            "old metric currents",
            s,
            "maximum R",
            2 * s + 6,
            "cycles after B",
            (2 * s + 11) // 2,
        )
    for n in (11, 12):
        sizes = [min(i, j) for i, j in product(range(2, n), repeat=2) if i + j + 6 <= n]
        assert max(sizes) == n // 2 - 3
    assert (-1) ** (10 + 15 + 5 + 5) == -1
    print("separate labels at lengths 11,12 force a cycle of length at most", 2, 3)


if __name__ == "__main__":
    check_hessian()
    blocks()
    bounds()
