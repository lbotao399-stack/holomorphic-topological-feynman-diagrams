"""Braids of the M2 highest-root sector, over Q[x]/Phi_{2(N+M)}.

Without arguments, run the exact checks. With N M d [r1 ... r_{N-1}],
emit the path coordinates and the sparse columns of d-strand exchanges
at the given reversed segment counts (default vacuum).
"""

import sys
from itertools import pairwise
from math import gcd
from pathlib import Path

from flint import fmpq_poly as Polynomial
from flint import fmpz_poly

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fusion

ZERO = Polynomial([])
ONE = Polynomial([1])


def add(column, key, value):
    value = column.get(key, ZERO) + value
    if value:
        column[key] = value
    else:
        column.pop(key, None)


class Braids:
    def __init__(self, N, M):
        if min(N, M) < 2 or gcd(N, M) != 1:
            raise ValueError("Use coprime N,M >= 2.")
        self.N, self.M = N, M
        self.q = q = N + M
        self.vac = (0,) * (N - 1)
        self.theta = (1,) * (N - 1)
        self.mod = Polynomial(fmpz_poly.cyclotomic(2 * q))
        x = Polynomial([0, 1])
        self.roots = [x**k % self.mod for k in range(2 * q)]
        self.v = self.root(N)
        self.inv_v = self.root(-N)
        self.phase = self.v - self.inv_v
        self.jump = {
            d: self.mul(self.phase, self.inv(ONE - self.root(-2 * N * d)))
            for d in range(1 - q, q)
            if d
        }
        self.prefix = self.projectors()
        self.cache = {}
        self.blocks = {}
        self.crossings = {}
        self.matrices = {}
        self.words = 0

    def root(self, n):
        assert int(n) == n
        return self.roots[int(n) % (2 * self.q)]

    def mul(self, x, y):
        return (x * y) % self.mod

    def inv(self, x):
        g, b, _ = x.xgcd(self.mod)
        assert g == 1 and self.mul(x, b) == 1
        return b

    def axpy(self, u, f, v):
        if f:
            for key, value in v.items():
                add(u, key, self.mul(f, value))

    def valid(self, rows):
        return rows[0] - rows[-1] <= self.M and all(x >= y for x, y in pairwise(rows))

    def options(self, rows):
        for i in range(self.N):
            nxt = list(rows)
            nxt[i] += 1
            if self.valid(nxt):
                yield i, tuple(nxt)

    def projectors(self):
        # Standalone path of the antisymmetric column then the top box.
        rows = (0,) * self.N
        for_path = []
        for r, target in enumerate([*range(self.N - 1), 0]):
            opts = dict(self.options(rows))
            x = self.root(2 * self.N * (rows[target] - target))
            for j in opts:
                if j != target:
                    y = self.root(2 * self.N * (rows[j] - j))
                    for_path.append((r, y, self.inv(x - y)))
            rows = opts[target]
        assert tuple(x - 1 for x in rows) == fusion.sheets(self.theta)
        return for_path

    def action(self, rows, word, k):
        key = (rows, word, k)
        if key in self.cache:
            return self.cache[key]
        state = list(rows)
        for j in word[:k]:
            state[j] += 1
        i, j = word[k : k + 2]
        diff = (state[j] - j + int(i == j)) - (state[i] - i)
        a = self.jump[diff]
        state[j] += 1
        out = [(word, a)]
        if i != j and self.valid(state):
            rev = word[:k] + (j, i) + word[k + 2 :]
            b = a + self.inv_v
            assert (
                self.mul(b, self.jump[-diff] + self.inv_v)
                == ONE + self.mul(a, self.phase - a)
                != ZERO
            )
            out.append((rev, b))
        else:
            assert a in (self.v, -self.inv_v)
        self.cache[key] = out
        return out

    def generator(self, rows, column, k):
        out = {}
        for w, f in column.items():
            for target, x in self.action(rows, w, k):
                add(out, target, self.mul(f, x))
        return out

    def project(self, rows, column):
        for r, b, scale in self.prefix:
            moved = column
            for k in (*range(r - 1, -1, -1), *range(r)):
                moved = self.generator(rows, moved, k)
            self.axpy(moved, -b, column)
            column = {w: self.mul(x, scale) for w, x in moved.items()}
        return column

    def append_basis(self, basis, column):
        for w, v in basis.items():
            self.axpy(column, -column.get(w, ZERO), v)
        if not column:
            return
        pivot = min(column)
        c = self.inv(column[pivot])
        column = {w: self.mul(x, c) for w, x in column.items()}
        for v in basis.values():
            self.axpy(v, -v.get(pivot, ZERO), column)
        basis[pivot] = column

    def endpoints(self, start):
        if start in self.blocks:
            return self.blocks[start]
        result = {}
        rows = fusion.sheets(start)

        def grow(r, word):
            if len(word) == self.N:
                self.words += 1
                v = self.project(rows, {word: ONE})
                if v:
                    target = fusion.partial(tuple(x - 1 for x in r))
                    self.append_basis(result.setdefault(target, {}), v)
                return
            for j, nxt in self.options(r):
                grow(nxt, word + (j,))

        grow(rows, ())
        assert {t: len(b) for t, b in result.items()} == fusion.adjoint(self.M, start)
        for basis in result.values():
            for w, col in basis.items():
                assert (
                    self.project(rows, col) == col
                    and col[w] == ONE
                    and len(basis.keys() & col.keys()) == 1
                )
        self.blocks[start] = result
        return result

    def tensor(self, start, mid, end, w1, w2):
        left = self.endpoints(start)[mid][w1]
        right = self.endpoints(mid)[end][w2]
        return {
            x + y: self.mul(a, b) for x, a in left.items() for y, b in right.items()
        }

    def cross(self, start, mid, end, w1, w2):
        # Two adjacent packets suffice, independently of the number of lines.
        query = (start, mid, end, w1, w2)
        if query in self.crossings:
            return self.crossings[query]
        N = self.N
        rows = fusion.sheets(start)
        col = self.tensor(*query)
        for j in range(N):
            for k in range(N + j - 1, j - 1, -1):
                col = self.generator(rows, col, k)
        col = {w: self.mul(x, self.root(-N * N)) for w, x in col.items()}
        out = {}
        reconstructed = {}
        for w, x in col.items():
            u, v = w[:N], w[N:]
            next_rows = tuple(r + u.count(i) - 1 for i, r in enumerate(rows))
            m = fusion.partial(next_rows)
            if u in self.endpoints(start).get(m, {}) and v in self.endpoints(m).get(
                end, {}
            ):
                out[m, u, v] = x
                self.axpy(reconstructed, x, self.tensor(start, m, end, u, v))
        assert col and col == reconstructed
        self.crossings[query] = out
        return out

    def basis(self, d, target):
        # Work backwards with the self-dual edge first to avoid irrelevant packets.
        out = []

        def visit(back, at):
            if len(back) == d:
                if at == self.vac:
                    out.append(back[::-1])
                return
            for prev in sorted(fusion.adjoint(self.M, at)):
                if max(prev) > d - len(back) - 1:
                    continue
                for word in sorted(self.endpoints(prev)[at]):
                    visit(back + ((at, word),), prev)

        visit((), target)
        return sorted(out)

    def representation(self, d, target):
        key = (d, target)
        if key in self.matrices:
            return self.matrices[key]
        if len(target) != self.N - 1 or not self.valid(fusion.sheets(target)):
            raise ValueError("Illegal target")
        basis = self.basis(d, target)
        index = {w: i for i, w in enumerate(basis)}
        gens = []
        for k in range(d - 1):
            matrix = []
            for path in basis:
                start = path[k - 1][0] if k else self.vac
                (mid, w1), (end, w2) = path[k : k + 2]
                column = {}
                for (m, x, y), value in self.cross(start, mid, end, w1, w2).items():
                    target_path = path[:k] + ((m, x), (end, y)) + path[k + 2 :]
                    column[index[target_path]] = value
                matrix.append(column)
            gens.append(matrix)
        self.matrices[key] = (basis, gens)
        return basis, gens

    def identity(self, size, x=ONE):
        return [{i: x} for i in range(size)]

    def compose(self, *matrices):
        # Conventional matrix product, applied rightmost first.
        result = matrices[-1]
        for left in reversed(matrices[:-1]):
            tmp = []
            for col in result:
                v = {}
                for j, x in col.items():
                    self.axpy(v, x, left[j])
                tmp.append(v)
            result = tmp
        return result

    def power(self, A, n):
        B = self.identity(len(A))
        while n:
            if n & 1:
                B = self.compose(B, A)
            n //= 2
            if n:
                A = self.compose(A, A)
        return B

    def trace(self, A):
        return sum((col.get(i, ZERO) for i, col in enumerate(A)), ZERO)

    def check(self, d, target):
        basis, generators = self.representation(d, target)
        for i, A in enumerate(generators):
            for j, B in enumerate(generators[:i]):
                if i == j + 1:
                    assert self.compose(A, B, A) == self.compose(B, A, B)
                else:
                    assert self.compose(A, B) == self.compose(B, A)
        shift = fusion.h(self.M, target) - d * fusion.h(self.M, self.theta)
        central = self.power(self.compose(*generators), d)
        assert central == self.identity(len(basis), self.root(2 * self.q * shift))
        return basis, generators

    def two(self):
        for target, copies in fusion.adjoint(self.M, self.theta).items():
            basis, (A,) = self.check(2, target)
            assert len(basis) == copies
            x = self.root(
                self.q * (fusion.h(self.M, target) - 2 * fusion.h(self.M, self.theta))
            )
            if copies == 1:
                assert A == [{0: x}]
            else:
                assert copies == 2 and not self.trace(A)

    def four(self):
        basis, (A, B, C) = self.check(4, self.vac)
        expected = sum(x * x for x in fusion.adjoint(self.M, self.theta).values())
        assert len(basis) == expected
        # Conjugate the first vacuum projector to the second pair.
        indices = [i for i, row in enumerate(basis) if row[1][0] == self.vac]
        assert len(indices) == 1
        i = indices[0]
        rot = self.compose(A, B)
        invrot = self.compose(
            self.power(B, 2 * self.q - 1), self.power(A, 2 * self.q - 1)
        )
        assert self.compose(rot, invrot) == self.identity(len(basis))
        weight = self.mul(rot[i][i], invrot[i][i])
        dim = self.mul(
            self.root(self.N**2) - self.root(-(self.N**2)), self.inv(self.phase)
        )
        dim = self.mul(dim, dim) - ONE
        assert self.mul(weight, self.mul(dim, dim)) == ONE
        assert A != B and B != C
        trace = self.trace(self.compose(A, self.power(B, 2 * self.q - 1)))
        return len(basis), weight, trace


def display(N, M, d, segments):
    a = Braids(N, M)
    if d < 2:
        raise ValueError("Need at least two strands")
    target = segments or a.vac
    basis, matrices = a.check(d, target)
    print(f"x = exp(pi*i/{a.q})", "modulus", a.mod)
    print("basis entries (segments, pivot rows counted from 0)")
    for j, path in enumerate(basis):
        print(j, path)
    for i, matrix in enumerate(matrices, 1):
        print("positive exchange", i, "columns")
        for j, col in enumerate(matrix):
            print(j, dict(sorted(col.items())))


def replay():
    paired = {}
    for N, M in (
        (2, 3),
        (2, 5),
        (2, 7),
        (3, 2),
        (3, 4),
        (3, 5),
        (4, 3),
        (4, 5),
        (5, 4),
        (5, 6),
        (4, 7),
    ):
        a = Braids(N, M)
        a.two()
        n, w, t = a.four()
        paired[N, M] = (n, w, t)
        if (M, N) in paired:
            assert paired[M, N] == paired[N, M]
        print(
            "ranks",
            N,
            M,
            "four-point blocks",
            n,
            "paths",
            a.words,
            "two-packet columns",
            len(a.crossings),
            flush=True,
        )
        print("vacuum overlap", w, "trace sigma1 sigma2^-1", t, flush=True)
    print(
        "two-strand phases, projected columns, braid and full twist, vacuum overlaps and rank swaps passed"
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    if len(sys.argv) > 1:
        n, m, d, *segments = map(int, sys.argv[1:])
        display(n, m, d, tuple(segments))
    else:
        replay()
