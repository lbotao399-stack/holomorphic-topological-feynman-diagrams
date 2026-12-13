"""Original path orientations, full Lie-algebra controls and local integrals."""

from fractions import Fraction
from itertools import product
from math import comb, factorial

import sympy as sp

from signs import trees, orientations, placements, flow
from htk import Graph, SPReduction
from htk.conventions import S2_kernel
from transfer import triangle, beta, Q


def geometry():
    for n in range(1, 6):
        (tree,) = [g for g in trees(n) if orientations(g)]
        graph = Graph(2 * n + 2, tree.edges)
        reducer = SPReduction(graph)
        for d, s, f in orientations(tree):
            lam = dict(zip(s, [(1, 0, 0)] + [(0, 1, 0)] * n + [(0, 0, 1)]))
            native = S2_kernel(reducer.kernel(lam, check=1), n)
            test = f * Fraction(
                2 ** (n + 1),
                factorial(n + 2) * factorial(n) ** 2 * factorial(n + 1) ** 2,
            )
            assert native == test, (tree.name, s, native, test)
            print(tree.name, "oriented outputs", s, "period", native, flush=True)


def local():
    # On the triangle with barycentric coordinates u, v-u and 1-v,
    # expand v and 1-u positively and integrate by simplex factorials.
    count = 0
    for a, b, c, d in product(range(13), repeat=4):
        if a + b + c + d > 20:
            continue
        v = sum(
            Q(
                comb(b, i)
                * comb(c, j)
                * factorial(a + i)
                * factorial(b - i + j)
                * factorial(c - j + d),
                factorial(2 + a + b + c + d),
            )
            for i, j in product(range(b + 1), range(c + 1))
        )
        assert triangle(a, b, c, d) == v
        count += 1
    for a, b in product(range(13), repeat=2):
        assert beta(a, b) == sum(
            Q((-1) ** i * comb(b, i), a + i + 1) for i in range(b + 1)
        )
    print(count, "triangle moments and 169 interval moments")


def matrices():
    def rot(n, i, j):
        a = sp.zeros(n)
        a[i - 1, j - 1], a[j - 1, i - 1] = 1, -1
        return a

    yield (
        "su(3)",
        8,
        -sp.Integer(2),
        sp.I * sp.diag(1, 2, -3),
        sp.I * sp.diag(2, 3, -5),
        rot(3, 1, 2) + rot(3, 1, 3) + rot(3, 2, 3),
    )
    yield (
        "so(5)",
        10,
        -sp.Rational(1, 2),
        rot(5, 1, 2) + 2 * rot(5, 3, 4),
        2 * rot(5, 1, 2) + 3 * rot(5, 3, 4),
        rot(5, 1, 3) + rot(5, 1, 5) + rot(5, 3, 5),
    )


def bracket(x, y):
    return x * y - y * x


def dimension(gens):
    # The complex rank is a lower bound for the real dimension.
    basis = []
    queue = list(gens)
    while queue:
        z = queue.pop()
        if sp.Matrix([list(x) for x in basis + [z]]).rank() > len(basis):
            queue.extend(bracket(x, z) for x in gens)
            basis.append(z)
    return len(basis)


def colors():
    for name, dim, metric, h, k, t in matrices():
        assert dimension((h, k, t)) == dim
        assert bracket(h, k).is_zero_matrix
        assert all((x + x.H).is_zero_matrix and x.trace() == 0 for x in (h, k, t))
        x = t
        for a in (h, k) * 6:
            x = bracket(a, x)
        multiplier = metric * (x * t).trace()
        assert multiplier.is_Integer and multiplier
        count = 0
        for b in range(6):
            for inner, outer in product(trees(b), trees(5 - b)):
                for rev in (False, True):
                    for pi, po in product(
                        placements(inner, "i", rev), placements(outer, "o", rev)
                    ):
                        vi, vj = pi[3], po[3]
                        ci, co = pi[4], po[4]
                        sign = (
                            flow(inner, ("s", vi), ci) * flow(outer, ("d", vj), co) // 4
                        )

                        def matrix_tree(node, special):
                            if node[0] == "bracket":
                                return bracket(
                                    matrix_tree(node[1], special),
                                    matrix_tree(node[2], special),
                                )
                            return t if node == special else next(ordinary)

                        for seq in [(h, k) * 6, (k,) * 6 + (h,) * 6]:
                            ordinary = iter(seq)
                            left = matrix_tree(inner.rooted(("s", vi)), ci)
                            right = matrix_tree(outer.rooted(("d", vj)), co)
                            assert next(ordinary, None) is None
                            assert metric * (left * right).trace() == sign * multiplier
                            count += 1
        assert count == 88
        print(
            name,
            "generated dimension",
            dim,
            "physical multiplier",
            multiplier,
            "checks",
            count,
        )


if __name__ == "__main__":
    geometry()
    local()
    colors()
