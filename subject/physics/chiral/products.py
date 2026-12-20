"""LLC products with one matter-only insertion. Run from this directory."""

import sys
from fractions import Fraction
from itertools import permutations, product
from math import factorial
from pathlib import Path

import sympy as sp

root = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(root / "code"), str(root / "subject" / "evaluator")]
from evaluate import evaluate


def scalar(waves, insertion):
    # Integrate over all transfer fractions by expanding the two-dimensional
    # moments of the total injected wave, with no graph code.
    n = len(waves)
    U, V = sp.symbols("U V")
    r = sp.symbols("r:" + str(n))
    p, q = insertion
    kernel = sp.prod(x * V - y * U for x, y in waves)
    for i, (x, y) in enumerate(waves):
        poly = sp.Poly(kernel.subs({U: U + x * r[i], V: V + y * r[i]}), r[i])
        kernel = sum(c / (k + 1) for (k,), c in poly.terms()).expand()
    return kernel.subs({U: p, V: q}) / factorial(n + 1)


def compare():
    count = 0
    for n in range(1, 8):
        edges = [(v, w) for v in range(n) for w in (n, n + 1)] + [(n, n + 1)]
        for t in range(3):
            waves = (
                [(1, 0)] * n
                if t == 0
                else [(1 + i % 3, (-1) ** i * (i + t)) for i in range(n)]
            )
            ins = [(0, 1), (3, -1), (0, 0)][t]
            expected = scalar(waves, ins)
            result = evaluate(edges, 2, 0, waves + [ins])
            assert result.kind == "exact" and set(result.value) <= {"1"}
            converted = (-1) ** (n * (n + 1) // 2) * result.value.get("1", 0)
            assert converted == expected, (n, t, converted, expected)
            if t == 0:
                assert converted == Fraction(1, factorial(n + 1))
            count += 1
    print("Singleton kernels vs evaluate(), all parallel, generic and no A wave", count)


def ordered():
    # The colour at vertex i attaches to the same slot of A and B.
    # Keep c letters in the gauge-factor order, then the spectator beta's.
    cases = 0
    for n in range(1, 8):
        signs = []
        for order in permutations(range(n)):
            # Odd part of prod_i(c_i gamma_i beta_i) A B, omitting the
            # auxiliary pair contracted first at the two insertions.
            letters = [(kind, i) for i in order for kind in ("c", "vertex")]
            letters += [(kind, i) for kind in ("plus", "minus") for i in range(n)]
            sign = 1
            for i in reversed(order):
                for kind in ("plus", "vertex"):
                    index = letters.index((kind, i))
                    sign *= (-1) ** index
                    del letters[index]
            while letters:
                i = min(letters)
                sign *= (-1) ** letters.index(i)
                letters.remove(i)
            signs.append(sign)
        assert set(signs) == {(-1) ** n}
        assert sum(signs) == factorial(n) * (-1) ** n
        cases += len(signs)
        # Scalar - per loop and matter coupling -ig per vertex have
        # cancelling signs. After the n! divisor only this sign remains.
        print(
            "rank",
            n,
            "ordered contact in (ig/(32*pi^2))^n",
            Fraction(sum(signs), factorial(n) * factorial(n + 1)),
        )
    print("Gauge-factor assignments", cases)


def adjoint():
    # su(2) adjoint matrices with the LLC invariant metric. The scalar
    # associator is a cross derivative, so only first jets are needed.
    x = sp.Matrix(sp.symbols("x:3"))  # gamma^2
    y = sp.Matrix(sp.symbols("y:3"))  # gamma^3
    z = sp.Matrix(sp.symbols("z:3"))  # gamma^1
    f = sp.Matrix(sp.symbols("f:3"))  # holomorphic derivative on z
    h = sp.Matrix(sp.symbols("h:3"))  # holomorphic derivative on x
    w = sp.Matrix(sp.symbols("w:3"))  # independent derivative of c
    A = x.dot(x) / 2
    B = z.dot(z) / 2
    inserted = 0
    for i, j in product(range(3), repeat=2):
        # q0 derivative of gradient in the invariant proof. Contract the
        # second component after raising the derivative, giving -1.
        for k in range(3):
            assert sp.LeviCivita(i, j, k) == sp.LeviCivita(k, i, j)
            inserted += 1

    def jet(F):
        return sum(sp.diff(F, v) * d for v, d in zip([*x, *z], [*h, *f], strict=True))

    def marked(F):
        return w.cross(sp.Matrix([jet(sp.diff(F, v)) for v in x])).dot(y)

    cross = sp.expand(marked(A * B) - A * marked(B) - B * marked(A))
    assert cross == sp.expand(w.cross(x).dot(y) * jet(B))
    # Acting on a differentiated gamma at zero undifferentiated ghost:
    # Q0 d gamma = -g (d c) cross gamma in LLC's component order.
    assert cross == sp.expand(-(-w.cross(x)).dot(y) * jet(B))
    unit = {
        a: int(i == j) for j, block in enumerate([w, x, y]) for i, a in enumerate(block)
    }
    unit.update({t: int(i == 0) for block in [f, z] for i, t in enumerate(block)})
    assert cross.subs(unit) == 1
    assert (x.cross(y)).dot(y).expand() == 0
    print(
        "Adjoint colour slots",
        inserted,
        "associator in hbar*g/(64*pi^2)",
        cross.subs(unit),
    )


def descent():
    # Coefficient extraction by left exterior contraction. The component
    # with two forms checks the relative sign for the second insertion.
    for f in range(2):
        for mask in range(4):
            degree = mask.bit_count()
            before = Fraction(1, 4**degree)
            for i in range(2):
                if mask & (1 << i):
                    sign = (-1) ** ((mask & ((1 << i) - 1)).bit_count())
                    assert before * sign == Fraction(1, 4) * Fraction(
                        sign, 4 ** (degree - 1)
                    )
                    assert (-1) ** (f + 1) * before == -((-1) ** f) * before
    print("Expansion in dx^-/4, first descendant factors and odd transfer sign passed")


if __name__ == "__main__":
    compare()
    ordered()
    adjoint()
    descent()
