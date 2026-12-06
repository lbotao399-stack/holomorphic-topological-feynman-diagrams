"""Order-four real su(2) Ward component with one constant external ghost."""

from argparse import ArgumentParser
from fractions import Fraction
from itertools import permutations, product
import json
from pathlib import Path

from colours import Op, apply_op, trees
from order_five import momenta
from path_integral import path_integral, path_order

HERE = Path(__file__).resolve().parent


def parity(sequence):
    return (-1) ** sum(x > y for i, x in enumerate(sequence) for y in sequence[i + 1 :])


def bracket(i, j):
    if i == 0 or j == 0 or abs(i) == abs(j):
        return 0
    sign = (1 if i * j > 0 else -1) * (1 if (abs(j) - abs(i)) % 3 == 1 else -1)
    return sign * (6 - abs(i) - abs(j))


def colour(tree, special_in, special_out, x, y):
    def descend(branch):
        if branch[0] == "bracket":
            return bracket(descend(branch[1]), descend(branch[2]))
        if branch == ("d", special_in):
            return x
        if branch == ("s", special_out):
            return y
        return 3

    anchor = ("d", special_in)
    val = descend(tree.rooted(anchor))
    return (1 if val*x > 0 else -1) if abs(val) == abs(x) else 0


def calculate():
    # The differentiated c and the four b's give exactly six c outputs.
    types = ("b", "b", "b", "b", "c")
    observable = tuple((("O", k), ty) for k, ty in enumerate(types))
    modes = momenta(3)
    rows = {}
    on_output, on_input = bracket(3, 1), bracket(1, 3)
    assert (on_output, on_input) == (2, -2) and bracket(3, 3) == 0
    for tree in trees(4):
        slots = []
        for sj, sv in product(range(5), tree.outputs):
            outer_color = colour(tree, sj, sv, 1, on_output)
            # Anticommuting the left ghost derivative through Q4 gives -1.
            # The adjoint action on the first input supplies [T1,T3]=-T2.
            inner_color = -colour(tree, sj, sv, on_input, 1)
            if outer_color or inner_color:
                slots.append((sj, sv, outer_color, inner_color))
        values = []
        for sj, sv, outer_color, inner_color in slots:
            _, spoke_order, _ = path_order(tree)
            cartan = tuple(
                sorted((s for s in range(5) if s != sj), key=spoke_order.__getitem__)
            )
            mapping = {sj: 0, **{spoke: k + 1 for k, spoke in enumerate(cartan)}}
            op = Op(tree, "i")

            def component(binding):
                terms = [
                    (s, m)
                    for s, m in apply_op(op, observable, binding)
                    if all(t == "c" for _, t in m)
                ]
                assert len(terms) == 1 and [t for t, _ in terms[0][1]] == op.outtags()
                return terms[0][0]

            base = component(tuple(("O", mapping[j]) for j in range(5)))
            for perm in permutations(range(1, 5)):
                labels = {sj: 0, **dict(zip(cartan, perm))}
                assert component(
                    tuple(("O", labels[j]) for j in range(5))
                ) == base * parity(perm)
            axis = tree.outputs.index(sv)
            subtotal = Fraction(0)
            for rest in permutations(range(1, 6)):
                ids = (*rest[:axis], 0, *rest[axis:])
                lam = tuple(modes[i] for i in ids)
                integral = path_integral(tree, lam, alternating_spokes=cartan)
                subtotal += parity(ids) * Fraction(str(integral))
            values.append(
                {
                    "input_spoke": sj,
                    "output_vertex": sv,
                    "outer_Q0_color": outer_color,
                    "inner_Q0_color": inner_color,
                    "component_sign": int(base),
                    "assignments": 120 * 24,
                    "weighted_Q0_Q4": str(tree.kappa * base * outer_color * subtotal),
                    "weighted_Q4_Q0": str(tree.kappa * base * inner_color * subtotal),
                }
            )
        rows[tree.name] = values
    nonzero = [item for group in rows.values() for item in group]
    assert len(nonzero) == 2
    left = sum(Fraction(row["weighted_Q0_Q4"]) for row in nonzero)
    right = sum(Fraction(row["weighted_Q4_Q0"]) for row in nonzero)
    assert left and right and left + right == 0
    # With the constant ghost placed first, i_T3 Q0 gives [T3,field].
    # Its pullback on inputs is [T1,T3]=-T2. On the T1 output it is [T3,T1]=T2.
    return {
        "momenta": modes,
        "inputs": ["b(T1)", "b(T3)", "d1 b(T3)", "d2 b(T3)", "d3 c(T3)"],
        "six_ghost_colors": [1, 3, 3, 3, 3, 3],
        "constant_ghost_color": 3,
        "basis": "[T1,T2]=T3 cyclically, Kronecker inner product",
        "tested_color_placements": 15 * 5 * 6,
        "rows": rows,
        "weighted_Q0_Q4": str(left),
        "weighted_Q1_Q3": "0",
        "weighted_Q2_Q2": "0",
        "weighted_Q3_Q1": "0",
        "weighted_Q4_Q0": str(right),
        "residual": str(left + right),
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    value = calculate()
    encoded = json.dumps(value, indent=2, sort_keys=True) + "\n"
    target = HERE / "su2_soft.json"
    if args.write:
        target.write_text(encoded)
    elif encoded != target.read_text():
        raise ValueError("The su(2) Ward component differs from the certificate.")
    print("Q0 Q4 =", value["weighted_Q0_Q4"], "Q4 Q0 =", value["weighted_Q4_Q0"])


if __name__ == "__main__":
    main()
