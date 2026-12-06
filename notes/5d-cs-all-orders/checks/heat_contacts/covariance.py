"""Finite-cutoff exterior tensors and simultaneous contractions on all four external legs."""

from collections import defaultdict
from functools import cache
from itertools import product
from math import prod
from sympy.polys.domains import ZZ_I

from wick import GRAPHS

# The entries are tau, bar z_1, bar z_2. The test starts on the real slice z=bar z.
POINTS = [(0, 0, 0), (1, 2, 3), (2, -1, 4), (-2, 5, 1), (3, 4, -3), (-1, -2, -2)]
# On the real contour the holomorphic factors are the conjugates of these
# antiholomorphic factors. Both rotations have unit modulus before dilation.
RADIUS = 5
SCALES = (RADIUS, ZZ_I(3, -4), ZZ_I(0, -5))
HOLOMORPHIC = (ZZ_I(3, 4), ZZ_I(0, 5))


@cache
def wedge_sign(left, right):
    if left & right:
        return 0
    parity = 0
    while left:
        bit = left & -left
        parity += (right & (bit - 1)).bit_count()
        left ^= bit
    return (-1) ** (parity % 2)


def wedge(left, right):
    result = defaultdict(int)
    for i, x in left.items():
        for j, y in right.items():
            sign = wedge_sign(i, j)
            if sign:
                result[i | j] += sign * x * y
    return {k: v for k, v in result.items() if v}


def form_at(edges, mark, scales):
    form = {0: 1}
    for e, (tail, head) in enumerate(edges):
        differences = [
            {1 << (3 * tail + i): s, 1 << (3 * head + i): -s}
            for i, s in enumerate(scales)
        ]
        if e == mark:
            edge_form = wedge(wedge(differences[0], differences[1]), differences[2])
        else:
            coeffs = [
                scales[i] * (POINTS[tail][i] - POINTS[head][i]) * (1 if i == 0 else 2)
                for i in range(3)
            ]
            edge_form = defaultdict(int)
            for i, value in enumerate(coeffs):
                j, k = [other for other in range(3) if other != i]
                for mon, c in wedge(differences[j], differences[k]).items():
                    edge_form[mon] += (-1) ** i * value * c
        form = wedge(form, edge_form)
    return form


def external_value(form, masks, external, full):
    word, sign = 0, 1
    for mask, vertex in zip(masks, external):
        shifted = mask << (3 * vertex)
        sign *= wedge_sign(word, shifted)
        if not sign:
            return 0
        word |= shifted
    complement = full ^ word
    return sign * wedge_sign(complement, word) * form.get(complement, 0)


def test_ward(form, vertices, external, external_degree):
    full = (1 << (3 * vertices)) - 1
    tensor = {
        masks: external_value(form, masks, external, full)
        for masks in product(range(8), repeat=4)
        if sum(m.bit_count() for m in masks) == external_degree
    }
    tested, active = 0, 0
    for masks in product(range(8), repeat=4):
        if sum(m.bit_count() for m in masks) != external_degree + 1:
            continue
        for i in range(3):
            total, termwise, parity = 0, False, 0
            for j, mask in enumerate(masks):
                if mask & (1 << i):
                    reduced = masks[:j] + (mask ^ (1 << i),) + masks[j + 1 :]
                    position = parity + (mask & ((1 << i) - 1)).bit_count()
                    term = (-1) ** position * tensor[reduced]
                    total += term
                    termwise |= bool(term)
                parity += mask.bit_count()
            tested += 1
            active += termwise
            if total:
                raise ArithmeticError("The simultaneous external contraction survives.")
    if not active:
        raise ArithmeticError("No cancellation involving a nonzero summand was tested.")
    return {
        "tensor_entries": len(tensor),
        "nonzero_entries": sum(bool(v) for v in tensor.values()),
        "ward_components": tested,
        "with_nonzero_summands": active,
    }


def check_radial():
    import sympy as s

    a, t = s.symbols("a t", positive=True)
    x = a / t
    lower = 3 * s.sqrt(s.pi) * s.erf(s.sqrt(x)) / 4 - s.sqrt(x) * (
        x + s.Rational(3, 2)
    ) * s.exp(-x)
    primitive = -lower / a ** s.Rational(5, 2)
    if s.simplify(s.diff(primitive, t) - s.exp(-a / t) / t ** s.Rational(7, 2)) != 0:
        raise ArithmeticError("Wrong finite-cutoff time primitive.")
    if (
        s.simplify(
            primitive.subs({a: RADIUS**2 * a, t: RADIUS**2 * t}, simultaneous=True)
            - primitive / RADIUS**5
        )
        != 0
    ):
        raise ArithmeticError("The finite-cutoff endpoints scale incorrectly.")
    return True


def audit(name):
    edges, external = GRAPHS[name]
    vertices = 1 + max(map(max, edges))
    output = []
    for mark in [None, *range(len(edges))]:
        form = form_at(edges, mark, (1, 1, 1))
        pulled_back = form_at(edges, mark, SCALES)
        factor = prod(SCALES) ** len(edges)
        if not form or pulled_back != {m: factor * v for m, v in form.items()}:
            raise ArithmeticError("The finite-cutoff graph lost its character.")
        # For P the time integral scales by r^-5. The identical power comes
        # from the normalized heat edge K. Omega at each vertex gives r^2 det(u).
        volume = prod(HOLOMORPHIC)
        if any(
            z * bar != ZZ_I(RADIUS**2, 0) for z, bar in zip(HOLOMORPHIC, SCALES[1:])
        ):
            raise ArithmeticError("Dilation must preserve the rescaled real Gaussian.")
        # Each integrated P or marked K contributes 1/volume. Cross-multiply
        # to perform the entire comparison in the Gaussian integers.
        if factor * volume ** len(edges) != ZZ_I(RADIUS ** (5 * len(edges)), 0):
            raise ArithmeticError(
                "The regulated graph has the wrong dilation or rotation character."
            )
        diagonal_coefficients = set()
        if mark is not None:
            for masks in product(range(8), repeat=4):
                if sum(m.bit_count() for m in masks) != 3:
                    continue
                used, sign = 0, 1
                for mask in masks:
                    sign *= wedge_sign(used, mask)
                    used |= mask
                value = external_value(form, masks, external, (1 << (3 * vertices)) - 1)
                if sign:
                    diagonal_coefficients.add(sign * value)
                elif value:
                    raise ArithmeticError(
                        "An external component outside the full wedge survived."
                    )
            if len(diagonal_coefficients) != 1 or 0 in diagonal_coefficients:
                raise ArithmeticError(
                    "The marked tensor is not a nonzero multiple of the diagonal wedge."
                )
        checked = test_ward(form, vertices, external, 4 if mark is None else 3)
        output.append(
            {
                "mark": mark,
                "exterior_monomials": len(form),
                "volume_character_exponent": vertices - len(edges),
                "diagonal_wedge_coefficient": next(iter(diagonal_coefficients), None),
                **checked,
            }
        )
    return output


if __name__ == "__main__":
    print("finite-cutoff primitive:", check_radial())
    for label in GRAPHS:
        print(label, audit(label), flush=True)
