"""Compare the genus-one Hessian residue with an independent implicit D3 displacement."""

from itertools import combinations_with_replacement, permutations, product
import json
from pathlib import Path
import sys

import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "code"))
from quadratic_d3_factorization import exterior_matrices

W = sp.symbols("w1 w2 w3")
ORIGIN = dict.fromkeys(W, 0)


def hessian_cofactors(mixed):
    """Enumerate the full five-coordinate determinant with one normal Hessian."""
    gradient = [[sp.Poly(sp.diff(f, w), *W) for w in W] for f in mixed]
    cofactors = {(i, j): sp.Poly(0, *W) for i in range(3) for j in range(3)}
    for p in permutations(range(5)):
        if p[0] < 2 or p[1] < 2:
            continue
        coefficient = (-1)**sum(x > y for i, x in enumerate(p) for y in p[i+1:])
        term = coefficient*gradient[0][p[0]-2]*gradient[1][p[1]-2]
        for i in range(2, 5):
            if p[i] < 2:
                term *= gradient[p[i]][i-2]
            else:
                normal_slot = (i-2, p[i]-2)
        cofactors[normal_slot] += term
    return {pair: poly.as_dict() for pair, poly in cofactors.items()}


def measured(cofactors, scalar):
    """Separate F Hess(P), P Hess(F), Hess(PF), extracting the unit residue."""
    contacts = [sp.S.Zero]*3
    for m, value in sp.Poly(scalar, *W).terms():
        for (i, j), terms in cofactors.items():
            degree = tuple(int(k == i)+int(k == j)-m[k] for k in range(3))
            coefficient = value*terms.get(degree, 0)
            contacts[0] += coefficient*m[i]*(m[j]-int(i == j))
            contacts[1] += coefficient*(1+int(i == j))
            contacts[2] += coefficient*(m[i]-1)*(m[j]-1-int(i == j))
    # Strip the external flux N, retaining the action's 1/24.
    return (contacts[0]+contacts[1]-contacts[2])/24


def brane_jets(mixed):
    """Solve the two constraints in every nonsingular implicit coordinate chart."""
    derivatives = sp.Matrix([[sp.diff(f, w) for w in W] for f in mixed])
    jacobian = derivatives.subs(ORIGIN)
    hessians = [sp.hessian(f, W).subs(ORIGIN) for f in mixed]
    jets = []
    for k in range(3):
        i, j = (k+1) % 3, (k+2) % 3
        block = jacobian[:, [i, j]]
        density = derivatives[:, [i, j]].det()
        at_origin = density.subs(ORIGIN)
        if not at_origin:
            continue
        first = sp.zeros(3, 1)
        first[k] = 1
        first[i], first[j] = -block.inv()*jacobian[:, k]
        second = sp.zeros(3, 1)
        second[i], second[j] = -block.inv()*sp.Matrix([(first.T*h*first)[0] for h in hessians])
        change = sum(first[l]*sp.diff(density, w).subs(ORIGIN) for l, w in enumerate(W))
        jets.append((at_origin*first, at_origin**2*second+at_origin*change*first))
    if not jets or any(jet != jets[0] for jet in jets):
        raise ArithmeticError("The regular curve has no consistent volume-parametrized jet.")
    return jets


def scalar_jet(scalar, jet):
    first, second = jet
    gradient = sp.Matrix([sp.diff(scalar, w).subs(ORIGIN) for w in W])
    hessian = sp.hessian(scalar, W).subs(ORIGIN)
    return (first.T*hessian*first)[0] + gradient.dot(second)


def explicit_factorization():
    x, y, t = W
    z1, z2, s = sp.symbols("z1 z2 s")
    generators, contractions = exterior_matrices()
    displacement = (s**2/2, 0, s)
    quotients = (z1, z2, -z1*(t+s)/2)
    D = sp.zeros(8)
    for v, w, h, wedge, contraction in zip(displacement, W, quotients, generators, contractions):
        D += (w-v)*contraction+h*wedge
    B = z1*(x-t**2/2)+z2*y
    if (D*D-B*sp.eye(8)).applyfunc(sp.expand) != sp.zeros(8):
        raise ArithmeticError("The moving D3 differential fails to square to B.")
    for i in range(3):
        residual = D*generators[i]+generators[i]*D-(W[i]-displacement[i])*sp.eye(8)
        if residual.applyfunc(sp.expand) != sp.zeros(8):
            raise ArithmeticError("Scalar multiplication disagrees with displacement.")
    if D.subs(dict(zip(W, displacement))).subs({z1: 0, z2: 0}) != sp.zeros(8):
        raise ArithmeticError("The moving-point test for the identity failed.")


def direct_laurent(mixed, scalar):
    """Extract both action coefficients before specializing the tangent positions."""
    z1, z2, normal, flux = sp.symbols("z1 z2 normal flux")
    coordinates = (z1, z2, *W)
    B = z1*mixed[0]+z2*mixed[1]
    F = 1/sp.prod(W)
    field = B + normal*scalar + flux*F
    fused = B + flux*scalar*F
    def at_tangent_origin(field):
        return sp.hessian(field, coordinates).subs({z1: 0, z2: 0})
    # Leibniz expansion over the actual input Hessians, keeping both flux cuts.
    def determinant(matrix):
        return sp.Add(*(sp.prod(matrix[i, j] for i, j in enumerate(p)) *
                        (-1)**sum(x > y for i, x in enumerate(p) for y in p[i+1:])
                        for p in permutations(range(5))))
    high = (field.subs({z1: 0, z2: 0}) * determinant(at_tangent_origin(field))).expand()
    low = determinant(at_tangent_origin(fused)).expand()
    difference = (high.coeff(normal, 1).coeff(flux, 1) - low.coeff(flux, 1)).expand()
    for w in W:
        difference = difference.coeff(w, -1)
    return difference/24


def main():
    x, y, t = W
    curved = (x-t**2/2, y)
    geometries = [(x, y), curved, (x-t**2/2, y-x*t/3),
                  (x+y+2*t+x*t/3, 2*x-y+t+y*t/2),
                  (2*x+t+3*y**2, x-2*y+4*t+x*y),
                  (y-t**2/2, t-x**2/2)]
    # A determinant-one change of the two equations must preserve the calibrated curve.
    geometries.append((geometries[3][0]+geometries[3][1]**2, geometries[3][1]))
    fields = [sp.prod(word, start=sp.S.One) for degree in range(4)
              for word in combinations_with_replacement(W, degree)]
    comparisons = charts = ideal_tests = 0
    covariant = []
    for mixed in geometries:
        cofactors = hessian_cofactors(mixed)
        jets = brane_jets(mixed)
        charts += len(jets)
        values = []
        for scalar in fields:
            contact = measured(cofactors, scalar)
            if any(12*contact != scalar_jet(scalar, jet) for jet in jets):
                raise ArithmeticError(f"Independent brane chart differs for {mixed}, {scalar}.")
            values.append(contact)
            comparisons += 1
        for relation, multiplier in product(mixed, (1, x, y, t)):
            if measured(cofactors, relation*multiplier) != 0:
                raise ArithmeticError("Scalar action failed to descend to the critical curve.")
            ideal_tests += 1
        covariant.append(values)
    if covariant[3] != covariant[-1]:
        raise ArithmeticError("A volume-preserving change of the two constraints changed the measurement.")
    direct = []
    for mixed, scalar in ((curved, x), (curved, t**2/2), (curved, x-t**2/2),
                          (geometries[2], y), (geometries[3], x+y**2+t),
                          (geometries[4], 1+x*t), (geometries[5], y)):
        value = direct_laurent(mixed, scalar)
        if value != measured(hessian_cofactors(mixed), scalar):
            raise ArithmeticError("Full action determinants disagree with the Laurent extraction.")
        direct.append(dict(mixed=list(map(str, mixed)), scalar=str(scalar), per_unit_flux=str(value)))
    explicit_factorization()
    report = dict(geometries=len(geometries), implicit_charts=charts, monomials_per_geometry=len(fields),
                  bulk_brane_comparisons=comparisons, ideal_tests=ideal_tests,
                  matrix_factorization_dimension=8, direct_action_checks=direct)
    serialized = json.dumps(report, indent=2)+"\n"
    target = HERE / "checks.json"
    if sys.argv[1:] == ["--write"]:
        target.write_text(serialized)
    elif sys.argv[1:] or target.read_text() != serialized:
        raise ArithmeticError("Published checks differ.")
    print(f"{comparisons} source coefficients, {charts} implicit charts, {ideal_tests} ideal checks, "
          f"{len(direct)} full action determinants, 8-dimensional brane factorization")


if __name__ == "__main__":
    main()
