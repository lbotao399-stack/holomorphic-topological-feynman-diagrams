"""Two integer relations on the four columns, and their reductions at seven."""
from fractions import Fraction
from math import gcd, lcm
from pathlib import Path
import json

from flint import fmpq, fmpq_mat


def relations(matrix):
    left = matrix[:4]
    a = fmpq_mat(left).inv()
    result = []
    for i in (4,5):
        row = [-Fraction(str(x)) for x in (fmpq_mat([matrix[i]])*a).tolist()[0]]
        row += [Fraction(i==4),Fraction(i==5)]
        scale = lcm(*(x.denominator for x in row))
        integers = [int(x*scale) for x in row]
        g = gcd(*integers)
        result.append([v//g for v in integers])
    if fmpq_mat(result)*fmpq_mat(matrix) != fmpq_mat(2,4):
        raise ArithmeticError("Incorrect relation")
    return result


def polynomial(initial, step, count):
    coefficients = [1]
    for i in range(count):
        root = initial + step*i
        coefficients = [(a-root*b)%7 for a,b in zip([0]+coefficients,coefficients+[0])]
    return coefficients


def check():
    path = Path(__file__).with_name("polynomial.json")
    data = json.loads(path.read_text())
    matrix = [[fmpq(v) for v in row] for row in data["powers_0_through_5"]]
    vectors = relations(matrix)
    reduced = [[x%7 for x in row] for row in vectors]
    def tests(polynomial):
        return [sum(x*y for x,y in zip(row,polynomial))%7 for row in reduced]
    def det(u,v):
        return (u[0]*v[1] - u[1]*v[0]) % 7
    constant_minor = det(tests([1]), tests([0,1]))
    five = [[tests(polynomial(a,h,5)) for h in range(7)] for a in range(7)]
    four = []
    for a in range(7):
        coeff = polynomial(a,1,4)
        four.append(det(tests(coeff),tests([0]+coeff)))
    if not (constant_minor and all(four) and all(any(v) for row in five for v in row)):
        raise ArithmeticError("A residue obstruction failed")
    return dict(integral_relations=vectors, residues=reduced, constant_minor=constant_minor,
                four_unit_spaced=four, five_initial_by_step=five)


if __name__ == "__main__":
    print(json.dumps(check(),indent=2))
