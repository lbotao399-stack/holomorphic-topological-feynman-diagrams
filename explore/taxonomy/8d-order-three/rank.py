"""Build or replay the rational rank certificate for the twelve eight-dimensional weights."""

from argparse import ArgumentParser
from fractions import Fraction
from math import gcd, lcm
from pathlib import Path
from random import Random
import json

from sympy import Matrix

from compositions import functional, system_row
from cycle import kappa, trees

BASIS_ROWS = (
    "213120230", "102213302", "001223130", "232130021",
    "030120132", "213100123", "022133110", "213322001",
    "010123023", "102122303", "100221323", "010332120",
)


def certificate():
    n, pattern = 3, "ddssdssdsssss"
    records, integer_rows, rhs = [], [], []
    for directions in BASIS_ROWS:
        momenta = [tuple(int(i == int(c)) for i in range(4)) for c in directions]
        values, counts = functional(n, pattern, 8, momenta)
        row, target, residual = system_row(n, values)
        assert len(values) == 30 and not residual
        den = lcm(*(v.denominator for v in row + [target]))
        integers = [int(den * v) for v in row]
        scale = Fraction(den, gcd(*integers))
        integer_rows.append([int(scale * v) for v in row])
        rhs.append(scale * target)
        records.append(dict(directions=directions, compositions={k: str(v) for k, v in values.items()},
                            row_scale=str(scale), scaled_rhs=str(rhs[-1]), residual=str(residual)))
    matrix = Matrix(integer_rows)
    determinant = matrix.det()
    assert determinant
    solution = list(matrix.inv() * Matrix(rhs))
    assert solution == [kappa(g) for g in trees(3)]
    extra = []
    rng = Random(13)
    for order, pattern, gamma in [(1, "ddsssss", 2), (2, "dssdssdsss", 1),
                                   (3, "ddddsssssssss", 7), (3, "dsdsssdsssdss", 0)]:
        p = [tuple(rng.randrange(-3, 4) for i in range(4)) for j in range(2*order + 3)]
        values, _ = functional(order, pattern, gamma, p)
        _, _, residual = system_row(order, values)
        assert not residual and any(values.values())
        extra.append(dict(order=order, pattern=pattern, gamma=gamma, momenta=p,
                          compositions={k: str(v) for k, v in values.items()}, residual=str(residual)))
    return dict(pattern="ddssdssdsssss", gamma=8, columns=[g.name for g in trees(3)],
                cycle_dimension=13, histories=counts, rows=records, scaled_matrix=integer_rows,
                determinant=str(determinant), rank=matrix.rank(), augmented_rank=matrix.row_join(Matrix(rhs)).rank(),
                weights=[str(s) for s in solution], other_functionals=extra)


def replay(name, data, write):
    target = Path(__file__).with_name(name)
    value = json.dumps(data, indent=2, sort_keys=True) + "\n"
    if write:
        target.write_text(value)
    elif target.read_text() != value:
        raise ValueError(f"The exact replay differs from {name}.")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = certificate()
    replay("rank.json", data, args.write)
    print("rank", data["rank"], "augmented rank", data["augmented_rank"], "minor", data["determinant"])
