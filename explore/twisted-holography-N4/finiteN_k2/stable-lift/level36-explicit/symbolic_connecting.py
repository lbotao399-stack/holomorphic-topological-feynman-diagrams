"""Symbolic flavour dependence of the original four-antifield connecting maps."""
import json
import sympy as s
from fourth_column import setup, dx, dy, encode

k = s.Symbol('k')


def rectangle():
    setup(8, k)
    top = s.Matrix([1])
    middle = s.Matrix([-(k+2)/2])
    bottom = s.Matrix([(k+2)**2/4, (k+1)*(k+2)/2])
    assert (dy(4, 4)*top).is_zero_matrix
    assert (dx(4, 4)*top + dy(4, 3)*middle).expand().is_zero_matrix
    assert (dx(4, 3)*middle + dy(4, 2)*bottom).expand().is_zero_matrix
    cubic = (dx(4, 2)*bottom).applyfunc(s.factor)
    assert (dy(3, 2)*cubic).expand().is_zero_matrix
    assert dy(4, 1) == s.Matrix([-1, -2, 0])
    assert s.expand(cubic[1]-2*cubic[0]) == 0
    assert s.expand(cubic[2]+3*k*(k+1)*(k+2)/2) == 0
    return dict(middle=encode(middle), bottom=encode(bottom), image=encode(cubic),
                quotient_coefficient=str(cubic[2]))


def hook(left, right, rows, expected):
    setup(6, k, left, right)
    cycle, = dy(4, 2).nullspace()
    image = dx(4, 2)*cycle
    assert (dy(3, 2)*image).expand().is_zero_matrix
    boundary = dy(4, 1)
    minor = s.factor(boundary.row_join(image)[list(rows), :].det())
    assert s.expand(minor - expected) == 0
    return dict(column_exterior_power=left, row_exterior_power=right,
                image=encode(image), boundary=encode(boundary),
                rows=rows, signed_minor=str(minor))


if __name__ == '__main__':
    cubic = rectangle()
    linear = [hook(2, 5, (0, 1), 6*(k-3)), hook(5, 2, (0, 1), 6*(k+5)),
              hook(3, 4, (0, 3), -6), hook(4, 3, (0, 3), -6)]
    print(json.dumps(dict(cubic=cubic, linear=linear), indent=2))
