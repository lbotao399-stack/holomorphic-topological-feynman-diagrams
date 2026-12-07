"""Fundamental sl(N) fusion in the trace pairing and checks on original ordered colors."""

from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations, product
from math import comb


def parity(order):
    return (-1)**sum(i > j for i, j in combinations(order, 2))


def determinant_column(n, u, step, inputs, state):
    """Bare alternating output; integer blocks have their denominators cleared."""
    result = [0]*n
    for output in permutations(range(n)):
        column = [0]*n
        column[state] = parity(output)
        for j in reversed(range(n)):
            i, k = inputs[j], output[j]
            swap_entry = column[k]
            if i == k:
                column = [(u+step*j)*v for v in column]
            else:
                column = [0]*n
            column[i] += swap_entry
            if not any(column):
                break
        for i, value in enumerate(column):
            result[i] += value
    return result


def check_fusion():
    cases = 0
    for n in range(2, 6):
        inputs = (tuple(product(range(n), repeat=n)) if n <= 4
                  else (tuple(range(n)), tuple(reversed(range(n))), (0, 0, 2, 3, 4)))
        # Cleared matrices are degree at most n; n+1 distinct values certify
        # the full spectral polynomial on every input in the selected set.
        for u in range(1, n+2):
            bare = u+n
            for j in range(n-1):
                bare *= u+j
            for word in inputs:
                signed = parity(word)*bare if len(set(word)) == n else 0
                for state in range(n):
                    column = determinant_column(n, u, 1, word, state)
                    if column != [signed*int(i == state) for i in range(n)]:
                        raise ArithmeticError((n, u, word, state, column))
                    cases += 1
    # A spacing of two with unit permutation residue already fails at rank two.
    if determinant_column(2, 3, 2, (0, 1), 0)[0] == determinant_column(2, 3, 2, (0, 1), 1)[1]:
        raise ArithmeticError("The unequal diagonal elements were missed.")
    print(f"Alternating determinant: {cases} integer matrix columns, ranks 2 through 5; spacing fixed.")


def times(a, b):
    return [sum(a[j]*b[k-j] for j in range(k+1)) for k in range(len(a))]


def shift(series, j):
    """Compose a series in x with x/(1+j*x)."""
    return [series[0]] + [
        sum(series[m]*comb(k-1, m-1)*(-j)**(k-m) for m in range(1, k+1))
        for k in range(1, len(series))]


def scalar(n, order):
    logs = [F(0)]
    for k in range(1, order+1):
        rhs = F((-1)**(k+1)*((n-1)**k-n**k), k)
        lower = sum(logs[m]*comb(k-1, m-1)*sum((-j)**(k-m) for j in range(n))
                    for m in range(1, k))
        logs.append((rhs-lower)/n)
    coeff = [F(1)]
    for k in range(1, order+1):
        coeff.append(sum(j*logs[j]*coeff[k-j] for j in range(1, k+1))/k)
    return logs, coeff


def check_series():
    order = 14
    for n in range(2, 10):
        logs, coeff = scalar(n, order)
        if logs[1:4] != [-F(1, n), F(1, 2), -F(n*n+1, 6*n)]:
            raise ArithmeticError("Cubic log scalar")
        unit = [F(1)]+[F(0)]*order
        determinant = unit
        for j in range(n):
            determinant = times(determinant, shift(coeff, j))
        denominator = unit.copy()
        denominator[1] = n
        numerator = unit.copy()
        numerator[1] = n-1
        if times(determinant, denominator) != numerator:
            raise ArithmeticError("Scalar fusion product")
        norm = times(coeff, [c*(-1)**j for j, c in enumerate(coeff)])
        if times(norm, [1, 0, -1]+[0]*(order-2)) != unit:
            raise ArithmeticError("Unitarity")
        for fraction_of_pi in (F(0), F(1, 7), F(1, 3), F(1, 2), F(4, 5), F(1)):
            alpha = n*fraction_of_pi/2
            trace = 0
            for sign in (-1, 1):
                channel = shift(times(coeff, [1, sign]+[0]*(order-1)), -alpha)
                c = sign-F(1, n)
                direct = alpha**2*c+alpha*c*c+c**3/6+F(sign, 3)-F(n*n+1, 6*n)
                if channel[1:4] != [c, c*c/2+alpha*c, direct]:
                    raise ArithmeticError("Framed cubic channel")
                trace += (n*(n+sign)//2)*channel[3]
            integral = -F(n*n-1, 3*n)+n*(n*n-1)*(fraction_of_pi/2-F(1, 6))
            if trace != integral:
                raise ArithmeticError("Comparison with both integrated diagrams")
    print(f"Scalar determinant and unitarity through order {order} at ranks 2 through 9; 96 framed cubic channels passed.")


def matrix_unit_word(units):
    if any(j != k for (_, j), (k, _) in zip(units, units[1:])):
        return None
    return units[0][0], units[-1][1]


@lru_cache(maxsize=None)
def gl_channels(n, relative):
    """Compute diagonal and exchanged outputs of a tensor-column on |0,1>."""
    if not relative:
        return 1, 0
    diagonal = exchange = 0
    # Only paths of adjacent matrix units contribute on the first line.
    for indices in product(range(n), repeat=len(relative)):
        path = indices + (0,)
        duals = [(j, i) for i, j in zip(path, path[1:])]
        second = matrix_unit_word(tuple(duals[j] for j in relative))
        if second == (1, 1) and path[0] == 0:
            diagonal += 1
        if second == (0, 1) and path[0] == 1:
            exchange += 1
    return diagonal, exchange


def sl_channels(n, relative):
    """Remove the singlet in each independent trace-dual propagator."""
    order = len(relative)
    diagonal = exchange = F(0)
    for size in range(order+1):
        for keep in combinations(range(order), size):
            restricted = tuple(keep.index(i) for i in relative if i in keep)
            a, b = gl_channels(n, restricted)
            weight = (-F(1, n))**(order-size)
            diagonal += weight*a
            exchange += weight*b
    return diagonal, exchange


def check_ordered_colors():
    for n in range(2, 7):
        for order in range(1, 7):
            same = sl_channels(n, tuple(range(order)))
            reverse = sl_channels(n, tuple(reversed(range(order))))
            pos, neg = (1-F(1, n))**order, (-1-F(1, n))**order
            center = (-F(1, n))**order
            if same != ((pos+neg)/2, (pos-neg)/2):
                raise ArithmeticError("Equal-order color")
            if reverse != (center, ((n-F(1, n))**order-center)/n):
                raise ArithmeticError("Opposite-order color")
        for perm in permutations(range(3)):
            a, b = sl_channels(n, perm)
            even = -F(2*(n*n-1), n)
            expected = even + (n*(n*n-1) if parity(perm) == -1 else 0)
            if n*n*a+n*b != expected:
                raise ArithmeticError("Traced ordered cubic color")
        # tr([Eij,Ekl][Eji,Elk]); the scalar generator commutes, so the
        # completed gl basis contracts exactly the two sl bracket tensors.
        trace_brackets = 0
        for i, j, k, l in product(range(n), repeat=4):
            first = ((i, j), (k, l))
            second = ((j, i), (l, k))
            for left, lsign in ((first, 1), (first[::-1], -1)):
                for right, rsign in ((second, 1), (second[::-1], -1)):
                    value = matrix_unit_word(left+right)
                    if value and value[0] == value[1]:
                        trace_brackets += lsign*rsign
        if trace_brackets != -2*n*(n*n-1):
            raise ArithmeticError("Bulk trace color")
    print("Original matrix-unit colors: all cubic chambers and both bracket traces at ranks 2 through 6; both endpoint ladders through order six.")


if __name__ == "__main__":
    check_fusion()
    check_series()
    check_ordered_colors()
