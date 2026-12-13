"""Exact straight-crossing coefficients and inversion checks at symbolic rank."""
from math import comb
import json
from pathlib import Path

from sympy import Integer, Rational, cancel, expand, factor, summation, symbols

N, j, x = symbols("N j x")
BASE = Path(__file__).resolve().parent


def scalar(order):
    """The determinant equation in logarithms, then formal exponentiation."""
    powers = [N]+[summation(j**k, (j, 0, N-1)) for k in range(1, order)]
    log, value = [Integer(0)], [Integer(1)]
    for n in range(1, order+1):
        rhs = Rational((-1)**(n+1), n)*((N-1)**n-N**n)
        lower = sum((-1)**(n-k)*comb(n-1, k-1)*log[k]*powers[n-k] for k in range(1, n))
        log.append(cancel((rhs-lower)/N))
        value.append(expand(cancel(sum(k*log[k]*value[n-k] for k in range(1, n+1))/n)))
    return log, value


def displace(row, step):
    """Substitute u = z + step*hbar, returning coefficients in hbar/z."""
    return [row[0]] + [
        expand(sum(comb(n-1, k-1)*(-step)**(n-k)*row[k] for k in range(1, n+1)))
        for n in range(1, len(row))
    ]


def check_return(matrix, transpose):
    # In the partially transposed algebra Q^2=N*Q. In the original P^2=I.
    # The reversed traversal has argument -z-N*hbar in the former case.
    right = [displace([(-1)**k*v for k, v in enumerate(a)], N if transpose else 0)
             for a in matrix]
    for n in range(len(matrix[0])):
        ident = exchange = 0
        for k in range(n+1):
            a, b = (r[k] for r in matrix)
            c, d = (r[n-k] for r in right)
            ident += a*c + (0 if transpose else b*d)
            exchange += a*d+b*c+(N*b*d if transpose else 0)
        assert expand(ident-int(n==0)) == expand(exchange) == 0


def report(order=12):
    log, a = scalar(order)
    matrix = [a, [Integer(0)]+a[:-1]]
    for transposed in (False, True):
        check_return(matrix, transposed)
    fixed = json.loads((BASE.parent/'fourth/variation/variation.json').read_text())
    from sympy import sympify
    def check_pair(pair, stored):
        assert all(expand(v-sympify(s, locals={'N':N, 'x':x}))==0
                   for v, s in zip(pair, stored, strict=True))
    for k, row in enumerate(fixed['framed_P_I']):
        check_pair([m[k] for m in reversed(matrix)], row)
    frames = [displace(m[:7], -N*x/2) for m in reversed(matrix)]
    check_pair([v[4] for v in frames], fixed['quantum_P_I'])
    right = json.loads((BASE.parent/'fourth/k4/identity.json').read_text())['perpendicular']
    check_pair([v[4].subs(x,Rational(1,2)) for v in frames], [right['P'],right['I']])
    for n in range(2,7):
        for v in frames:
            assert expand(v[n].diff(x)-(n-1)*N*v[n-1]/2)==0
    return dict(order=order, ranks='N >= 2', return_coefficients_checked=4*(order+1),
                log_scalar=[str(factor(v)) for v in log],
                scalar=[str(factor(v)) for v in a],
                transverse_P_I={str(n):[str(v[n]) for v in frames] for n in (5,6)},
                perpendicular_P_I={str(n):[str(factor(v[n].subs(x,Rational(1,2))))
                                   for v in frames] for n in (5,6)})


if __name__=='__main__':
    print(json.dumps(report(), indent=2))
