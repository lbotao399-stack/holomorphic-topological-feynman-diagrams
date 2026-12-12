"""Exact source and input-jet antisymmetrization inside the path integral.

The local density/current transfer is the original rational alternating-path
chart. Both finite antisymmetric sums are performed completely; no momentum
subspace or selected summand is substituted for either sum.
"""

from functools import cache
from fractions import Fraction
from math import prod
from pathlib import Path
import sys
import time

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import path_integral as PI
from path_integral import ONE, CTX, X, W, U, V, Y, substitute, monomial, in_current, integrate_box


def parity(order):
    return (-1) ** sum(a>b for i,a in enumerate(order) for b in order[i+1:])


def antisymmetric_integral(tree, sources, special_spoke, special_output, jet_columns):
    """Sum sign(permutation) I, including the full input-jet determinant.

    ``sources[0]`` labels the unique non-Cartan output; all other source
    vectors label distinct ghost test functionals. The special input has
    no jet. All other original input spokes carry the complete determinant
    of the specified jet monomials, in original path order.
    """
    start = time.monotonic()
    order, spoke_order, sign = PI.path_order(tree)
    n = tree.order
    assert len(sources) == n+2 and len(jet_columns) == n
    fixed_position = order.index(tree.outputs.index(special_output))
    special_position = spoke_order[special_spoke]
    assert (fixed_position,special_position) in ((0,n),(n+1,0))
    source_polys = [tuple(CTX.constant(PI.fmpq(Fraction(c).numerator,Fraction(c).denominator))
                          for c in source) for source in sources]
    alternating = frozenset(j for j in range(n+1) if j != special_position)

    def source_choices(position, remaining):
        return (0,) if position == fixed_position else tuple(i for i in remaining if i)

    def factors(position, remaining, current):
        if position not in alternating:
            yield ONE, remaining
            return
        for k,column in enumerate(remaining):
            entry = prod((current[a] for a in jet_columns[column]), start=ONE)
            yield (-1)**k * entry, remaining[:k]+remaining[k+1:]

    @cache
    def moment(j, powers, columns, remaining):
        if j == n:
            assert len(remaining) == 1 and not columns
            chosen = remaining[0]
            assert chosen in source_choices(n+1,remaining)
            return monomial(tuple(-a-b for a,b in zip(X,source_polys[chosen])),powers)
        result = CTX.constant(0)
        for chosen in source_choices(j+1,remaining):
            source_sign = (-1)**remaining.index(chosen)
            after = tuple(i for i in remaining if i != chosen)
            b = source_polys[chosen]
            advanced = tuple(U*a+V*c for a,c in zip(X,b))
            incoming = tuple(W*y+h-a-c for y,h,a,c in zip(Y,advanced,X,b))
            local = -((1-W)**2)*PI.determinant(X,b,Y)*monomial(incoming,powers)
            for entry,rest in factors(j+1,columns,tuple(-(1-W)*y for y in Y)):
                for degree,coefficient in in_current(local*entry):
                    result += source_sign * coefficient * transferred(j,degree,rest,after,chosen)
        return integrate_box(result)

    @cache
    def transferred(j,degree,columns,remaining,chosen):
        advanced = tuple(U*a+V*c for a,c in zip(X,source_polys[chosen]))
        return substitute(moment(j+1,degree,columns,remaining),0,advanced)

    result = CTX.constant(0)
    all_modes = tuple(range(n+2))
    columns = tuple(range(n))
    for chosen in source_choices(0,all_modes):
        source_sign = (-1)**all_modes.index(chosen)
        after = tuple(i for i in all_modes if i != chosen)
        local = CTX.constant(0)
        for entry,rest in factors(0,columns,tuple(-y for y in Y)):
            for degree,coefficient in in_current(entry):
                local += coefficient * moment(0,degree,rest,after)
        result += source_sign * substitute(local,0,source_polys[chosen])
    result *= sign * parity(order)
    assert all(not any(power) for power,coefficient in result.terms())
    info = {"conditional_moments":moment.cache_info().currsize,
            "transfers":transferred.cache_info().currsize,
            "source_permutations":__import__('math').factorial(n+1),
            "input_permutations":__import__('math').factorial(n),
            "seconds":time.monotonic()-start}
    value = Fraction(str(result))
    moment.cache_clear()
    transferred.cache_clear()
    return value,info
