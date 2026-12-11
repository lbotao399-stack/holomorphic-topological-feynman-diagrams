"""Complete original alternating path with the local w integral first.

The conditional suffix polynomial is independent of the local conductance
fraction w.  Integrating that variable before polynomial multiplication is
therefore an exact Fubini rearrangement of the same finite polynomial sum.
No source permutation, jet permutation or original current is removed.
"""

from functools import cache
from fractions import Fraction
from math import factorial, prod
from pathlib import Path
import sys
import time

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import path_integral as PI
from path_integral import ONE, CTX, X, W, U, V, Y, substitute, monomial, in_current
from path_sum import parity


def integrate_uv(poly):
    # The local w integration has already been performed, with limits 0,1.
    assert all(power[6] == 0 for power, value in poly.terms())
    first = substitute(poly.integral(7), 7, [V])
    return first.integral(8).subs({8: 1})


def antisymmetric_integral(tree, sources, special_spoke, special_output, jet_columns):
    start = time.monotonic()
    order, spoke_order, sign = PI.path_order(tree)
    n = tree.order
    assert len(sources) == n + 2 and len(jet_columns) == n
    fixed_position = order.index(tree.outputs.index(special_output))
    special_position = spoke_order[special_spoke]
    assert (fixed_position, special_position) in ((0, n), (n + 1, 0))
    source_polys = [tuple(CTX.constant(PI.fmpq(Fraction(c).numerator,
                                              Fraction(c).denominator))
                          for c in source) for source in sources]
    alternating = frozenset(j for j in range(n + 1) if j != special_position)

    def source_choices(position, remaining):
        return (0,) if position == fixed_position else tuple(i for i in remaining if i)

    @cache
    def local_terms(chosen, powers, column):
        b = source_polys[chosen]
        advanced = tuple(U * a + V * c for a, c in zip(X, b))
        incoming = tuple(W * y + h - a - c for y, h, a, c in zip(Y, advanced, X, b))
        local = -((1 - W) ** 2) * PI.determinant(X, b, Y) * monomial(incoming, powers)
        if column is not None:
            local *= prod((-(1 - W) * Y[a] for a in jet_columns[column]), start=ONE)
        return tuple((degree, coefficient.integral(6).subs({6: 1}))
                     for degree, coefficient in in_current(local))

    @cache
    def moment(j, powers, columns, remaining):
        if j == n:
            assert len(remaining) == 1 and not columns
            chosen = remaining[0]
            assert chosen in source_choices(n + 1, remaining)
            return monomial(tuple(-a - b for a, b in zip(X, source_polys[chosen])), powers)
        result = CTX.constant(0)
        for chosen in source_choices(j + 1, remaining):
            source_sign = (-1) ** remaining.index(chosen)
            after = tuple(i for i in remaining if i != chosen)
            choices = ((1, None, columns),) if j + 1 not in alternating else tuple(
                ((-1) ** k, column, columns[:k] + columns[k + 1:])
                for k, column in enumerate(columns))
            for jet_sign, column, rest in choices:
                for degree, coefficient in local_terms(chosen, powers, column):
                    result += source_sign * jet_sign * coefficient * transferred(
                        j, degree, rest, after, chosen)
        return integrate_uv(result)

    @cache
    def transferred(j, degree, columns, remaining, chosen):
        advanced = tuple(U * a + V * c for a, c in zip(X, source_polys[chosen]))
        return substitute(moment(j + 1, degree, columns, remaining), 0, advanced)

    result = CTX.constant(0)
    all_modes = tuple(range(n + 2))
    columns = tuple(range(n))
    for chosen in source_choices(0, all_modes):
        source_sign = (-1) ** all_modes.index(chosen)
        after = tuple(i for i in all_modes if i != chosen)
        choices = ((ONE, columns),) if 0 not in alternating else tuple(
            ((-1) ** k * prod((-Y[a] for a in jet_columns[column]), start=ONE),
             columns[:k] + columns[k + 1:]) for k, column in enumerate(columns))
        local = CTX.constant(0)
        for entry, rest in choices:
            for degree, coefficient in in_current(entry):
                local += coefficient * moment(0, degree, rest, after)
        result += source_sign * substitute(local, 0, source_polys[chosen])
    result *= sign * parity(order)
    assert all(not any(power) for power, coefficient in result.terms())
    info = {"conditional_moments": moment.cache_info().currsize,
            "transfers": transferred.cache_info().currsize,
            "source_permutations": factorial(n + 1),
            "input_permutations": factorial(n),
            "seconds": time.monotonic() - start}
    print("  exact local w-moment matrices:", local_terms.cache_info().currsize, flush=True)
    value = Fraction(str(result))
    moment.cache_clear()
    transferred.cache_clear()
    local_terms.cache_clear()
    return value, info
