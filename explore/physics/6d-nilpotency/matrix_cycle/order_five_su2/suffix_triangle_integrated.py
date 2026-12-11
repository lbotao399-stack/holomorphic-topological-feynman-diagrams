"""The complete alternating path with all local triangle integrals exact.

The local w integral is independent of the conditional suffix. For a suffix
homogeneous in the original left source X with degree h, put u=v*z. Each
degree-k term of its translation by the next source b contributes
1/((h+r+s+2)*(k+r+1)) when multiplied by u**r*v**s. All homogeneous
degrees are retained. This evaluates precisely the original triangular
integral while storing conditional moments in only the three source
variables. All source and input-jet permutations remain in the recurrence.
"""

from fractions import Fraction
from functools import cache, lru_cache
from math import factorial, prod
from pathlib import Path
import sys
import time

from flint import fmpq, fmpq_mpoly_ctx

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import path_integral as PI
from path_integral import CTX, ONE, X, Y, W, U, V, in_current, monomial
from path_sum import parity

SOURCE_CTX = fmpq_mpoly_ctx.get(("x0", "x1", "x2"))
SOURCE_X = SOURCE_CTX.gens()
SOURCE_ONE = SOURCE_CTX.constant(1)


def triangle_blocks(poly, next_source):
    """Retain every original degree h and every translated degree k."""
    homogeneous = {}
    for power, coefficient in poly.terms():
        homogeneous.setdefault(sum(power), {})[power] = coefficient
    shifted = tuple(x + b for x, b in zip(SOURCE_X, next_source))
    result = []
    for h, coefficients in homogeneous.items():
        translated = SOURCE_CTX.from_dict(coefficients).compose(*shifted)
        by_degree = {}
        for power, coefficient in translated.terms():
            by_degree.setdefault(sum(power), {})[power] = coefficient
        result.extend((h, k, SOURCE_CTX.from_dict(terms))
                      for k, terms in by_degree.items())
    return tuple(result)


def integrate_triangle(blocks, r, s):
    return sum((poly * fmpq(1, (h + r + s + 2) * (k + r + 1))
                for h, k, poly in blocks), start=SOURCE_CTX.constant(0))


def antisymmetric_integral(tree, sources, special_spoke, special_output, jet_columns):
    start = time.monotonic()
    order, spoke_order, sign = PI.path_order(tree)
    n = tree.order
    assert len(sources) == n + 2 and len(jet_columns) == n
    fixed_position = order.index(tree.outputs.index(special_output))
    special_position = spoke_order[special_spoke]
    assert (fixed_position, special_position) in ((0, n), (n + 1, 0))
    source_values = [tuple(fmpq(Fraction(c).numerator, Fraction(c).denominator)
                           for c in source) for source in sources]
    source_polys = [tuple(CTX.constant(c) for c in source) for source in source_values]
    alternating = frozenset(j for j in range(n + 1) if j != special_position)
    transfer_keys = set()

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
        result = []
        for degree, coefficient in in_current(local):
            coefficient = coefficient.integral(6).subs({6: 1})
            by_triangle_powers = {}
            for power, value in coefficient.terms():
                assert not any(power[3:7] + power[9:])
                by_triangle_powers.setdefault((power[7], power[8]), {})[power[:3]] = value
            result.append((degree, tuple((r, s, SOURCE_CTX.from_dict(terms))
                                         for (r, s), terms in by_triangle_powers.items())))
        return tuple(result)

    @cache
    def moment(j, powers, columns, remaining):
        if j == n:
            assert len(remaining) == 1 and not columns
            chosen = remaining[0]
            assert chosen in source_choices(n + 1, remaining)
            return prod(((-a - b) ** power for a, b, power in
                         zip(SOURCE_X, source_values[chosen], powers)), start=SOURCE_ONE)
        result = SOURCE_CTX.constant(0)
        for chosen in source_choices(j + 1, remaining):
            source_sign = (-1) ** remaining.index(chosen)
            after = tuple(i for i in remaining if i != chosen)
            choices = ((1, None, columns),) if j + 1 not in alternating else tuple(
                ((-1) ** k, column, columns[:k] + columns[k + 1:])
                for k, column in enumerate(columns))
            for jet_sign, column, rest in choices:
                for degree, terms in local_terms(chosen, powers, column):
                    # Keep the same complete set of conditional transfers even
                    # when an exact local w coefficient happens to vanish.
                    key = (j, degree, rest, after, chosen)
                    transfer_keys.add(key)
                    blocks(*key)
                    for r, s, coefficient in terms:
                        result += source_sign * jet_sign * coefficient * transferred(*key, r, s)
        return result

    @lru_cache(maxsize=512)
    def blocks(j, degree, columns, remaining, chosen):
        return triangle_blocks(moment(j + 1, degree, columns, remaining), source_values[chosen])

    @lru_cache(maxsize=4096)
    def transferred(j, degree, columns, remaining, chosen, r, s):
        return integrate_triangle(blocks(j, degree, columns, remaining, chosen), r, s)

    result = fmpq(0)
    all_modes = tuple(range(n + 2))
    columns = tuple(range(n))
    for chosen in source_choices(0, all_modes):
        source_sign = (-1) ** all_modes.index(chosen)
        after = tuple(i for i in all_modes if i != chosen)
        choices = ((ONE, columns),) if 0 not in alternating else tuple(
            ((-1) ** k * prod((-Y[a] for a in jet_columns[column]), start=ONE),
             columns[:k] + columns[k + 1:]) for k, column in enumerate(columns))
        local = SOURCE_CTX.constant(0)
        for entry, rest in choices:
            for degree, coefficient in in_current(entry):
                assert all(not any(power) for power, value in coefficient.terms())
                local += fmpq(str(coefficient)) * moment(0, degree, rest, after)
        result += source_sign * local(*source_values[chosen])
    result *= sign * parity(order)
    info = {"conditional_moments": moment.cache_info().currsize,
            "transfers": len(transfer_keys),
            "source_permutations": factorial(n + 1),
            "input_permutations": factorial(n),
            "seconds": time.monotonic() - start}
    print("  exact local triangle matrices:", local_terms.cache_info().currsize,
          "; cached moments:", moment.cache_info().currsize, flush=True)
    value = Fraction(str(result))
    moment.cache_clear()
    transferred.cache_clear()
    blocks.cache_clear()
    local_terms.cache_clear()
    return value, info
