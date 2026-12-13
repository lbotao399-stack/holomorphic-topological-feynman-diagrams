"""Independent controls of the mixed six-core scalar reduction."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import factorial, prod
from pathlib import Path
import json
import sys

import sympy as sp

SOURCE = Path(__file__).resolve().parents[2] / 'explore/five-d-cs-costello/order-six/six-core'
sys.path.insert(0, str(SOURCE))
from mixed import star


def beta(a, b):
    assert a > 0 and b > 0
    return Q(factorial(a-1)*factorial(b-1), factorial(a+b-1))


def gamma(x):
    # Gamma(x/2) as a rational factor times sqrt(pi)**parity.
    assert x > 0
    return prod(Q(j, 2) for j in range(x-2, 0, -2)), x % 2


def collapsed(power, i):
    merged = sum(power)-power[i]
    assert merged < 13
    # Direct two-point integral after the two coinciding terminal powers add.
    factors = [*power, 13-power[i], 13-merged, sum(power)-13]
    factors.remove(power[i])
    nums = list(map(gamma, factors))
    dens = list(map(gamma, [merged, 26-sum(power)]))
    expected = prod(a for a, _ in nums)/prod(a for a, _ in dens)
    exponent = sum(k for _, k in nums)-sum(k for _, k in dens)
    actual = Q(0)
    for c, k, sides, d, orders in star(power, 13):
        m = dict(orders)[i]
        n, = [v for j, v in orders if j != i]
        assert sides[i] == m > 0 and k == exponent
        actual += c*beta(d-m, m)*beta(d-m-n, d-m+n)
    assert actual == expected
    return str(expected), exponent


def check(base, rows):
    groups = {'59': [(0, 2, 3), (1, 7, 8)], '286': [(0, 2, 8), (1, 4, 5)],
              '383': [(0, 2, 7), (1, 4, 8)]}[base]
    examples = {}
    stars = set()
    for idx, (a, *_) in enumerate(rows):
        powers = [tuple(13-a[j] if base == '59' else a[j] for j in group)
                  for group in groups]
        stars.update(powers)
        twice_b = [26-sum(p) for p in powers]
        if any(n <= 0 and n % 2 == 0 for n in twice_b):
            examples[idx] = twice_b
    assert examples == ({i: [0, 8] for i in range(119, 129)} if base == '59' else {})
    count = 0
    for power in sorted(stars):
        for i in (1, 2):
            if sum(power)-power[i] < 13:
                collapsed(power, i)
                count += 1
    return dict(active_rows=len(rows), single_active_rows_zero_based=sorted(examples),
                distinct_marked_stars=len(stars), two_point_tests=count)


def factors():
    x, y = sp.symbols('x y')
    fixed = [t for t in product((0, 1), repeat=3) if any(t)]
    v = [2*x*y, y*(1+x*x), x*(1+y*y)]
    moving = [sum(v)-u for u in v]
    values = Counter()
    support = set()
    for a, b in combinations(fixed, 2):
        normal = sp.Matrix(a).cross(sp.Matrix(b))
        z = normal.dot(sp.Matrix(moving)).expand()
        if z:
            c, fs = sp.factor_list(z)
            values[int(abs(c))] += 1
            support.update(f for f, _ in fs)
    assert support == {x, y, 1+x, 1+y, x-1, y-1, 1+x*x, 1+y*y, x+y, x-y, x*y-1, x*y+1}
    for u, v in combinations([0, 1, -1, sp.I, -sp.I, y, -y, 1/y, -1/y], 2):
        z = sp.cancel(y*(u-v))
        assert sp.rem(y**2*(1-y**4), z, y) == 0
    return {'nonzero_moving_minors_by_absolute_content': dict(sorted(values.items())),
            'moving_factors': sorted(map(str, support)), 'letter_differences': 36}


if __name__ == '__main__':
    data = json.loads((SOURCE/'two.json').read_text())
    out = {k: check(k, p['rows']) for k, p in data.items()}
    out['single_star'] = factors()
    out['two_point_example'] = {i: collapsed((2, 7, 9), i) for i in (1, 2)}
    print(json.dumps(out, indent=2))
