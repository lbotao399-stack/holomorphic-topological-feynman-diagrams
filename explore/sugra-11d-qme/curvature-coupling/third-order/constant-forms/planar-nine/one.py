"""One-potential comparison on the physical ten-axis assignment."""
from fractions import Fraction
from itertools import combinations
import json
import sys
from subprocess import check_output
from sewing import ARCHIVE, E, ORIGIN, det, dot, neg, total


def current(waves, alpha):
    p, u = zip(*waves)
    return det(*p, alpha)*det(*[[dot(l, v) for v in u] for l in p])


def sewings():
    # One-based signed coordinate labels as in five_theta/README.md.
    labels = [2, 3, 4, 5, -1, -2, -4, -3, -5]
    axes = [3, 4, 5, 2, 2, 1, 1, 1, 1]
    xx = [(E[l-1] if l > 0 else neg(E[-l-1]), E[a-1])
          for l, a in zip(labels, axes)]
    form = E[0], E[1]
    assert total(p for p, _ in xx+[form]) == ORIGIN
    assert not any(dot(p, v) for p, v in xx)
    for r in (4, 6):
        for s in combinations(range(9), r):
            sub = [xx[i] for i in s]
            rem = [xx[i] for i in range(9) if i not in s]
            x = total(p for p, _ in sub)
            sig = (-1)**(sum(s)-r*(r-1)//2)
            if r == 4:
                y = tuple(current(sub, e) for e in E)
                assert not dot(x, y)
                row = [(x, y)]+rem+[form]
            else:
                y = tuple(current([(x, e)]+rem, form[1]) for e in E)
                row = sub+[(neg(x), y)]
            assert total(p for p, _ in row) == ORIGIN
            if any(y):
                yield s, sig, x, y, row


def compare(exe):
    cases = list(sewings())
    assert [len(a[0]) for a in cases] == [4, 4, 6]
    basis = ARCHIVE["rank_certificates"][6]["basis"]
    P = ARCHIVE["positive_current_primitive"][0]
    assert P["vectors"] == 6 and len(basis) == P["rank"] == 67
    nums = P["numerators"]
    info = [len(basis), *basis, len(cases)]
    for *_, row in cases:
        info.extend(y for w in row for item in w for y in item)
    lines = check_output([exe], input=' '.join(map(str, info)), text=True).splitlines()
    assert len(lines) == len(cases)
    terms = []
    for (s, sign, x, y, _), line in zip(cases, lines):
        values = list(map(int, line.split()))
        active = [[i, v, n] for i, v, n in zip(basis, values, nums) if v]
        assert len(values) == len(basis)
        coefficient = Fraction(-sign*dot(nums, values), P["denominator"])
        assert coefficient == 0
        terms.append(dict(inner=s, sign=sign, momentum=x, insertion=y,
                          serial_value_numerator=active, bracket=str(coefficient)))
    # Graph inputs are the independently integrated unrooted five-theta value
    # and the original cycle value. The latter also fixes the second mixed row.
    first = Fraction(73, 35424829440)
    second = -Fraction(63, 256)
    mixed = 3483648
    assert second+Fraction(mixed, 1024*24**3) == 0
    return dict(sewings=terms, axis_graph=str(first), cycle_graph=str(second),
                cycle_mixed=mixed, determinant=str(first*mixed))


if __name__ == '__main__':
    print(json.dumps(compare(sys.argv[1]), indent=2))
