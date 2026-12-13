"""Exact checks of the three-star finite parts and inverted original integrands."""
import argparse
from collections import defaultdict
from fractions import Fraction as Q
import gzip
from hashlib import sha256
from itertools import islice, product
import json
from math import comb
from pathlib import Path
import sys

from flint import fmpq_mat

ROOT = Path(__file__).resolve().parents[2] / 'explore/circuit-general'
BASE = ROOT / 'three-stars'
sys.path.insert(0, str(BASE))
from combine import from_record, plane
from ordinary import labels
from plane import reduce_plane
from boundary import boundary
from reference import reference
from star import A, B, D, star


def check(condition, reason):
    if not condition:
        raise ArithmeticError(str(reason))


def digest(data):
    encoded = json.dumps(data, sort_keys=True, separators=(',', ':')).encode()
    return sha256(encoded).hexdigest()


def reduced(rows, require_lower_weight, inverted=False):
    rational, simple, diagonal = reduce_plane(rows)
    if not inverted:
        check(not diagonal, ('unresolved simple diagonal', diagonal))
    result = defaultdict(Q)
    result['1'] = rational
    # Inverted cubics may have a coefficient b^k with k <= -2. Differentiate
    # along the real axis and cancel the diagonal before the ordinary calls.
    for (k, l, n, p, q), c in diagonal.items():
        check((l, n, p, q) == (0, 3, 0, 0) and k <= -2, ('extra diagonal term', k,l,n,p,q))
        s = c/(k+1)
        result['1'] += s*(boundary(0,0,k+1,0,1,3) + boundary(k+1,0,0,0,1,3))
        for word, value in labels(0,-1,k+1,-1,2,1,0).items():
            result[word] += 3*s*value
        for word, value in labels(-1,0,k,0,2,0,1).items():
            result[word] -= 3*s*value
    for key, c in simple.items():
        if require_lower_weight:
            check(key[4] <= 2, ('cubic ordinary pole', key))
        for monomial, v in labels(*key).items():
            result[monomial] += c*v
    return {m: c for m, c in result.items() if c}


def ordinary_test():
    count = 0
    for n, p, q in product(range(4), repeat=3):
        if n+p+q > 3:
            continue
        for i, j, k, l in product((-3, -1, 0, 1), repeat=4):
            got = reduced([(i, j, k, l, 0, n, p, q, 1)], False)
            want = labels(i, j, k, l, n, p, q)
            check(got == want, ('ordinary', i, j, k, l, n, p, q))
            count += 1
    check(count == 5120, 'ordinary count')
    return count


def polynomial_test():
    counts = {}
    for q in range(2, 12):
        total = nonzero = sharp = 0
        for u, v, w in product(range(1, q), repeat=3):
            if u+v+w <= q:
                continue
            total += 1
            p, a, b, d = star(q, u, v, w)
            check(all(sum(m[2:]) <= 1 for m, c in p.terms()), 'nonlinear triangle')
            t = p.derivative(4)
            if t:
                nonzero += 1
                num = t * D**max(0, q-2-d)
                den = A**a * B**b * D**max(0, d+2-q)
                poly, remainder = divmod(num, den)
                check(not remainder, ('nonpolynomial', q, u, v, w))
                degree = int(poly.total_degree())
                check(degree <= 2*q-3-w, ('degree', q, u, v, w))
                sharp += degree == 2*q-3-w
        counts[str(q)] = dict(total=total, nonzero=nonzero, equal_degree=sharp)
    return counts


def invert(rows):
    # z=1/u sends F to -F, X to -X, Y to Y-X and (z-b) to -(u-v)/(uv).
    terms = defaultdict(Q)
    for i, j, k, l, r, n, p, q, c in rows:
        for h in range(q+1):
            key = (r-i-j-2, j, r-k-l-2, l, r, n, p+h, q-h)
            terms[key] += Q(c)*(-1)**((j+l+r+n+p+h) & 1)*comb(q, h)
    return [(*k, v) for k, v in terms.items() if v]


def witnesses():
    unit, = reference(2)
    check(reduced(plane(2, unit['terms']), True) == {'z3*z3': Q(36)}, 'four-dimensional unit')
    rows = []
    for data in islice(reference(3), 5):
        if data['index'] not in (0, 1, 2, 4):
            continue
        row = reduced(plane(3, data['terms']), True)
        check(row == {m: Q(c) for m, c in data['expect'].items()}, 'reference period')
        rows.append([str(row.get(m, 0)) for m in ('1', 'z3', 'z5', 'z3*z3')])
    det = fmpq_mat(rows).det()
    check(str(det) == '-5/24', 'sharpness')
    return dict(q2_unit='36*z3*z3', q3_rows=[0, 1, 2, 4], matrix=rows, determinant=str(det))


def historical(i, directory):
    folder = directory if i != 65 else ROOT / 'missing-core-scalar-20261209'
    with gzip.open(folder / f'case_{i:03}_polynomial.json.gz', 'rt') as stream:
        data = json.load(stream)
    check(data['index'] == i and data['q'] == 7 and data['denominator'] == 60, 'record')
    if i != 65:
        original = json.loads((BASE/'original_57_61.json').read_text())[str(i)]
        check(digest(data) == original['record_sha256'], 'reconstruction digest')
    payload = digest({k: v for k, v in data.items() if k != 'seconds'})
    rows = list(plane(7, from_record(data)))
    count = len(data['terms'])
    del data
    inverted = invert(rows)
    check(sorted(invert(inverted)) == sorted((*r[:-1], Q(r[-1])) for r in rows), 'involution')
    first = reduced(rows, True)
    second = reduced(inverted, True, inverted=True)
    check(first == second, ('whole-integrand inversion', i))
    check(set(first) <= {'1', 'z3', 'z5', 'z3*z3'}, 'channel')
    return dict(index=i, input_sha256_excluding_seconds=payload, scalar_terms=count,
                direct_rows=len(rows), inverted_rows=len(inverted),
                channels={k: str(c) for k, c in sorted(first.items())})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archives', type=Path, default=Path('/tmp'))
    args = parser.parse_args()
    check_counts = ordinary_test()
    degrees = polynomial_test()
    sharp = witnesses()
    cases = [historical(i, args.archives) for i in (57, 61, 65)]
    reported = json.loads((BASE/'kernels.json').read_text())['cases']
    check({c['index']: c['channels'] for c in cases} ==
          {c['index']: c['channels'] for c in reported}, 'historical outputs')
    print(json.dumps(dict(ordinary_cases=check_counts, triangle_degrees=degrees,
                          sharpness=sharp, cases=cases), indent=2))


if __name__ == '__main__':
    main()
