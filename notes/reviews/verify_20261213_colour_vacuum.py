"""Check the archived level-36 integral and its first endpoint equation over Q."""
import gzip
from collections import Counter
from functools import cache
from hashlib import sha256
from itertools import product
import json
from math import factorial, prod
from pathlib import Path
import struct
import sys

ROOT = Path(__file__).resolve().parents[2]
LIFT = ROOT / "explore/twisted-holography-N4/finiteN_k2/stable-lift"
BASE = LIFT / "level36-explicit"
sys.path.insert(0, str(LIFT))
from primary import ALG, centered_level_36

ODD = {5, 6, 7}
EVEN = (0, 1, 2, 14)
Y, H = 100, 101
assert {x for x in ODD.union(EVEN) if ALG.par[x]} == ODD


def cayley(k, r):
    # Evaluate det(partial) det(B)^r at identity by unsigned cycle counts.
    orders = [1]
    for i in range(k):
        orders = [i*a+b for a, b in zip(orders+[0], [0]+orders)]
    assert sum(orders) == factorial(k)
    return sum(a*r**i for i, a in enumerate(orders))


@cache
def rotate(trace):
    parity = [a in ODD for a, b in trace]
    result = {}
    for i in range(len(trace)):
        word = trace[i:]+trace[:i]
        sign = (-1)**(sum(parity[:i])*sum(parity[i:]))
        if word in result and result[word] != sign:
            return (), 0, 0
        result[word] = sign
    w = min(result)
    return w, result[w], sum(parity) % 2


def canon(traces):
    # The odd endpoint is already at the front. The mark is now even.
    factors = [rotate(t) for t in traces]
    sign = prod(s for w, s, p in factors)
    odd = [w for w, s, p in factors if p]
    if len(set(odd)) < len(odd):
        sign = 0
    sign *= (-1)**sum(a>b for i, a in enumerate(odd) for b in odd[i+1:])
    return tuple(sorted(w for w, s, p in factors)), sign


def entries(traces):
    return tuple(tuple((a, Y) for a in w) for w in traces)


def split(traces, coeff):
    # Q of the archived all-y word. The split ordinary edge is marked with
    # the same tag as h in the first column after the x endpoint contraction.
    result, sign = Counter(), 1
    for i, w in enumerate(traces):
        for j, (a, y) in enumerate(w):
            assert y == Y
            for q, (b, c) in ALG.Q[a]:
                new = w[:j]+((b, H), (c, Y))+w[j+1:]
                key, s = canon(traces[:i]+(new,)+traces[i+1:])
                result[key] += coeff * sign * q * s
            sign *= (-1)**(a in ODD)
    return result


def archive():
    data = json.loads(gzip.decompress((BASE / 'coherent-index.gz').read_bytes()))
    reference = centered_level_36()
    integrated, inverse, rows = Counter(), Counter(), Counter()
    offset = 0
    with gzip.open(BASE / 'coherent-coefficients.gz', 'rb') as source:
        for t, (words, coeff) in zip(data['terms'], sorted(reference.items()), strict=True):
            assert offset == t['offset']
            offset += t['count']
            raw = source.read(t['count']*3)
            assert len(raw) == t['count']*3
            groups = [data['groups'][j]['records'] for j in t['groups']]
            assert prod(map(len, groups)) == t['count']
            first = Counter()
            found = 0
            for i, degree in enumerate(raw[::3]):
                if degree > 1:
                    continue
                rows[degree] += 1
                value, = struct.unpack_from('<h', raw, 3*i+1)
                parts = []
                for group in reversed(groups):
                    i, pos = divmod(i, len(group))
                    parts.append(group[pos][0])
                assert i == 0
                traces = tuple(tuple(zip(w[::2], w[1::2])) for block in reversed(parts) for w in block)
                marks = Counter(mark for w in traces for a, mark in w)
                assert marks == Counter({H: degree, Y: 9})
                if not degree:
                    assert traces == entries(words) and value == -3*coeff
                    # Sign from the independent Berezin identity. Inverse
                    # and negative Gram cancel by the C++ S9 convolution.
                    integrated[words] -= value
                    found += 1
                    residual = split(traces, value)
                else:
                    key, sign = canon(traces)
                    first[key] += value * sign
                    only_y = tuple(tuple((a, Y) for a, mark in w) for w in traces)
                    key, sign = canon(only_y)
                    inverse[tuple(tuple(a for a, _ in w) for w in key)] += value * sign
            assert found == 1
            first.update(residual)
            assert not any(first.values())
        assert source.read(1) == b''
    assert integrated == {k: 3*v for k, v in reference.items()}
    assert len(integrated) == rows[0] == 633 and rows[1] == 11340
    return integrated, {k:v for k,v in inverse.items() if v}, rows


# Formal two-dimensional matrices with no trace constraint. Each odd
# variable occupies one exterior bit. Each even exponent fits in four bits.
def entry(a, i, j):
    if a in ODD:
        return 1 << (4*(a-5)+2*i+j)
    return 1 << (12+4*(4*EVEN.index(a)+2*i+j))


@cache
def reorder(left, right):
    if left & right:
        return 0
    count = 0
    while right:
        bit = right & -right
        count += (left >> bit.bit_length()).bit_count()
        right -= bit
    return (-1)**count


def combine(a,b):
    return reorder(a & 4095, b & 4095)


@cache
def trace(w):
    terms = Counter()
    for inds in product(range(2), repeat=len(w)):
        value, key = 1, 0
        for a, i, j in zip(w, inds, inds[1:]+inds[:1]):
            var = entry(a, i, j)
            value *= combine(key, var)
            if not value:
                break
            key += var
        terms[key] += value
    return [(k,v) for k,v in terms.items() if v]


def components(poly):
    out = Counter()
    for words, coefficient in poly.items():
        pieces = {0: coefficient}
        for w in words:
            tmp = Counter()
            for i, a in pieces.items():
                for j, b in trace(w):
                    s = combine(i,j)
                    if s:
                        tmp[i+j] += a*b*s
            pieces = tmp
        out.update(pieces)
    return {k:v for k,v in out.items() if v}


if __name__ == '__main__':
    vacuum = cayley(18, 2)*cayley(18, 1)
    assert vacuum == factorial(18)*factorial(19)
    signed, inverse, rows = archive()
    state = components(signed)
    assert len(state) == 3908 and len(inverse) == 7222
    assert not components(inverse)
    # Traceless specialization at the scalar-free odd top monomial
    # in the repository's increasing theta convention.
    top = 0
    for diag in product((0, 1), repeat=3):
        mask = 0
        for a, i in zip(sorted(ODD), diag):
            mask |= entry(a,i,i) | entry(a,0,1) | entry(a,1,0)
        top += state.get(mask, 0)*(-1)**sum(diag)
    assert top == -3*7680
    print(json.dumps(dict(
        input_sha256={f:sha256((BASE/f).read_bytes()).hexdigest() for f in (
            'coherent-index.gz', 'coherent-coefficients.gz', 'coloured-inverse.txt.gz')},
        determinant_vacuum=vacuum, integral_seed_weights=len(signed),
        odd_first_column_records=rows[1], ordinary_edge_residual_by_source=0,
        ten_inverse_trace_products=len(inverse), ten_inverse_component_residual=0,
        generic_two_by_two_terms=len(state), traceless_odd_top_coefficient=top//3,
    ), indent=2))
