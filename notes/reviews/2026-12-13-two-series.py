"""Cross-check the six-core two-arm scalar series by integrating maxima on cubes."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from math import comb, prod
from pathlib import Path
import json
import sys

from flint import fmpq, fmpz_mat

HERE = Path(__file__).resolve()
SOURCE = HERE.parents[2] / 'explore/five-d-cs-costello/order-six/six-core'


def topology(edges):
    # Rank by exact integer incidence matrices. Column complements of nonzero
    # grounded minors give the monomials, without a cycle basis or graph library.
    vertices = sorted(set(v for pair in edges for v in pair))
    assert len(vertices) == 6 and len(edges) == 9
    subsets = [tuple(i for i in range(9) if s >> i & 1) for s in range(512)]
    loops = []
    terms = []
    for s, ids in enumerate(subsets):
        mat = fmpz_mat([[int(v == edges[i][0]) - int(v == edges[i][1]) for i in ids]
                        for v in vertices[:-1]])
        loops.append(len(ids) - mat.rank())
        if len(ids) == 5 and mat.det():
            assert abs(mat.det()) == 1
            terms.append(tuple(0 if i in ids else 2 for i in range(9)))
    # Drop every bridge. Group edge deletions giving the same cyclic remainder.
    cyclic = [sum(1 << i for i in ids if loops[s ^ (1 << i)] < loops[s])
              for s, ids in enumerate(subsets)]
    assert all(cyclic[m] == m and loops[m] == loops[s] for s, m in enumerate(cyclic))
    assert cyclic[-1] == 511 and loops[-1] == 4
    table = []
    ids = {0: 0}
    for m in sorted(set(cyclic) - {0}):
        joins = defaultdict(list)
        for i in subsets[m]:
            child = cyclic[m ^ (1 << i)]
            assert loops[child] == loops[m] - 1
            joins[ids[child]].append(i)
        ids[m] = len(ids)
        table.append((loops[m], subsets[m], tuple(joins.items())))
    return terms, table, loops, subsets


def tropical(table, a, q):
    # The weights a and q are doubled. For each cyclic S, store its unit-cube
    # integral times the product of its weights. The projective integral
    # uses the final sum of faces with no radial integration at the top.
    values = [fmpq(1)]
    for rank, ids, choices in table:
        weight = sum(a[i] for i in ids)
        if rank == 1:
            value = fmpq(weight)
        else:
            value = sum(sum(a[i] for i in group) * values[child] for child, group in choices)
        if rank == 4:
            assert len(ids) == 9 and weight == 4*q
            return 256*value/prod(a)
        assert weight > rank*q
        values.append(value/(weight-rank*q))
    raise AssertionError("Missing top cell")


def moment(table, a, shifts, n):
    return sum(c * tropical(table, tuple(i+j for i, j in zip(a, t, strict=True)), 13+2*n)
               for t, c in shifts.items())


def check_table(index, packet, control):
    terms, table, loops, subsets = topology(packet['edges'])
    assert len(terms) == packet['trees'] == (81 if index == '59' else 75)
    assert len(terms) == len(set(terms))
    digest = sha256()
    shifts = Counter(terms)
    margin = 52
    for k, row in enumerate(packet['rows']):
        a = row[0]
        assert len(a) == 9 and sum(a) == 52
        margin = min(margin, min(sum(a[i] for i in ids) - 13*l
                                 for l, ids in zip(loops[1:-1], subsets[1:-1], strict=True)))
        h = tropical(table, a, 13)
        first = moment(table, a, shifts, 1)
        assert 0 < h < first < len(terms)*h
        digest.update(f"{a} {h} {first}\n".encode())
        if k == 0:
            assert list(map(str, (h, first))) == control['first']
            pairs = Counter(tuple(i+j for i, j in zip(t, u, strict=True))
                            for t in terms for u in terms)
            assert sum(pairs.values()) == len(terms)**2
            second = moment(table, a, pairs, 2)
            assert first**2 < h*second and second < len(terms)*first
            # Only this last comparison calls the production moment routine.
            from two_series import moments
            sample = [str(h), str(first), str(second)]
            assert list(map(str, moments(int(index), tuple(a), 2))) == sample
    assert margin == packet['twice_min_margin'] > 0
    assert control['powers'] == len(packet['rows'])
    assert digest.hexdigest() == control['sha256']
    return dict(powers=len(packet['rows']), trees=len(terms), twice_min_margin=margin,
                nonempty_cyclic_subsets=len(table), first_three_moments=sample,
                first_two_sha256=digest.hexdigest())


def series():
    # Direct binomial expansion of [1 - (41-P)t/25 + 16t^2/25]^(-13/2).
    from two_series import polynomials, tail
    rising_over_factorial = [Q(1)]
    for n in range(1, 41):
        rising_over_factorial.append(rising_over_factorial[-1] * Q(2*n+11, 2*n))
    checked = 0
    for n, row in enumerate(polynomials(40)):
        direct = [Q(0)] * (n+1)
        for j in range(n//2+1):
            k, power = n-j, n-2*j
            scale = rising_over_factorial[k] * comb(k, j) * (-16)**j / 25**k
            for i in range(power+1):
                direct[i] += scale * comb(power, i) * (-1)**i * 41**(power-i)
        assert direct == row
        checked += len(row)
    # The complementary cumulative sum requires no geometric-series fit.
    residue = Q(1)
    for n in range(513):
        assert residue == tail(n)
        if n < 512:
            residue -= Q(comb(n+12, 12) * 4**n, 5**(n+13))
    exponent = 0
    while residue * 2**(exponent + 1) < 1:
        exponent += 1
    assert Q(1, 2**(exponent+1)) <= residue < Q(1, 2**exponent)
    assert exponent >= 100
    return dict(polynomial_coefficients=checked,
                first_omitted_orders_checked=513, tail_512=str(residue),
                strict_upper_bound_exponent=exponent)


if __name__ == '__main__':
    sys.path.insert(0, str(SOURCE))
    packets = json.loads((SOURCE/'two.json').read_text())
    controls = json.loads((SOURCE/'two_series.json').read_text())
    assert set(packets) == set(controls) == {'59', '286', '383'}
    results = {'series': series(), 'bases': {}}
    for key, packet in packets.items():
        results['bases'][key] = check_table(key, packet, controls[key])
    print(json.dumps(results, indent=2))
