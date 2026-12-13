"""Independent full archive replay, including every stored signed record.

Uses the original Q and trace-word conventions. It neither imports the
substitution writer nor requires a permutation-order expansion in RAM.
"""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from math import factorial, prod

from coherent_archive import Archive, HERE, RECORD, cycle_key
import factor_first
import original_words as ow
from primary import ALG, centered_level_36
from matrix_check import rectangular_check
from polarized import add

X, Y, H = 99, 100, 101


def verify_letters(index):
    images = {int(a): {tuple(w): c for w, c in terms}
              for a, terms in index['substitutions'].items()}
    seen = set()
    pair_counts = []
    for a, poly in images.items():
        assert poly[a,] == 1
        physical = Counter()
        endpoint = Counter()
        raised = Counter()
        transported = Counter()
        for word, coeff in poly.items():
            assert word not in seen and abs(coeff) == 1
            seen.add(word)
            assert word[1::2] == (H,)*(len(word)//2)
            assert ow.word_parity(word) == ALG.par[a]
            for i, t in enumerate(word):
                value = coeff*(-1)**ow.word_parity(word[:i])
                if t == H:
                    endpoint[word[:i]+(X,)+word[i+1:], -value] += 1
                    raised[word[:i]+(Y,)+word[i+1:], value] += 1
                else:
                    for sign, (l, r) in ALG.Q[t]:
                        physical[word[:i]+(l, X, r)+word[i+1:], value*sign] += 1
        for sign, (b, c) in ALG.Q[a]:
            for w, u in images[b].items():
                for v, t in images[c].items():
                    transported[w+(Y,)+v, -sign*u*t] += 1
        assert physical == endpoint and raised == transported
        pair_counts.append([a, sum(physical.values()), sum(raised.values())])
    return images, pair_counts


def verify_factor(group, images):
    """Re-expand the original trace factors, including stabilizers and signs."""
    word, count = tuple(group['word']), group['copies']
    letters = word*count
    expected = {}
    for selection in product(*(images[a].items() for a in letters)):
        words = tuple(sum((w+(Y,) for w, c in selection[j:j+len(word)]), ())
                      for j in range(0, len(letters), len(word)))
        sign, key = ow.canonical_product(words)
        assert sign
        add(expected, key, sign*prod(v for w, v in selection))
    recovered = {}
    compact = []
    for words, coefficient, degree, parity in group['records']:
        words = tuple(map(tuple, words))
        tokens = sum(words, ())
        assert tokens.count(H) == degree and tokens.count(Y) == len(letters)
        assert sum(ow.parity(t) for t in tokens if t != H) % 2 == parity
        sign, key = ow.canonical_product(words)
        assert sign and key not in recovered
        # Move the auxiliary odd tokens back across the physical exterior tokens.
        move_sign = (-1)**sum(tokens[i+1:].count(H) for i, t in enumerate(tokens)
                              if t in images and ow.parity(t))
        recovered[key] = coefficient*move_sign*sign
        splits = sum(len(ALG.Q[t]) for t in tokens if t in images)
        compact.append((coefficient, degree, splits))
    assert expected == recovered
    return compact


def verify_stream(archive, factors):
    expected = centered_level_36()
    assert len(expected) == len(archive.index['terms']) == 633
    records = RECORD.iter_unpack(archive.raw)
    stored, full, incidences = [[0]*10 for _ in range(3)]
    witnesses = {}
    count = 0
    for row in archive.index['terms']:
        groups = [archive.index['groups'][i] for i in row['groups']]
        words = tuple(tuple(g['word']) for g in groups for _ in range(g['copies']))
        assert row['seed_weight'] == -3*expected.pop(words)
        assert row['offset'] == count
        source_weight = row['seed_weight']
        choices = [factors[i] for i in row['groups']]
        # Each original group retains total parity. Physical parity before
        # the next group is prefix total parity minus the preceding h count.
        signs = [0]
        for g in groups:
            signs.append(signs[-1] ^ ((ALG.pword(g['word'])*g['copies']) % 2))

        def walk(i, weight, h, splits):
            nonlocal count
            if i == len(choices):
                j, recorded = next(records)
                assert j == h and recorded == weight and weight % source_weight == 0
                multiplicity = abs(weight // source_weight)
                stored[j] += 1
                full[j] += multiplicity
                incidences[j] += multiplicity*splits
                if j not in witnesses:
                    witnesses[j] = count
                count += 1
                return
            prev = (signs[i]+h) % 2
            for c, d, n in choices[i]:
                walk(i+1, (-weight if prev and d % 2 else weight)*c, h+d, splits+n)

        walk(0, source_weight, 0, 0)
        assert count == row['offset']+row['count']
    assert not expected and next(records, None) is None and count == len(archive)
    assert incidences == [j*full[j] for j in range(1, 10)] + [0]
    assert sum(full) == 20924487 and sum(stored) == 15211619
    return stored, full, incidences, witnesses


def classes(key, n, j):
    """Decode cycle rotations, count the exact coloured stabilizer and test lookup."""
    cycles, current = [], []
    for i in reversed(range(n)):
        current.append((key >> (2*i+1)) & 1)
        if (key >> (2*i)) & 1:
            cycles.append(tuple(current))
            current = []
    assert not current and sum(map(sum, cycles)) == j
    p, marks = [], []
    denominator = prod(factorial(v) for v in Counter(cycles).values())
    for loop in cycles:
        first = len(p)
        p.extend((*range(first+1, first+len(loop)), first))
        marks.extend('h' if b else 'y' for b in loop)
        denominator *= sum(loop[i:]+loop[:i] == loop for i in range(len(loop)))
    assert cycle_key(p, marks) == key
    size, r = divmod(factorial(9)*factorial(j), denominator)
    assert r == 0
    return size


def verify_permutations(archive, stored, witnesses):
    rows = []
    for j, (values, denominator) in enumerate(archive.table):
        n = 9+j
        total = weight = 0
        for k, value in values.items():
            assert value > 0
            size = classes(k, n, j)
            total += size
            weight += size*value
        assert total == factorial(n)
        assert Fraction(weight, denominator) == Fraction(factorial(10)*factorial(18-n), factorial(18))
        right = tuple(reversed(range(n)))
        diagram, coefficient = archive.entry(witnesses[j], right)
        assert diagram[2].count('h') == j and coefficient
        rows.append(dict(column=j, classes=len(values), multiplicities=total,
                         summands=stored[j]*total, record=witnesses[j],
                         reversed_coefficient=str(coefficient)))
    return rows


def check():
    archive = Archive()
    images, pairs = verify_letters(archive.index)
    factors = [verify_factor(g, images) for g in archive.index['groups']]
    stored, full, incidences, witnesses = verify_stream(archive, factors)
    tables = verify_permutations(archive, stored, witnesses)
    boundary = rectangular_check()
    assert boundary['first_formal_residual'] == 7222
    assert boundary['projected_residual'] == 0 and boundary['general_matrix_terms'] == 3908
    files = ['coherent-index.gz', 'coherent-coefficients.gz',
             'coloured-inverse.txt.gz', 'coloured-inverse.log']
    return dict(sha256={name: sha256((HERE/name).read_bytes()).hexdigest() for name in files},
                paired_local_incidences=pairs,
                original_seed_matrix_check=boundary, stored=stored, full=full,
                physical_incidences_by_column=incidences,
                endpoint_h_to_x_by_column=[j*full[j] for j in range(10)],
                endpoint_h_to_y_by_column=[j*full[j] for j in range(10)],
                inverse_tables=tables, terminal_splits=incidences[-1],
                vacuum=factorial(18)*factorial(19))


if __name__ == '__main__':
    print(json.dumps(check(), indent=2))
