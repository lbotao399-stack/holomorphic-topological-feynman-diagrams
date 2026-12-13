"""Signed three-path residuals and determinant equations in every C2 block."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, permutations
import hashlib
import json

import coefficient_archive
from second_search import pattern
from polarized import delta, extend
from second_builder import HERE, alternating, cycles, add, literal_trace_zero, ow
from second_column import inventory


@lru_cache(65536)
def rational(text):
    return Fraction(text)


@lru_cache(65536)
def separate(word):
    """Return the cut paths and sign for one trace, with any h moved first."""
    parity = sign = start = 0
    paths = []
    for i, a in enumerate(word):
        if a in (100, 101):
            if a == 101:
                sign ^= parity
            assert i > start
            paths.append(word[start:i])
            start = i + 1
        else:
            parity ^= ow.ALG.par[a]
    if paths and start < len(word):
        tail = word[start:]
        sign ^= ow.ALG.pword(tail) * (1-parity)
        paths[0] = tail + paths[0]
    return tuple(paths), parity, sign, 101 in word


def signed_paths(words):
    prior = open_parity = sign = 0
    traces, paths = [], []
    for word in words:
        pieces, parity, local, has_h = separate(word)
        sign ^= local ^ (prior * has_h)
        prior ^= parity
        if not pieces:
            traces.append(word)
            sign ^= open_parity * parity
        else:
            paths.extend(pieces)
            open_parity ^= parity
            sign ^= (len(pieces)-1) % 2
    assert len(paths) == 3
    odd = [p for p in paths if ow.ALG.pword(p)]
    if len(set(odd)) < len(odd):
        return 0, None
    sign ^= sum(a > b for i, a in enumerate(odd) for b in odd[i+1:]) % 2
    return (-1)**sign, (tuple(traces), tuple(sorted(paths)))


ACTIONS = [(cycles(perm), sign) for (perm, _), sign in alternating('xxx').items()]


def determinant_image(poly):
    out = {}
    for (traces, paths), c in poly.items():
        parity = [ow.ALG.pword(p) for p in paths]
        for loops, sign in ACTIONS:
            words = tuple(sum((paths[i] for i in loop), ()) for loop in loops)
            if literal_trace_zero(words):
                continue
            order = sum(loops, ())
            sign *= (-1)**sum(parity[i] * parity[j] for pos, i in enumerate(order)
                               for j in order[pos+1:] if i > j)
            factor, key = ow.canonical_product(traces + words)
            if factor:
                add(out, key, c * sign * factor)
    return out


def collect():
    blocks = inventory()
    sums = [{} for _ in blocks]
    all_counts, top_counts = Counter(), Counter()
    manifest = json.loads((HERE / 'next-classical-manifest.json').read_text())
    digest = hashlib.sha256()
    for chunk in manifest['chunks']:
        path = HERE / chunk['file']
        assert hashlib.sha256(path.read_bytes()).hexdigest() == chunk['sha256']
        for (words, value), raw in coefficient_archive.records(path):
            digest.update((raw + '\n').encode())
            letters = tuple(sorted(a for w in words for a in w if a < 100))
            block, _ = blocks[letters]
            all_counts[block] += 1
            n = sum(w.count(100) for w in words)
            assert n <= 2 and sum(w.count(101) for w in words) == 1
            if n == 2:
                top_counts[block] += 1
                sign, key = signed_paths(tuple(map(tuple, words)))
                if sign:
                    add(sums[block], key, -sign * rational(value))
    assert digest.hexdigest() == manifest['ordered_record_sha256']
    assert all_counts == {i: n for i, n in blocks.values()}
    return sums, all_counts, top_counts, digest.hexdigest()


def rank(rows):
    basis = {}
    for terms in rows:
        row = dict(terms)
        while row:
            pivot = max(row)
            if pivot not in basis:
                basis[pivot] = {k: Fraction(c, row[pivot]) for k, c in row.items()}
                break
            extend(row, basis[pivot], -row[pivot])
    return len(basis)


def raising(n, h):
    for perm in permutations(range(n)):
        for selected in combinations(range(n), h):
            tags = ''.join('h' if i in selected else 'y' for i in range(n))
            yield {k: c for k, c in delta({(perm, tags): 1}, 3, 2).items() if 'x' not in k[1]}


def minor_product(closed, paths):
    """Keep even formal slot labels distinct, including all four diagonals."""
    out = {}
    for loops, sign in ACTIONS:
        words = closed + tuple(sum((paths[i] for i in loop), ()) for loop in loops)
        pairs = {a: b for w in words for a, b in zip(w, w[1:] + w[:1])}
        add(out, tuple(pairs[i] for i in range(4)), sign)
    return out


def local_checks():
    ranks = []
    for n in (1, 2, 3):
        incoming = list(raising(n, 2))
        outgoing = list(raising(n, 1))
        assert all(not {k: c for k, c in delta(row, 3, 2).items() if 'x' not in k[1]}
                   for row in incoming)
        ranks.append([n, rank(incoming), len(outgoing), rank(outgoing)])
        if n == 3:
            def signed(row):
                return sum(v * (-1)**(3-len(cycles(p))) for (p, tags), v in row.items())
            assert not any(signed(row) for row in incoming)
            cycle = alternating('hyy')
            assert signed(cycle) == 6
            assert all('x' in m for p, m in delta(cycle, 3, 2))
    assert ranks == [[1, 0, 1, 1], [2, 2, 4, 2], [3, 12, 18, 5]]

    products = {}
    for i in range(4):
        for j in range(4):
            closed = ((i,),) if i == j else ()
            paths = [(a,) for a in range(4) if a not in (i, j)]
            if i != j:
                paths.append((i, j))
            key = closed, tuple(sorted(paths))
            products[key] = minor_product(*key)
    assert len(products) == 16 and rank(products.values()) == 10

    relations = []
    for dual in range(2):
        for i in range(1, 4):
            row = pattern((0, i), dual)
            residual = {}
            for key, c in row.items():
                extend(residual, products[key], c)
            assert not residual
            relations.append(row)
    assert rank(relations) == 6
    return dict(raising_incoming_dimension_outgoing=ranks, minor_products=len(products),
                minor_rank=rank(products.values()), four_path_rank=rank(relations))


def replay():
    sums, counts, top, digest = collect()
    rows = []
    raw_hash = hashlib.sha256()
    for i, poly in enumerate(sums):
        rows.append(dict(block=i, target=counts[i], two_inverses=top[i],
                         signed_terms=len(poly), determinant_residual=len(determinant_image(poly))))
        assert rows[-1]['determinant_residual'] == 0
        for (traces, paths), c in sorted(poly.items()):
            line = json.dumps([i, traces, paths, str(c)], separators=(',', ':')) + '\n'
            raw_hash.update(line.encode())
    return dict(local=local_checks(), ordered_source_sha256=digest, signed_sha256=raw_hash.hexdigest(),
                source_terms=sum(counts.values()), two_inverses=sum(top.values()),
                signed_terms=sum(map(len, sums)), blocks=rows)


if __name__ == '__main__':
    print(json.dumps(replay(), indent=2))
