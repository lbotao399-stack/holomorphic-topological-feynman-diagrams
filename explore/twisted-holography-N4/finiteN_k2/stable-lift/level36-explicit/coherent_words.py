"""Exact coherent substitutions and complete ten-column coefficient archive.

The two coordinate tables are words before the endpoint permutations and
the coefficients of those permutations. Each product is an original signed
diagram summand. The independent verifier decodes both tables.
"""
from functools import cache
import gzip
import hashlib
from itertools import groupby, product
import json
from math import prod
from pathlib import Path
import struct
import numpy as np

import factor_first
from primary import ALG, centered_level_36
from polarized import add
import original_words as ow

HERE = Path(__file__).resolve().parent
X, Y, H = 99, 100, 101
FIELDS = (0, 1, 2, 5, 6, 7, 14)
DTYPE = np.dtype([('degree', 'u1'), ('scaled', '<i2')])
RECORD = struct.Struct('<Bh')
assert RECORD.size == DTYPE.itemsize == 3


def odd(token):
    return ALG.par[token] if token in FIELDS else int(token == H)


def substitutions():
    # The odd differential of a segment A h B acts on h by (-1)^|A|.
    result = {}
    for a in FIELDS:
        image = {(a,): 1}
        for sign, (b, c) in ALG.Q[a]:
            add(image, (b, H, c), -sign*(-1)**odd(b))
            for second, (u, v) in ALG.Q[c]:
                add(image, (b, H, u, H, v), sign*second)
        assert all(sum(map(odd, word)) % 2 == odd(a) for word in image)
        result[a] = image
    assert len({w for r in result.values() for w in r}) == sum(map(len, result.values()))
    return result


def local_intertwining(images):
    results = []
    for a in FIELDS:
        lhs, rhs = {}, {}
        for word, value in images[a].items():
            parity = 0
            for i, t in enumerate(word):
                if t == H:
                    changes = [(1, (X,)), (1, (Y,))]
                else:
                    changes = [(s, (b, X, c)) for s, (b, c) in ALG.Q[t]]
                for sign, split in changes:
                    add(lhs, word[:i]+split+word[i+1:], value*sign*(-1)**parity)
                parity ^= odd(t)
        for sign, (b, c) in ALG.Q[a]:
            for left, u in images[b].items():
                for right, v in images[c].items():
                    add(rhs, left+(Y,)+right, -sign*u*v)
        assert lhs == rhs, (a, lhs, rhs)
        results.append([a, len(images[a]), len(lhs)])
    return results


def front(words):
    """Move all h tokens to the left, preserving their order."""
    parity = sign = degree = 0
    for w in words:
        for t in w:
            if t == H:
                sign ^= parity
                degree += 1
            else:
                parity ^= odd(t)
    return degree, (-1)**sign, parity


def diagram(words):
    letters, marks, pairing = [], [], []
    for w in words:
        start = len(letters)
        assert len(w) % 2 == 0
        for i in range(0, len(w), 2):
            assert w[i] in FIELDS and w[i+1] in (Y, H)
            letters.append(w[i])
            marks.append('h' if w[i+1] == H else 'y')
        pairing.extend((*range(start+1, len(letters)), start))
    return tuple(letters), tuple(pairing), ''.join(marks)


def check_orientation(words):
    sign, key = ow.canonical_product(words)
    tag_sign, tag_key = ow.diagram_words(diagram(words))
    assert tag_key == key and sign == tag_sign*front(words)[1] and sign != 0


def make_groups(sources, images):
    """Only rotate/decorate within the stabilizer of the original word."""
    @cache
    def trace(word):
        cuts = [i for i in range(len(word)) if word[i:]+word[:i] == word]
        for i in cuts:
            assert not (ALG.pword(word[:i]) * ALG.pword(word[i:]))
        out = {}
        for choices in product(*(sorted(images[a].items()) for a in word)):
            atoms = tuple(w for w, c in choices)
            canon = min(atoms[i:]+atoms[:i] for i in cuts)
            decorated = sum((w+(Y,) for w in canon), ())
            c = prod(v for w, v in choices)
            if decorated in out:
                assert out[decorated]*c > 0
            add(out, decorated, c)
        return out

    groups = []
    ids = {}
    terms = []
    for words, c in sorted(sources.items()):
        row = []
        for word, copies in groupby(words):
            count = len(list(copies))
            if (word, count) not in ids:
                if count > 1:
                    assert ALG.pword(word) == 0
                merged = {}
                for items in product(sorted(trace(word).items()), repeat=count):
                    block = tuple(sorted(w for w, v in items))
                    weight = prod(v for w, v in items)
                    if block in merged:
                        assert merged[block]*weight > 0
                    add(merged, block, weight)
                records = []
                for block, value in sorted(merged.items()):
                    check_orientation(block)
                    j, sign, parity = front(block)
                    records.append([block, value*sign, j, parity])
                ids[word, count] = len(groups)
                groups.append(dict(word=word, copies=count, records=records))
            row.append(ids[word, count])
        # There are nine factors of -Y around the transformed seed.
        assert sum(map(len, words)) == 9 and (3*c).denominator == 1
        terms.append(dict(groups=row, seed_weight=int(-3*c)))
    return groups, terms


def coefficients(groups, terms):
    """Cartesian products in lexicographic order, last factor fastest."""
    raw = bytearray()
    counts = np.zeros(10, dtype=np.int64)
    full = np.zeros(10, dtype=np.int64)
    for term in terms:
        degree = np.array([0], dtype=np.int64)
        coeff = np.array([term['seed_weight']], dtype=np.int64)
        parity = np.array([0], dtype=np.int64)
        mult = np.array([1], dtype=np.int64)
        for i in term['groups']:
            block = groups[i]['records']
            w, d, p = np.array([r[1:] for r in block], dtype=np.int64).T
            signs = 1-2*((parity[:, None]*d) & 1)
            degree = (degree[:, None]+d).ravel()
            coeff = (coeff[:, None]*w*signs).ravel()
            parity = ((parity[:, None]+p) & 1).ravel()
            mult = (mult[:, None]*np.abs(w)).ravel()
        assert len(coeff) and degree.min() >= 0 and degree.max() <= 9
        assert not np.any(coeff == 0) and np.abs(coeff).max() < 32768
        assert np.all(((parity + degree) & 1) == 1)
        assert np.all(np.abs(coeff) == abs(term['seed_weight'])*mult)
        data = np.empty(len(coeff), dtype=DTYPE)
        data['degree'] = degree
        data['scaled'] = coeff
        term['offset'] = len(raw)//RECORD.size
        term['count'] = len(coeff)
        raw.extend(data.tobytes())
        counts += np.bincount(degree, minlength=10)
        for h in range(10):
            full[h] += mult[degree == h].sum()
    assert full.sum() == 20924487
    return raw, counts.tolist(), full.tolist()


def build(write=False):
    images = substitutions()
    controls = local_intertwining(images)
    sources = centered_level_36()
    groups, terms = make_groups(sources, images)
    raw, counts, full = coefficients(groups, terms)
    dictionary = dict(substitutions={a: sorted(poly.items()) for a, poly in images.items()},
                      groups=groups, terms=terms)
    index = json.dumps(dictionary, separators=(',', ':')).encode()
    result = dict(field_local_checks=controls, seed_terms=len(sources),
                  trace_groups=len(groups), group_records=sum(len(g['records']) for g in groups),
                  before_symmetry=full, stored_records=counts,
                  stored_total=sum(counts), signed_terms_before_symmetry=sum(full))
    for name, source in [('coherent-index', index), ('coherent-coefficients', raw)]:
        path = HERE / (name+'.gz')
        if write:
            with gzip.GzipFile(filename=str(path), mode='wb', compresslevel=6, mtime=0) as dest:
                dest.write(source)
        with gzip.open(path, 'rb') as archive:
            assert archive.read() == source
        result[name] = dict(bytes_uncompressed=len(source),
                            sha256_uncompressed=hashlib.sha256(source).hexdigest(),
                            bytes=path.stat().st_size,
                            sha256=hashlib.sha256(path.read_bytes()).hexdigest())
    return result


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    print(json.dumps(build(args.write), indent=2))
