"""Read the coherent level-36 tables by parsing all signed atoms backwards."""
from collections import Counter
from functools import cache
import gzip
import json
from math import prod, factorial

import numpy as np

from verify_20261213_colour_vacuum import BASE, ALG, ODD, EVEN, Y, H, centered_level_36

PAIRS = {(b, c): (a, q) for a in ODD.union(EVEN) for q, (b, c) in ALG.Q[a]}
assert len(PAIRS) == sum(len(ALG.Q[a]) for a in ODD.union(EVEN))


@cache
def parent(atom):
    # Contract from the right. The local sign compares a physical split
    # against odd endpoint deletion beside the left child.
    a, weight = atom[-1], 1
    for b in reversed(atom[:-1]):
        a, q = PAIRS[b, a]
        weight *= q if b in ODD else -q
    return a, weight


def verify_cuts(index):
    listed = {}
    for a, atoms in index['substitutions'].items():
        for tokens, w in atoms:
            atom = tuple(tokens[::2])
            assert tokens[1::2] == [H]*(len(atom)-1)
            assert atom not in listed and parent(atom) == (int(a), w)
            listed[atom] = int(a), w
    for a in ODD.union(EVEN):
        assert listed[a,] == (a,1)
    moves = 0
    for atom, (a, weight) in listed.items():
        # Every ordinary split at any site has its opposite h deletion.
        for i, letter in enumerate(atom):
            for q, (b, c) in ALG.Q[letter]:
                other = atom[:i]+(b,c)+atom[i+1:]
                assert listed[other] == (a, (q if b in ODD else -q)*weight)
                moves += 1
        # Every h deletion into y separates two complete shorter atoms.
        for i in range(1, len(atom)):
            b, u = listed[atom[:i]]
            c, v = listed[atom[i:]]
            original, q = PAIRS[b, c]
            assert original == a and weight == (q if b in ODD else -q)*u*v
    n = Counter(a for a,w in listed.values())
    assert moves == sum(len(atom)-1 for atom in listed)
    assert moves == sum(n[b]*n[c] for b,c in PAIRS)
    return listed, n, moves


def audit_group(group, listed, n):
    word, copies = tuple(group['word']), group['copies']
    allowed = [i for i in range(len(word)) if word[i:]+word[:i] == word]
    assert copies == 1 or sum(a in ODD for a in word)%2 == 0
    records, seen = [], set()
    for block, stored, degree, parity in group['records']:
        assert len(block) == copies
        weight, old_odd, odd_crossings, splits, h = 1, 0, 0, 0, 0
        types = []
        for trace in block:
            atom, atoms = [], []
            for field, flag in zip(trace[::2], trace[1::2], strict=True):
                atom.append(field)
                old_odd += int(field in ODD)
                splits += len(ALG.Q[field])
                if flag == Y:
                    atoms.append(tuple(atom))
                    atom = []
                else:
                    assert flag == H
                    h += 1
                    odd_crossings += old_odd
            assert not atom and tuple(listed[t][0] for t in atoms) == word
            weight *= prod(listed[t][1] for t in atoms)
            orbits = {tuple(atoms[k:]+atoms[:k]) for k in allowed}
            for k in allowed:
                assert sum(a in ODD for a in word[:k])*sum(
                    a in ODD for a in word[k:]) % 2 == 0
            types.append(min(orbits))
            weight *= len(orbits)
        key = tuple(sorted(types))
        assert key not in seen
        seen.add(key)
        weight *= factorial(copies)//prod(factorial(m) for m in Counter(key).values())
        assert h == degree and old_odd%2 == parity
        assert weight*(-1)**odd_crossings == stored
        records.append((weight, odd_crossings, old_odd, h, splits))
    assert sum(abs(r[0]) for r in records) == prod(n[a] for a in word)**copies
    return np.array(records, dtype=np.int64)


def audit():
    index = json.loads(gzip.decompress((BASE/'coherent-index.gz').read_bytes()))
    listed, n, moves = verify_cuts(index)
    groups = [audit_group(g, listed, n) for g in index['groups']]
    reference = centered_level_36()
    sizes, multiplicity, physical = np.zeros((3,10), dtype=np.int64)
    offset = 0
    with gzip.open(BASE/'coherent-coefficients.gz','rb') as stream:
        for source in index['terms']:
            words = tuple(tuple(index['groups'][i]['word'])
                          for i in source['groups'] for _ in range(index['groups'][i]['copies']))
            coefficient = -3*reference.pop(words)
            assert coefficient.denominator == 1 and sum(map(len,words)) == 9
            m = prod(len(groups[i]) for i in source['groups'])
            assert source['count'] == m and source['offset'] == offset
            offset += m
            raw = np.frombuffer(stream.read(3*m), dtype=[('h','u1'),('c','<i2')])
            # Recover each mixed-radix digit separately and count inversions
            # between all pairs of preceding physical fields and later h's.
            positions = np.arange(m, dtype=np.int64)
            h, signs, splits = np.zeros((3,m),dtype=np.int64)
            weights = np.ones(m,dtype=np.int64)
            odds = []
            for i in reversed(source['groups']):
                positions, idx = divmod(positions, len(groups[i]))
                w, r, parity, d, q = groups[i][idx].T
                weights *= w
                signs += r
                splits += q
                h += d
                odds.append((parity,d))
            for i, (p, _) in enumerate(odds):
                for _, d in odds[:i]:
                    signs += p*d
            assert np.array_equal(raw['h'], h)
            assert np.array_equal(raw['c'], int(coefficient)*weights*(1-2*(signs&1)))
            np.add.at(sizes, h, 1)
            np.add.at(multiplicity, h, np.abs(weights))
            np.add.at(physical, h, np.abs(weights)*splits)
        assert stream.read(1) == b'' and not reference
    deletions = multiplicity*np.arange(10)
    assert physical.tolist() == deletions[1:].tolist()+[0]
    return dict(parsed_atoms=len(listed), local_cuts=moves,
                trace_orbits=sum(map(len,groups)), stored_sizes=sizes.tolist(),
                number_of_signed_records=offset, before_stabilizers=multiplicity.tolist(),
                physical_splits=physical.tolist(), deletions_per_endpoint=deletions.tolist())


if __name__ == '__main__':
    print(json.dumps(audit(), indent=2))
