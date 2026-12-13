"""Replay the sl2 determinant sums by dense cubic tensors and independent slot permutations."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations,permutations,product
import json
from math import factorial,lcm,prod
from pathlib import Path
import sys

from flint import fmpz_mat
import numpy as np


HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'sl2'))
from insertion import terms,rooted


def sign(seq):
    return (-1)**sum(a>b for i,a in enumerate(seq) for b in seq[i+1:])


def contractions(th,root):
    """One integer tensor with all 3^11 external color assignments."""
    eps = np.zeros((3,)*3,dtype=np.int64)
    for p in permutations(range(3)):
        eps[p] = sign(p)
    @lru_cache(None)
    def pairings(v):
        if not v:
            return 1
        return sum(pairings(v[1:i]+v[i+1:]) for i in range(1,len(v)) if v[0]==v[i])
    hexagon = np.array([pairings(v) for v in product(range(3),repeat=6)],dtype=np.int64)
    operands = []
    external = 11
    for v in range(10):
        if v==root:
            continue
        ins = [i for i,e in enumerate(th.edges) if e[1]==v]
        outs = [i for i,e in enumerate(th.edges) if e[0]==v]
        if len(ins)+len(outs)==2:
            ins.append(external)
            external += 1
        operands.extend([eps,ins+outs])
    spokes = [i for i,e in enumerate(th.edges) if root in e]
    operands.extend([hexagon.reshape((3,)*6),spokes+list(range(external,22)),list(range(11,22))])
    tensor = np.einsum(*operands,optimize='greedy')
    assert tensor.shape==(3,)*11
    letters = np.transpose(tensor.nonzero())
    letters = letters[((letters==0).sum(axis=1)==3)&((letters==1).sum(axis=1)==3)]
    return letters,tensor[tuple(letters.T)]


def alternating(momenta):
    """Independent alternating sums inside the three external color classes."""
    block = (range(3),range(3,6),range(6,11))
    orders = np.array([a+b+c for a,b,c in product(*(permutations(g) for g in block))])
    parity = np.array([sign(tuple(g)) for g in orders],dtype=np.int64)
    @lru_cache(None)
    def values(slots):
        return np.asarray([determinants[tuple(row)] for row in orders[:,slots]],dtype=np.int64)
    determinants = {}
    for selected in combinations(range(11),5):
        value = int(fmpz_mat([momenta[i] for i in selected]).det())
        determinants.update((s,value*sign(s)) for s in permutations(selected))
    assert max(map(abs,determinants.values()))**3*len(orders)<2**62
    @lru_cache(None)
    def evaluate(key):
        vectors = []
        for j in range(3):
            slots = tuple(k for k in range(11) if key & (1<<(3*k+j)))
            assert len(slots)==5
            vectors.append(values(slots))
        return int(np.sum(parity*vectors[0]*vectors[1]*vectors[2]))
    return evaluate


def coefficient(th,root,aut,evaluate):
    contributions = terms(th,root)
    den = lcm(*(c.denominator for c in contributions.values()))
    letters,values = contractions(th,root)
    assert sum(map(abs,map(int,values)))*sum(abs(int(c*den)) for c in contributions.values())<2**62
    grouped = Counter()
    for sets,c in contributions.items():
        mask = np.zeros(11,dtype=np.int64)
        for j,s in enumerate(sets):
            mask[list(s)] += 1<<j
        # Sort by color first, then by incidence in the three *ordered* minors.
        # Every exchange acts on the exterior slots and on each shared minor.
        labels = 8*letters+mask
        order = np.argsort(labels,axis=1,kind='stable')
        packed = mask[order] @ (8**np.arange(11))
        weights = values.copy()
        for i,j in combinations(range(11),2):
            if int(mask[i]&mask[j]).bit_count()%2==0:
                weights *= np.sign(labels[:,j]-labels[:,i])
        unique,classes = np.unique(packed,return_inverse=True)
        sums = np.zeros(len(unique),dtype=np.int64)
        np.add.at(sums,classes,weights)
        for i in sums.nonzero()[0]:
            grouped[int(unique[i])] += int(sums[i])*int(c*den)
    count = sum(1 for e in th.edges if root in e)
    num = sum(c*evaluate(key) for key,c in grouped.items() if c)
    return Fraction(num,den*aut*factorial(6-count))


if __name__=='__main__':
    record = json.loads((HERE.parent/'sl2'/'insertion.json').read_text())
    evaluate = alternating(record['momenta'])
    total = Fraction()
    for (th,r,orbit,aut),expected in zip(rooted(),record['graphs'],strict=True):
        value = coefficient(th,r,aut,evaluate)
        assert value==Fraction(expected['unit_pairing_insertion']), (th.pqr,r,value,expected)
        total += value
        print(th.pqr,r,value,flush=True)
    assert total/15 == Fraction(record['Q0_O3'])
    print('Q0 O3',total/15)
