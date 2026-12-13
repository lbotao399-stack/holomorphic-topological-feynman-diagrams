"""All incoming rank-two endpoint weights at one and two flavours over the rationals."""
from collections import defaultdict
from fractions import Fraction
from itertools import permutations, combinations_with_replacement
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent / 'threshold-quantum'))
import su2lib as S

alg = S.ALG
free = S.uN_q0.MultiTraceSector(alg, (0,0,0,0,0))
physical = S.uN_q0.Evaluator(alg,2,special=False)


def monomials(weight, length):
    all_words = set()
    for multiset in S.multisets((*weight,0,0),length):
        for perm in set(permutations(multiset)):
            for cuts in range(1 << (length-1)):
                start, factors = 0, []
                for end in range(1,length+1):
                    if end == length or (cuts & (1 << (end-1))):
                        sign, word = alg.canon_cyclic(perm[start:end])
                        if not sign:
                            break
                        factors.append(word)
                        start = end
                else:
                    sign, sorted_words = S.uN_q0.sort_sign_gens(factors,alg)
                    if sign:
                        all_words.add(sorted_words)
    return sorted(all_words)


def axpy(a, scalar, b):
    for k,v in b.items():
        c = a.get(k,0) + scalar*v
        if c:
            a[k] = c
        else:
            a.pop(k,None)


def eliminate(cols):
    pivots = {}
    null = []
    for i,col in enumerate(cols):
        v = dict(col)
        w = {i:1}
        while v:
            p = min(v)
            if p not in pivots:
                pivots[p] = v,w
                break
            a,b = pivots[p]
            factor = -Fraction(v[p],a[p])
            axpy(v, factor, a)
            axpy(w, factor, b)
        else:
            null.append(w)
    return list(pivots), null


def linear(columns, coefs):
    result = {}
    for j,a in coefs.items():
        axpy(result,a,columns[j])
    return result


def evaluate(words):
    out = {}
    for w,c in words.items():
        axpy(out,c,physical.mono(w))
    return out


def compare(weight,length):
    mons = monomials(weight,length)
    entries = [physical.mono(m) for m in mons]
    boundary = [free.Q_mono(m) for m in mons]
    outgoing = [evaluate(d) for d in boundary]
    dim = len(eliminate(entries)[0])
    rank = len(eliminate(outgoing)[0])
    pivots,kernel = eliminate(boundary)
    images = []
    for c in kernel:
        assert not linear(boundary,c)
        images.append(linear(entries,c))
    reached = len(eliminate(images)[0])
    print(weight,length,len(mons),len(pivots),dim,rank,reached,file=sys.stderr)
    assert dim-rank == reached
    return dict(weight=weight,length=length,free=len(mons),rank_free=len(pivots),
                physical=dim,rank_physical=rank,lifted_cycles=reached,
                basis_sha256=sha256(str(mons).encode()).hexdigest())


if __name__ == '__main__':
    data = [compare((a,b,c),2*r) for r in (2,3)
            for c,b,a in combinations_with_replacement(range(2*r+1),3)
            if a+b+c == r*(2+r)]
    result = json.dumps(data,indent=2)+'\n'
    if sys.argv[1:] == ['--emit']:
        print(result,end='')
    else:
        assert (HERE/'endpoint.json').read_text() == result
