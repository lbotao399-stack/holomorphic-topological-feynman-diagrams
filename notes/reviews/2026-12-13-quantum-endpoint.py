"""Independent zero-jet GL(2) endpoint check with explicit closed free preimages."""
from collections import Counter,defaultdict
from functools import cache
from itertools import chain,combinations_with_replacement,permutations,product
from math import gcd
from pathlib import Path
import json
import sys

from flint import fmpz_mat as Mat


HERE = Path(__file__).resolve().parent
PRODUCER = HERE.parents[1]/'explore/twisted-holography-N4/finiteN_k2/quantum-brane/endpoint.json'
# Bit masks for the three odd coordinates. Letters with two bits are odd.
ODD = {3,5,6}
# On 12,13,23 use [1,2], [1,3], [2,3]. On 123 use the negative alternating sum.
BRACKETS = {3:((1,2,1),),5:((1,4,1),),6:((2,4,1),),
            7:((1,6,-1),(2,5,1),(4,3,-1))}


def require(test,msg):
    if not test:
        raise ArithmeticError(msg)


def split(x):
    for u,v,s in BRACKETS.get(x,()):
        yield u,v,s
        yield v,u,-s


def parity(w):
    return sum(x in ODD for x in w)%2


def sort_with_sign(tokens,odd):
    a = [x for x in tokens if odd(x)]
    if len(a)!=len(set(a)):
        return 0,()
    inversions = sum(x>y for i,x in enumerate(a) for y in a[i+1:])
    return (-1)**inversions,tuple(sorted(tokens))


@cache
def necklace(w):
    signs = defaultdict(set)
    for i in range(len(w)):
        signs[w[i:]+w[:i]].add((-1)**(parity(w[:i])*parity(w[i:])))
    first = min(signs)
    if len(signs[first])>1:
        return 0,()
    return next(iter(signs[first])),first


def canonical(words):
    sign,tokens = 1,[]
    for word in words:
        c,x = necklace(word)
        if not c:
            return 0,()
        sign *= c
        tokens.append(x)
    c,key = sort_with_sign(tokens,parity)
    return c*sign,key


def cycle_orders(n):
    for p in permutations(range(n)):
        chosen = set()
        factors = []
        for i in range(n):
            if i not in chosen:
                row = []
                while i not in chosen:
                    chosen.add(i)
                    row.append(i)
                    i = p[i]
                factors.append(tuple(row))
        yield tuple(factors)


def basis(w,n):
    # Distinct labels on each occurrence. An index contraction is a permutation.
    vectors = []
    for labels in combinations_with_replacement(range(1,8),n):
        if tuple(sum(x>>j&1 for x in labels) for j in range(3))==w:
            vectors.append(labels)
    out = set()
    for cycles in cycle_orders(n):
        for labels in vectors:
            c,word = canonical(tuple(tuple(labels[j] for j in row) for row in cycles))
            if c:
                out.add(word)
    return sorted(out)


def free_d(words):
    answer = Counter()
    sign = 1
    for a,w in enumerate(words):
        for i,x in enumerate(w):
            for u,v,s in split(x):
                new = w[:i]+(u,v)+w[i+1:]
                c,key = canonical(words[:a]+(new,)+words[a+1:])
                if c:
                    answer[key] += c*s*sign
            if x in ODD:
                sign *= -1
    return {x:c for x,c in answer.items() if c}


def entry(tokens):
    return sort_with_sign(tokens,lambda x:x[0] in ODD)


@cache
def evaluate(words):
    labels = tuple(chain.from_iterable(words))
    n = len(labels)
    successors = list(range(1,n+1))
    a = 0
    for w in words:
        successors[a+len(w)-1] = a
        a += len(w)
    answer = Counter()
    for colours in product(range(2),repeat=n):
        sign,row = entry([(x,colours[i],colours[successors[i]]) for i,x in enumerate(labels)])
        if sign:
            answer[row] += sign
    return {x:c for x,c in answer.items() if c}


def matrix_d(poly):
    # Apply the matrix commutators on entries, before any invariant reduction.
    out = Counter()
    for symbols,coeff in poly.items():
        sign = 1
        for i,(x,a,b) in enumerate(symbols):
            for u,v,s in split(x):
                for j in range(2):
                    pair = ((u,a,j),(v,j,b))
                    c,key = entry(symbols[:i]+pair+symbols[i+1:])
                    if c:
                        out[key] += c*coeff*s*sign
            if x in ODD:
                sign *= -1
    return {x:c for x,c in out.items() if c}


def linear(pairs):
    answer = Counter()
    for column,a in pairs:
        if a:
            for key,c in column.items():
                answer[key] += c*a
    return {x:c for x,c in answer.items() if c}


def gram(columns):
    rows = defaultdict(list)
    for i,col in enumerate(columns):
        for key,c in col.items():
            rows[key].append((i,c))
    n = len(columns)
    mat = [[0]*n for _ in range(n)]
    for row in rows.values():
        for i,c in row:
            for j,d in row:
                mat[i][j] += c*d
    return Mat(mat)


def independent(columns):
    matrix,den,rank = gram(columns).rref()
    return [next(j for j in range(matrix.ncols()) if matrix[i,j]) for i in range(rank)]


def human(words):
    return ' '.join('.'.join(''.join(str(i+1) for i in range(3) if x>>i&1)
                             for x in w) for w in words)


def verify(w,n):
    mons = basis(w,n)
    images = [evaluate(x) for x in mons]
    df = [free_d(x) for x in mons]
    outgoing = [matrix_d(x) for x in images]
    for derivative,physical in zip(df,outgoing,strict=True):
        require(linear((evaluate(y),c) for y,c in derivative.items())==physical,'Commutation')
    A,B,C = map(gram,(df,images,outgoing))
    free,physical,rank = A.rank(),B.rank(),C.rank()
    require((B+C).rank()==physical,'Trace relations')
    require((A+B).rank()==free+physical-rank,'Lift rank')
    K,num = A.nullspace()
    require(num==len(mons)-free,'Free nullity')
    lifts,physical_lifts = [],[]
    for j in range(num):
        v = [int(K[i,j]) for i in range(len(mons))]
        d = gcd(*v)
        v = [c//d for c in v]
        require(not linear(zip(df,v)),'Free closure')
        ev = linear(zip(images,v))
        require(not matrix_d(ev),'Physical closure')
        lifts.append([[c,human(x)] for c,x in zip(v,mons) if c])
        physical_lifts.append(ev)
    indices = independent(physical_lifts) if num else []
    require(len(indices)==physical-rank,'Spanning cycles')
    return dict(weight=list(w),length=n,free=len(mons),rank_free=free,physical=physical,
                rank_physical=rank,lifted_cycles=len(indices),closed_preimages=[lifts[i] for i in indices])


def audit():
    data = []
    for r in (2,3,4):
        for w in product(range(2*r,-1,-1),repeat=3):
            if sum(w)!=r*(2+r) or tuple(sorted(w,reverse=True))!=w:
                continue
            row = verify(w,2*r)
            data.append(row)
            print(r,w,row['free'],row['physical'],row['lifted_cycles'],file=sys.stderr,flush=True)
    producer = json.loads(PRODUCER.read_text())
    require(len(producer)==7 and len(data)==8,'Weight count')
    for r in producer:
        row, = [u for u in data if u['weight']==r['weight']]
        require(all(row[k]==v for k,v in r.items() if k!='basis_sha256'),'Producer rank check')
    return data


if __name__=='__main__':
    output = json.dumps(audit(),separators=(',',':'))+'\n'
    if sys.argv[1:]==['--emit']:
        print(output,end='')
    else:
        require(output==Path(__file__).with_suffix('.json').read_text(),'Endpoint receipt')
        print('All endpoint ranks and explicit free lifts pass.')
