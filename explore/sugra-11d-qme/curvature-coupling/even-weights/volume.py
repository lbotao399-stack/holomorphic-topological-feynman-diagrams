"""Absolute potential central insertion, exterior identity and relative profiles."""
import json
import sympy as s
from collections import Counter
from itertools import permutations,combinations,combinations_with_replacement
from functools import cache

def wt(plus, minus=()):
    return tuple(plus.count(k)-minus.count(k) for k in range(5))

def vectors(d):
    a=Counter(wt(t,(i,)) for t in combinations_with_replacement(range(5),d) for i in range(5))
    a.subtract(wt(t) for t in combinations_with_replacement(range(5),d-1))
    return +a

def add(x,y):
    return tuple(a+b for a,b in zip(x,y))


def tensor(M,N):
    out=Counter()
    for x,a in M.items():
        for y,b in N.items():
            out[add(x,y)]+=a*b
    return out


R=tuple(vectors(2).items())
assert sum(c for _,c in R)==70
@cache
def mult(n,w):
    if n==0:
        return int(not any(w))
    if sum(min(k,0) for k in w)<-n or w[-1]>2*n:
        return 0
    value=0
    for j in range(1,n+1):
        for u,c in R:
            value+=(-1)**(j-1)*c*mult(n-j,tuple(sorted(a-j*b for a,b in zip(w,u))))
    assert value>=0 and value%n==0
    return value//n

def dimension(n,M):
    totals=Counter()
    for p in permutations(range(5)):
        sign=(-1)**sum(x>y for x,y in combinations(p,2))
        for t,s in M.items():
            totals[tuple(sorted(3+x-i-t[i] for i,x in enumerate(p)))]+=sign*s
    return sum(s*mult(n,t) for t,s in totals.items() if s)

def weights():
    F=Counter(wt(t) for t in combinations(range(5),2))
    f2=Counter(add(x,y) for x,y in combinations_with_replacement(F,2))
    four=Counter(wt(t) for t in combinations(range(5),4))
    f1=tensor(F,Counter(wt((i,)) for i in range(5)))
    f1.subtract(wt(t) for t in combinations(range(5),3))
    profiles=[(11,f2),(11,four),(9,tensor(vectors(3),f2)),(10,tensor(f1,F))]
    return [dimension(*p) for p in profiles]


def exterior_check():
    def sign(p):
        return (-1)**sum(i>j for i,j in combinations(p,2))
    F = s.zeros(5)
    for i,j in combinations(range(5),2):
        F[i,j] = s.Symbol(f'f{i}{j}')
        F[j,i] = -F[i,j]
    kappa = {(i,j):F[i,j] for i,j in combinations(range(5),2)}
    square = Counter()
    for a,u in kappa.items():
        for b,v in kappa.items():
            if not set(a)&set(b):
                square[tuple(sorted(a+b))]+=sign(a+b)*u*v
    vector = s.zeros(5,1)
    for p in permutations(range(5)):
        i,j,k,l,m = p
        vector[i]+=sign(p)*F[j,k]*F[l,m]/8
    for i in range(5):
        rest = tuple(j for j in range(5) if j!=i)
        assert s.expand(2*(-1)**i*vector[i]-square[rest])==0
    assert all(s.expand(z)==0 for z in F*vector)
    return dict(kappa_square_components=len(square),annihilation_rows=F.rows)


def profiles():
    # At degree q, weight w and determinant exponent k the total Taylor order
    # on X and F is 5*k+q-3*w. X constants are exterior and linear X omitted.
    def candidates(q,w,k):
        for constants in range(6):
            positive = q-w-constants
            surplus = 5*k+q-3*w-2*positive
            if surplus>=0:
                yield (constants,positive,surplus)
    target = list(candidates(18,2,2))
    source = list(candidates(17,2,2))
    assert target==[(5,11,0)] and source==[(5,10,1)]
    assert list(candidates(17,0,1))==[]
    dims = weights()
    assert dims==[4023,637,21022,8533]
    return dict(target=target,source=source,target_dimension=dims[0],
                exterior_four_target=dims[1],other_target=dims[0]-dims[1],
                incoming_dimensions=dims[2:])


def slopes():
    # For the unit-coupling lift the central slot adds one potential.
    pairs=[(w,(w+1)//2) for w in range(1,16,2)]
    for w,j in pairs:
        assert 2*j==w+1
        assert 2*(j+1)==w+3
        assert 5*(w+3)//2-5*(w+1)//2==5
        assert (10*(3+w)//2-5*w)==15
        assert (10*(3+w)//2-5*(w+1))==10
    return pairs


if __name__=='__main__':
    print(json.dumps(dict(exterior=exterior_check(),powers=slopes(),relative=profiles()),indent=2))
