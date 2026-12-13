"""Pure vector restrictions at zero determinant exponent, exact integer minors."""
from itertools import permutations, product, combinations
from math import factorial, prod
from functools import cache
from random import Random
from collections import defaultdict
import json

def sig(p):
    return (-1)**sum(i>j for i,j in combinations(p,2))


def dim(n):
    total=0
    for p in permutations(range(n)):
        left=set(p)
        lengths=[]
        while left:
            i=next(iter(left))
            k=0
            while i in left:
                left.remove(i)
                i=p[i]
                k+=1
            lengths.append(k)
        total+=sig(p)*prod(sum(j for j in lengths if k%j==0)-2 for k in lengths)
    assert total%factorial(n)==0
    return total//factorial(n)


@cache
def maps(n):
    out=[]
    seen=set()
    perms=[(p,sig(p)) for p in permutations(range(n))]
    for f in product(*[(tuple(j for j in range(n) if j!=i)) for i in range(n)]):
        if f in seen:
            continue
        alt=defaultdict(int)
        for p,sgn in perms:
            g=[0]*n
            for i,j in enumerate(f):
                g[p[i]]=p[j]
            alt[tuple(g)]+=sgn
        seen.update(alt)
        terms=tuple((k,v) for k,v in alt.items() if v)
        if terms:
            out.append(terms)
    return out

def point(n,r):
    p=[[r.randrange(-2,3) for j in range(5)] for i in range(n-1)]
    p.append([-sum(a) for a in zip(*p)])
    u=[]
    for q in p:
        a=[r.randrange(-3,4) for j in range(5)]
        i=max(range(5),key=lambda j:abs(q[j]))
        v=[x*q[i] for x in a]
        v[i]-=sum(x*y for x,y in zip(q,a))
        u.append(v)
    return [[sum(x*y for x,y in zip(a,b)) for b in p] for a in u]

def evals(m):
    return [sum(s*prod(m[i][j] for i,j in enumerate(f)) for f,s in orbit)
            for orbit in maps(len(m))]

def differential(m):
    n=len(m)
    row=[0]*len(maps(n-1))
    for i,j in combinations(range(n),2):
        rest=[a for a in range(n) if a not in [i,j]]
        q=[[0]+[m[i][j]*m[j][k]-m[j][i]*m[i][k] for k in rest]]
        q+=[[m[k][i]+m[k][j]]+[m[k][l] for l in rest] for k in rest]
        row=[x+(-1)**(i+j)*y for x,y in zip(row,evals(q))]
    return row


def main():
    dims=[dim(j) for j in range(2,7)]
    assert dims==[0,1,0,2,3]
    r=Random(1701)
    rows=[]
    for n in [5,6]:
        cols=n-4
        test=[point(n+1,r) for _ in range(5)]
        matrix=[differential(m)[:cols] for m in test]
        for a,m in enumerate(test):
            assert all(m[i][i]==sum(m[i])==0 for i in range(n+1))
            if cols==1:
                if matrix[a][0]:
                    selected=[a]
                    det=matrix[a][0]
                    break
            elif a:
                for b in range(a):
                    det=matrix[b][0]*matrix[a][1]-matrix[a][0]*matrix[b][1]
                    if det:
                        selected=[b,a]
                        break
                if det:
                    break
        assert det
        rows.append(dict(arity=n,representatives=[t[0][0] for t in maps(n)[:cols]],
                         pairings=[test[j] for j in selected],matrix=[matrix[j] for j in selected],
                         determinant=det))
    print(json.dumps(dict(dimensions_2_through_6=dims,tests=rows),indent=2))


if __name__=='__main__':
    main()
