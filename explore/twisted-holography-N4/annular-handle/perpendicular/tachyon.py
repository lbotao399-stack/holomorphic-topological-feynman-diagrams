"""Check the mixed Gaussian transfer using the actual Koszul maps."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import permutations,product
from math import factorial,prod
import json


def toggle(mask, i, add):
    if bool(mask & (1<<i))==add:return 0,0
    return mask^(1<<i), (-1)**((mask & ((1<<i)-1)).bit_count())


def apply(p, op):
    out=defaultdict(int)
    for (powers,mask,word),v in p.items():
        tot=sum(powers)+mask.bit_count()
        for i in range(3):
            m,s=toggle(mask,i,op=='h')
            if not s:continue
            a=list(powers)
            w=word
            if op=='d':
                a[i]+=1
            elif op=='h':
                if not a[i]:continue
                s*=Q(a[i],tot)
                a[i]-=1
            else:
                assert op=='negative_gamma'
                w=(i,)+w
                s=-s
            out[tuple(a),m,w]+=s*v
    return {k:v for k,v in out.items() if v}


def transfer(a):
    y={(a,0,()):1}
    for _ in range(sum(a)):
        y=apply(apply(y,'h'),'negative_gamma')
    n=sum(a)
    denominator=factorial(n)//prod(factorial(i) for i in a)
    assert len(y)==denominator
    for (powers,mask,w),v in y.items():
        assert mask==sum(powers)==0
        assert tuple(w.count(k) for k in range(3))==a
        assert v==Q((-1)**n,denominator)
    return {w:v for (_,_,w),v in y.items()}


def homotopies(upto):
    count=terms=plane=mon=0
    for a in product(range(upto+1),repeat=3):
        if sum(a)>upto:continue
        for mask in range(8):
            p={(a,mask,()):1}
            assert not apply(apply(p,'h'),'h') and not apply(apply(p,'d'),'d')
            tot=defaultdict(int)
            for x,y in [('d','h'),('h','d')]:
                for k,c in apply(apply(p,x),y).items():tot[k]+=c
            assert {k:v for k,v in tot.items() if v}==(p if sum(a)+mask else {})
            count+=1
        w=transfer(a)
        if a[2]==0:plane+=len(w)
        terms+=len(w)
        mon+=1
    return count,mon,terms,plane


def mul(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


def add(a,b,f=1):
    return [[x+f*y for x,y in zip(r,s)] for r,s in zip(a,b)]


def comm(a,b):
    return add(mul(a,b),mul(b,a),-1)


def sgn(t):
    return (-1)**sum(a>b for i,a in enumerate(t) for b in t[i+1:])


def det(M):
    return sum(sgn(t)*prod(M[i][j] for i,j in enumerate(t)) for t in permutations(range(len(M))))


def exponential(M):
    n=len(M)
    # Independent exterior coefficients in exp(sum_{ij} b_i M_ij p_j).
    term={():1}
    for d in range(n):
        new=defaultdict(int)
        for w,v in term.items():
            for i,j in product(range(n),repeat=2):
                if i in w or j+n in w:continue
                nxt=w+(i,n+j)
                new[tuple(sorted(nxt))]+=Q(sgn(nxt)*v*M[i][j],d+1)
        term=new
    return (-1)**(n*(n-1)//2)*term[tuple(range(2*n))]


def example():
    G=[[[0,1],[0,0]], [[0,0],[1,0]]]
    tags={(0,0,0):[[2,1],[-1,3]], (1,0,0):[[1,2],[1,0]], (0,1,0):[[1,0],[1,1]],
          (1,1,0):[[2,-1],[0,3]], (2,1,0):[[0,1],[1,2]]}
    identity=[[1,0],[0,1]]
    zeros=[[0]*4 for _ in range(4)]
    def matrix(fixed=False,direction=None):
        result=zeros
        for a,m in tags.items():
            words={tuple(i for i,d in enumerate(a) for _ in range(d)):(-1)**sum(a)} if fixed else transfer(a)
            for w,v in words.items():
                p=identity
                y=[[0,0],[0,0]]
                for i in w:
                    if direction is not None:
                        y=add(mul(y,G[i]),mul(p,comm(direction,G[i])))
                    p=mul(p,G[i])
                u=y if direction is not None else p
                result=add(result,[[m[j//2][i//2]*u[i%2][j%2] for j in range(4)] for i in range(4)],v)
        return result
    M=matrix()
    for h,k in product(range(2),repeat=2):
        E=[[int(i==h and j==k) for j in range(2)] for i in range(2)]
        T=[[E[i%2][j%2] if i//2==j//2 else 0 for j in range(4)] for i in range(4)]
        assert matrix(direction=E)==comm(T,M)
    assert det(M)==exponential(M)!=det(matrix(True))
    return dict(mass=[[str(x) for x in row] for row in M],determinant=str(det(M)),
                ordered_control=str(det(matrix(True))),gauge_units=4)


if __name__=='__main__':
    c,m,n,p=homotopies(8)
    print(json.dumps(dict(homotopies=c,monomials=m,words=n,plane=p,
                          noncommuting=example()),indent=2,sort_keys=True))
