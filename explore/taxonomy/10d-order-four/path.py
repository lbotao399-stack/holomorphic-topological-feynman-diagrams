"""Exact path integrals with or without a six-flag insertion on C^5."""
from fractions import Fraction as Q
from functools import cache
from math import factorial,prod
from random import Random
from flint import fmpz_mat,fmpz_mpoly_ctx

zero=(0,)*5


def add(*cols):
    return tuple(sum(row) for row in zip(*cols,strict=True))


def sub(u,v):
    return tuple(x-y for x,y in zip(u,v,strict=True))


def scale(a,v):
    return tuple(a*x for x in v)


def det(*rows):
    return int(fmpz_mat(rows).det())


@cache
def beta(p):
    """Five-way Dirichlet and beta with the fourth power of 1-eta."""
    x,y,u,v,w,e,f=map(int,p)
    nums=prod(factorial(t) for t in (x,y,u,v,w,e,f+4))
    return Q(nums,factorial(4+x+y+u+v+w)*factorial(5+e+f))


def sample(number,seed=2054):
    rng=Random(seed)
    return tuple(tuple(rng.randint(-2,2) for _ in range(5)) for j in range(number))


class Path:
    """Input along the path on S. Left-to-right input ghosts D are in reverse path order."""

    def __init__(self,order,p,heavy=None):
        self.n=n=order
        self.h=heavy
        self.m=m=4*n
        assert n>=1 and (heavy is None or 0<=heavy<=m)
        self.context=c=fmpz_mpoly_ctx.get(tuple(f'f{i}' for i in range(7*n)))
        self.one,self.zero=c.constant(1),c.constant(0)
        gen=c.gens()
        self.x=[None]+[gen[i:i+5] for i in range(0,7*n,7)]
        self.eta=[self.zero]+list(gen[5::7])
        self.zeta=[self.one]+list(gen[6::7])
        self.slots=[]
        L=[]
        offset=0
        running=zero
        for i in range(m+1):
            count=int(i%4!=0 or i in (0,m))+3*int(i==heavy)
            self.slots.append(p[offset:offset+count])
            assert len(self.slots[-1])==count
            offset+=count
            running=add(running,*self.slots[-1])
            L.append(running)
        assert offset==len(p)
        self.L=L
        self.B=[zero]
        self.mix=[{}]
        for r in range(1,n+1):
            x=self.x[r]
            prev={k:x[0]*b for k,b in self.mix[-1].items()}
            prev.update({4*r-4+i:x[i+1] for i in range(4)})
            self.mix.append(prev)
            self.B.append(add(*(scale(b,L[k]) for k,b in prev.items())))
        Z=[zero]+[None]*n+[L[-1]]
        for r in range(n,0,-1):
            Z[r]=add(scale(self.zeta[r],self.B[r]),scale(self.eta[r],Z[r+1]))
        self.spokes=tuple(sub(Z[r+1],Z[r]) for r in range(n+1))
        self.lines=tuple(sub(L[i],Z[i//4+1]) for i in range(m))
        self.factors=tuple(self.block(r) for r in range(1,n+1))

    def block(self,r):
        # B_r in any B_s with s>r is killed by multilinearity.
        points=self.L[4*r-4:4*r]
        def value(j):
            p=points+[self.L[j]]
            d=det(*p)
            return self.one*d+sum(b*(det(*(sub(x,self.L[i]) for x in p))-d)
                                  for i,b in self.mix[r-1].items())
        result=value(self.m)
        for s in range(self.n,r,-1):
            part=sum(b*value(j) for j,b in self.mix[s].items() if j>=4*r)
            result=self.eta[s]*result+self.zeta[s]*part
        return result

    def insertion(self):
        h=self.h
        s=self.slots[h]
        if h==0:
            return sum(self.lines[0][j]*(-det(*s,e)) for j,e in enumerate(units))
        if h==self.m or h%4:
            return sum(self.lines[h-1][j]*det(e,*s) for j,e in enumerate(units))
        return -sum(self.lines[h-1][j]*self.lines[h][k]*det(e,*s,f)
                    for j,e in enumerate(units) for k,f in enumerate(units) if j!=k)

    def integral(self,word=()):
        # Word indexes D first in directed-cycle order, starting at zero.
        factors=list(self.factors)
        if self.h is not None:
            factors.append(self.insertion())
        factors.extend(self.spokes[self.n-j][a] for j,a in word)
        poly=prod(sorted(factors,key=len),start=self.one)
        total=Q()
        for powers,c in poly.terms():
            total+=int(c)*prod(beta(powers[i:i+7]) for i in range(0,7*self.n,7))
        return total,len(poly)

    def matrix(self,word=()):
        result,_=self.integral(word)
        base=(-1)**(self.n*(self.n+1)//2)
        if self.h is None:
            return -base*result
        # Coefficient of N in the dressed answer.
        return base*(-1)**(self.h+(self.h+3)//4)*result/120


units=tuple(tuple(int(i==j) for j in range(5)) for i in range(5))


def first(tree):
    """Push all first input currents through both independent recursions."""
    assert tree.h is None
    n,m=tree.n,tree.m
    poly=prod(sorted(tree.factors,key=len))
    # Each block has degree at most n-1 in the barycentrics, and the
    # same for the interval powers before the fourth power in beta.
    unit=prod(factorial(n+j) for j in (4,5))
    denominator=unit**n
    bare=0
    result=[[0]*5 for i in range(n+1)]
    for p,c in poly.terms():
        blocks=[tuple(map(int,p[i:i+7])) for i in range(0,7*n,7)]
        t=prod(beta(b) for b in blocks)
        factor=int(c)*t.numerator
        den=t.denominator
        bare+=factor*(denominator//den)
        B,bd=[zero],1
        for r,block in enumerate(blocks):
            w=block[:5]
            b=sum(w)+5
            point=add(scale(w[0]+1,B[-1]),
                      *(scale(bd*(w[i+1]+1),tree.L[4*r+i]) for i in range(4)))
            bd*=b
            B.append(point)
        Z=[zero]+[None]*n+[scale(bd,tree.L[-1])]
        for r in range(n,0,-1):
            x,y,u,v,w,e,f=blocks[r-1]
            Z[r]=add(scale(f+5,B[r]),scale(e+1,Z[r+1]))
            Z[r+1]=scale(e+f+6,Z[r+1])
            for j in range(r+2,n+2):
                Z[j]=scale(e+f+6,Z[j])
            if r>1:
                B[r-1]=scale((5+x+y+u+v+w)*(e+f+6),B[r-1])
                for j in range(r-2,0,-1):
                    B[j]=scale((5+x+y+u+v+w)*(e+f+6),B[j])
            bd*=e+f+6
        assert denominator%(bd*den)==0
        factor*=denominator//(bd*den)
        for j in range(n+1):
            for i,x in enumerate(sub(Z[j+1],Z[j])):
                result[n-j][i]+=x*factor
    sign=-(-1)**(n*(n+1)//2)
    return (Q(sign*bare,denominator),
            [[Q(sign*x,denominator) for x in row] for row in result],len(poly))
