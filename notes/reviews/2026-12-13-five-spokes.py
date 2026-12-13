"""An independent directed trace evaluation by convex endpoints."""
from collections import defaultdict
from fractions import Fraction
from math import factorial, prod, comb
from itertools import combinations, permutations
from random import Random
from functools import cache
import json


def det(points):
    a = [[x-y for x,y in zip(v,points[0])] for v in points[1:]]
    d = 1
    for c in range(5):
        j = next((j for j in range(c,5) if a[j][c]),None)
        if j is None:
            return 0
        if j!=c:
            a[c],a[j] = a[j],[-x for x in a[c]]
        for i in range(c+1,5):
            for j in range(c+1,5):
                z,t = divmod(a[i][j]*a[c][c]-a[i][c]*a[c][j],d)
                assert not t
                a[i][j] = z
        d = a[c][c]
    return d


def path(n,p,h):
    assert 1 <= n <= 8  # four bits per exponent
    L = [ (0,)*5 ]
    t = iter(p)
    for i in range(4*n+1):
        waves = [next(t) for _ in range(int(i in (0,4*n) or i%4!=0)+3*int(i==h))]
        if i==h:
            flags = waves
        L.append(tuple(map(sum,zip(L[-1],*waves))))
    if h is None:
        flags=[]
    assert next(t,None) is None
    def digit(i,j):
        return 1 << (4*(7*(i-1)+j))
    def B(r,lo):
        m = 0
        for j in range(r,lo,-1):
            for l in range(1,5):
                yield 4*(j-1)+l, m+digit(j,l)
            m+=digit(j,0)
        if lo==0:
            yield 0,m
    def Z(r):
        m=0
        for j in range(r+1,n+1):
            for k,h in B(j,r):
                yield k,h+m+digit(j,6)
            m+=digit(j,5)
        yield 4*n+1,m
    poly = {0:1}
    counts = []
    for r in range(1,n+1):
        a = L[4*r-3:4*r+1]
        factors = {}
        for i,u in B(r-1,0):
            for j,v in Z(r):
                c = det([L[i],*a,L[j]])
                if c:
                    assert u+v not in factors
                    factors[u+v]=c
        temp = defaultdict(int)
        for key,x in factors.items():
            for q,y in poly.items():
                temp[key+q]+=x*y
        poly = {k:c for k,c in temp.items() if c}
        counts.append((len(factors),len(poly)))
    return L,poly,counts,flags


def test(n,points,h=None):
    L,poly,counts,flags = path(n,points,h)
    radix = 1<<28
    @cache
    def block(j,t):
        x = [1+(t>>(4*i))%16 for i in range(7)]
        x[6]+=4
        mass = Fraction(prod(factorial(k-1) for k in x),
                        factorial(sum(x[:5])-1)*factorial(sum(x[5:])-1))
        y = sum(x[:5])
        z = [sum(b[i]*k for b,k in zip(L[4*j+1:4*j+5],x[1:5])) for i in range(5)]
        return mass,x[0],y,z,x[5],x[6]
    total = Fraction()
    integrated = [[Fraction() for _ in range(5)] for _ in range(n+2)]
    for t,c in poly.items():
        B = [0]*5
        A = 1
        states = []
        for j in range(n):
            mass,x,y,z,v,w = block(j,t%radix)
            t//=radix
            c*=mass
            B = [x*a+A*b for a,b in zip(B,z)]
            A *= y
            states.append((B,A,v,w))
        assert t==0
        total+=c
        R,X = L[-1],1
        moments = []
        for j in reversed(range(n+1)):
            if h is None:
                for i in range(5):
                    integrated[j+1][i] += c*R[i]/X
            else:
                moments.insert(0,(R,X))
            if j:
                B,A,v,w=states[j-1]
                R=[v*A*r+w*X*b for r,b in zip(R,B)]
                X*=A*(v+w)
        if h is not None:
            cols = list(flags)
            d=1
            if h:
                u,j=moments[(h-1)//4]
                cols.insert(0,tuple(j*b-a for a,b in zip(u,L[h])))
                d*=j
            if len(cols)<5:
                u,j=moments[h//4]
                cols.append(tuple(a-j*b for a,b in zip(u,L[h+1])))
                d*=j
            assert len(cols)==5
            integrated[0][0] += c*det([(0,)*5,*cols])/d
    if h is not None:
        return str((-1)**(n*(n+1)//2+h+(h+3)//4)*integrated[0][0]/120)
    ori = (-1)**(n*(n+1)//2+1)
    assert integrated[-1]==[total*k for k in L[-1]]
    return dict(products=counts,kernel=str(total),directed=str(ori*total),
                inputs=[[str(ori*(x-y)) for x,y in zip(a,b)]
                        for a,b in zip(integrated[:0:-1],integrated[-2::-1])])



def hit_signs():
    count=0
    for s in range(7):
        for v in range(7):
            for k in range(min(s,v)+1):
                for d in combinations(range(s),k):
                    for subset in permutations(range(s,s+v),k):
                        match=dict(zip(d,subset))
                        rem=list(range(s,s+v))
                        sign=0
                        for i in reversed(range(s)):
                            if i in match:
                                sign+=rem.index(match[i])
                                rem.remove(match[i])
                            else:
                                sign+=len(rem)
                        order=[x for pair in match.items() for x in pair]+rem
                        order.extend(i for i in range(s) if i not in match)
                        assert (sign-sum(y<x for j,x in enumerate(order) for y in order[j+1:]))%2==0
                        count+=1
    return count


def uniform():
    cases=0
    e=[[int(i==j) for i in range(5)] for j in range(5)]
    for a in range(1,4):
        for t in range(3):
            p=[e[0]]+e[1:4]*(a+1)+[e[4]]
            p[1]=[t,1,0,0,0]
            norm=Fraction((-1)**(a*(a+1)//2)*factorial(a),factorial(a+5))
            norm*=prod(Fraction(24*factorial(k)**2,factorial(k+4)*factorial(k+5))
                       for k in range(a))
            for h in range(4*a+1):
                if h==0:
                    value=(1+t)**a
                elif h==1:
                    value=-2*t*((1+t)**a-t**a)
                elif h%4:
                    value=0
                else:
                    j=h//4
                    value=Fraction((-1)**j*comb(j+4,4)*comb(a-j+4,4),comb(a+4,4))
                    value*=(1+t)**(a+1)-t**(a+1)
                assert norm*value==Fraction(test(a,p,h))
                cases+=1
    return cases


if __name__=='__main__':
    rng=Random(2054)
    p=[tuple(rng.randint(-2,2) for _ in range(5)) for _ in range(14)]
    heavy=[test(3,p,h) for h in range(13)]
    summed=sum(map(Fraction,heavy))
    print(json.dumps(dict(hit_signs=hit_signs(),uniform=uniform(),sources=p,ordinary=test(4,p),heavy=heavy,heavy_sum=str(summed)),indent=2))
