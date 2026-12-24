from fractions import Fraction as F
from itertools import product
from random import Random
from math import factorial as f, comb
def gamma_half(n):  # Gamma(n+1/2)/sqrt(pi)
    return F(f(2*n), 4**n*f(n))
def rational_coefficient(m,k0,ks,n,l):
    if min((n,)+l)<0 or not all(l) or n+sum(l)!=m+k0+sum(a+b for a,b in ks):
        return F(0)
    opts=[]
    for (a,b),degree in zip(ks,l):
        local=[]
        for j in range(a+1):
            for h in range(b+1):
                r=j+h
                if r>=degree: continue
                e=a+b-r
                c=(-1)**(a+b+h)*comb(a,j)*comb(b,h)*f(j)*F(f(degree-j-1),f(degree-r-1))
                local.append((e,c*gamma_half(e)))
        opts.append(local)
    ans=F(0)
    for term in product(*opts):
        d=k0+sum(e for e,c in term)
        val=f(d)*gamma_half(k0+1)/gamma_half(m//2+1+d)
        for e,c in term: val*=c
        ans+=val
    double_factorial=f(m)//(2**(m//2)*f(m//2))
    return (-1)**(k0+1)*F(2)**(1-m//2)*double_factorial*ans

def add(ks,i,edge):
    out=[list(k) for k in ks]
    out[i][edge]+=1
    return tuple(map(tuple,out))
rng=Random(561911)
checks=0
for m in (2,4,6):
    for trial in range(85):
        k0=rng.randrange(3)
        ks=tuple((rng.randrange(3),rng.randrange(3)) for _ in range(m))
        degree=m+k0+sum(a+b for a,b in ks)+1
        l=[1]*m
        for _ in range(degree-m):
            j=rng.randrange(m+1)
            if j<m: l[j]+=1
        n=degree-sum(l)
        if trial%4==0:
            j=rng.randrange(m); n+=l[j]; l[j]=0
        l=tuple(l)
        base=rational_coefficient(m,k0,ks,n-1,l)
        dx=rational_coefficient(m,k0+1,ks,n,l)
        for i in range(m):
            lmod=l[:i]+(l[i]-1,)+l[i+1:]
            one=rational_coefficient(m,k0,add(ks,i,0),n,l)
            two=rational_coefficient(m,k0,add(ks,i,1),n,l)
            assert one-two == -l[i]*rational_coefficient(m,k0,ks,n,lmod)
            checks+=1
            dx+=two
        assert dx==-n*base
        checks+=1
print(checks,"exact rational chain-rule checks passed for arbitrary placements")
for k in range(7):
    for m in (2,4,6):
        one=rational_coefficient(m,k,((0,0),)*m,k,(1,)*m)
        target=(-1)**(k+1)*F(2)**(1-m//2)*f(k)*(f(m)//(2**(m//2)*f(m//2)))*gamma_half(k+1)/gamma_half(m//2+k+1)
        assert one==target
print("21 exact fixed-central reductions passed")
