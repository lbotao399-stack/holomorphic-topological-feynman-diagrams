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

def comps(K,D):
    if D==1:
        yield (K,)
    else:
        for j in range(K+1):
            for r in comps(K-j,D-1):
                yield (j,)+r
def mul(u,v):
    w={}
    for a,c in u.items():
        for b,d in v.items():
            k=tuple(x+y for x,y in zip(a,b))
            w[k]=w.get(k,F(0))+c*d
    return {k:v for k,v in w.items() if v}
def addp(*args):
    out={}
    for p in args:
        for k,v in p.items():out[k]=out.get(k,F(0))+v
    return {k:v for k,v in out.items() if v}
def rise(a,n):
    r=F(1)
    for j in range(n): r*=a+j
    return r
def currents(m,k0,ks,lam):
    N=2*m+1 # h0,...,hm; then alpha_1,...,alpha_m
    z=(0,)*N
    def var(j):
        return {tuple(int(t==j) for t in range(N)):F(1)}
    def scale(p,a): return {k:a*v for k,v in p.items()}
    H=[var(i) for i in range(m+1)]
    A=[var(m+1+i) for i in range(m)]
    L=addp({z:lam[0]},*(scale(A[i],lam[i+1]) for i in range(m)))
    Q0=scale(mul(H[0],L),-1)
    qs=[(Q0,k0)]
    for i in range(m):
        hiL=mul(H[i+1],L)
        q2=addp(scale(A[i],lam[i+1]),scale(hiL,-1))
        q1=addp(q2,{z:-lam[i+1]})
        qs.extend(((q1,ks[i][0]),(q2,ks[i][1])))
    p={z:F(1)}
    for q,k in qs:
        for _ in range(k):p=mul(p,q)
    out=F(0)
    for k,c in p.items():
        h=k[:m+1]; alpha=k[m+1:]
        moment=rise(F(3,2),h[0])/rise(F(m+3,2),sum(h))
        for t in h[1:]:moment*=rise(F(1,2),t)
        for t in alpha:moment/=t+1
        out+=c*moment
    from math import prod
    return -F(2,m+1)*prod(lam[1:])*out
rng=Random(71355)
count=0
for m in (2,4,6):
    for _ in range(22):
        K=rng.randrange(6)
        placements=[0]*(2*m+1)
        for j in range(K):placements[rng.randrange(2*m+1)]+=1
        k0=placements[0]; ks=tuple(zip(placements[1::2],placements[2::2]))
        lam=[rng.randrange(-4,5) for _ in range(m+1)]
        via_jets=F(0)
        for exps in comps(K,m+1):
            n=exps[0]; l=tuple(x+1 for x in exps[1:])
            val=rational_coefficient(m,k0,ks,n,l)*F(lam[0]**n,f(n))
            for j in range(m):val*=F(lam[j+1]**l[j],f(l[j]))
            via_jets+=val
        assert via_jets==currents(m,k0,ks,lam)
        count+=1
print(count,"exact independent Dirichlet current versus jet-sum tests passed")
