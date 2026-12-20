from fractions import Fraction as Q
from math import factorial,comb,isqrt,prod
from itertools import combinations
def cs(x):
    y=isqrt(x)
    return y+int(y*y!=x)
for k in range(1,8):
    core=list(combinations(range(4),2))
    ears=[(i,j) for r in range(k) for i,j in ((0,4+r),(4+r,1))]
    leaves=[]
    for r in range(k):
        v=(4+r,4+k+3*r,5+k+3*r,6+k+3*r)
        leaves+=list(combinations(v,2))
    n=4+4*k;E=2*n-1;h=3+4*k
    edges=core+ears+leaves+[(n,0)]
    K=(-1,-1,1,-1,-1,1)
    chi=K+(-1,1)*k+K*k+(1,)
    assert len(edges)==E and len(set(map(frozenset,edges)))==E and E-n==h
    for i in range(n):
        assert prod(z for z,e in zip(chi,edges) if i in e)==(-1)**(1+sum(p==i for p,q in edges))
r2=Q(1,20*3*2*12**3)
assert r2/(9*3**2)==Q(1,16796160)
assert Q(1,16796160)>Q(1,10**12)
E,n,h=23,12,11
B=3+8*n*(E-1);H=8*E*h*comb(E,h)
C=(2**E*factorial(E)*2**h*comb(E-1,h)*factorial(h)*H**h
   *(2*cs(n)*(n+E))**E*2**E*(1+cs(2*E)**E)*3**n*cs(24*cs(E*n))
   *2**(E-1)*(2*cs(B))**(E-1)*cs(cs(4*B))**3)
assert (B,H)==(2115,2736605872)
assert C<10**293
print("Simple graph, global physical parities, rank-eleven lower bound and finite width comparison passed.")

