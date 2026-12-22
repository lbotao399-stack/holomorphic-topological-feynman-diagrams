"""Cross-check the complete native j=21 quotient and its adjacent-minor signword."""
import json
import sys
from math import comb
from fractions import Fraction as F
j,d,N=21,22,45
with open(sys.argv[1]) as f: lo=list(map(F,json.load(f)))
with open(sys.argv[2]) as f: hi=list(map(F,json.load(f)))
assert len(lo)==23 and len(hi)==46 and not any(hi[:23])
a=lo+hi[23:]
g=a[:]
for _ in range(j+2):
    q=[]
    for x in g[:-1]: q.append(x+(q[-1] if q else 0))
    assert g[-1]==-q[-1]
    g=q
assert len(g)==d+1 and g[-1]
b=[sum(g[i]*F(comb(k,i),comb(d,i)) for i in range(k+1)) for k in range(d+1)]
assert b==[sum(a[i]*comb(N-i,k-i) for i in range(k+1))/comb(d,k) for k in range(d+1)]
assert min(b)>0
D=[b[k]**2-b[k-1]*b[k+1] for k in range(d-1,0,-1)]
assert min(D)>0
M=[]
while D:
    M.append(D[0])
    D=[y-x for x,y in zip(D,D[1:])]
s=''.join('+' if x>0 else '-' if x<0 else '0' for x in M)
assert s=='+-+++++++++++++++++--'
print('exact quotient and both b transforms PASS; every ordinary adjacent minor is positive')
print('Newton signword:',s)
print('M0,M1,M2:',' '.join(map(str,M[:3])))
A,B=M[0],M[2]/2
assert 4*A*B>(B-M[1])**2
assert all(x>0 for x in M[3:18])
assert M[18]>0>M[19] and M[20]<0
assert sum(M[k]*comb(20,k) for k in range(18,21))>0
print('disjoint (0:2), (3:17), (18:20) compensation blocks PASS')
