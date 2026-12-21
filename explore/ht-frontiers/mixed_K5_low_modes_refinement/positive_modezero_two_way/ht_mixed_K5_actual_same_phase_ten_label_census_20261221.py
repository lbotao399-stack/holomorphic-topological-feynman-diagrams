"""Finite point/Schwinger census for the strict same-moving-power K5 slice."""
from fractions import Fraction as F
from itertools import combinations,permutations,product
from collections import defaultdict
from math import factorial
E=list(combinations(range(5),2));C=list(combinations(range(6),2))
P5=list(permutations(range(5)));P6=list(permutations(range(6)))
old=[int(k) for k in '2244343341'];b0=dict(zip(E,[5-x for x in old]))
movers=(2,1,3);tot=(4,5,5)
assert (b0[1,2],b0[2,3],b0[1,3])==(2,2,1)
canon=lambda b,edges,ps:min(''.join(str(b[tuple(sorted((p[i],p[j])))]) for i,j in edges) for p in ps)

def loops(mask):
 p=list(range(5))
 def f(u):
  while p[u]!=u:u=p[u]
  return u
 I=[i for i in range(10) if (mask>>i)&1]
 for i in I:
  u,v=E[i];p[f(u)]=f(v)
 return len(I)-5+len({f(v) for v in range(5)}),I
cuts=[loops(k) for k in range(1,1023)]
clusters=[list(combinations(S,2)) for r in (2,3,4) for S in combinations(range(6),r)]

def gamma(z):
 if z.denominator==1:return F(factorial(z.numerator-1)),0
 assert z.denominator==2
 g=F(1)
 while z>F(1,2):z-=1;g*=z
 return g,1
G=[[1,-F(23,49),-F(2,7)],[-F(23,49),1,-F(2,7)],[-F(2,7),-F(2,7),1]]
dot=lambda a,b:sum(a[i]*b[j]*G[i][j] for i in range(3) for j in range(3))
O5=defaultdict(list);O6=defaultdict(list)
seen=[]
for rr in product(range(1,4),range(1,5),range(1,5)):
 if sum(rr)!=7:continue
 b=b0.copy()
 for i,r,S in zip(movers,rr,tot):b[0,i]=S-r;b[i,4]=r
 assert all(sum(z for e,z in b.items() if i in e)==8 for i in range(5))
 assert all(1<=z<=4 for z in b.values())
 a=[5-b[e] for e in E];am=dict(zip(E,a))
 st=''.join(map(str,a));b.update({(i,5):2 for i in range(5)})
 k5,k6=canon(am,E,P5),canon(b,C,P6)
 m5=min(sum(a[i] for i in I)-5*l for l,I in cuts)
 m6=min(5*(len({i for e in S for i in e})-1)-sum(b[e] for e in S) for S in clusters)
 assert m5==1 and m6>0
 x=(F(tot[0]-rr[0],2),F(rr[0],2),F(1));y=(F(tot[1]-rr[1],2),F(rr[1],2),F(1))
 A2=F(1,6)-sum(x)/4+dot(x,x)/4
 B2=F(1,6)-sum(y)/4+(dot(y,y)+dot(x,y))/4
 coeff=F(7,75)*(2*A2+F(16,7)*B2-F(27,28))
 z,k=gamma(F(5,2));g,n=1/z,-k
 for v in a:
  z,k=gamma(F(5-v,2));g*=z;n+=k
 O5[k5].append((st,coeff,m6,(g,n)))
 O6[k6].append(st)
 seen.append(st)
 print(rr,st,'strict margins',m5,m6,'S5/S6',k5,k6,'c2/sqrt(pi)',coeff,'Gamma',g,n)
assert len(seen)==10 and len(O5)==len(O6)==4
assert sorted(sorted(x[0] for x in vals) for vals in O5.values())==sorted(sorted(vals) for vals in O6.values())
for vals in O5.values():assert len({t[1] for t in vals})==1
assert {x[1] for vals in O5.values() for x in vals}=={-F(257,2100),-F(95,588),-F(1439,14700),-F(2591,14700)}
print('all 10 labels, four distinct S5 and S6 orbits, all-positive actual phase preserved')
