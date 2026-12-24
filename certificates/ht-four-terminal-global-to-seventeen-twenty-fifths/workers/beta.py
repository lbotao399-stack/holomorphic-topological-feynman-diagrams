from fractions import Fraction as F
from itertools import product
from math import comb,factorial
from pathlib import Path
from hashlib import sha256
import json,sys
raw=Path(sys.argv[1]).read_bytes()
assert sha256(raw).hexdigest()=='c181f3112f6b8b165727214f51c9a0273bb06851f09cc71fb8117cb155aeb413'
U=json.loads(raw)
UN=sum(F(abs(n),d) for u in U for e,n,d in u);assert UN==65084
def B(poly,zlo,zhi,klo,khi):
 T=dict()
 deg=tuple(max(e[i] for e,n,d in poly) for i in range(3))
 for e,n,d in poly:
  for q,r in product(range(e[1]+1),range(e[2]+1)):
   key=(e[0],q,r)
   c=F(n,d)*comb(e[1],q)*comb(e[2],r)*zlo**(e[1]-q)*(zhi-zlo)**q*klo**(e[2]-r)*(khi-klo)**r
   T[key]=T.get(key,0)+c
 L=[]
 for r in product(*(range(k+1) for k in deg)):
  L.append(sum(v*comb(r[0],p)*comb(r[1],q)*comb(r[2],s)/F(comb(deg[0],p)*comb(deg[1],q)*comb(deg[2],s)) for (p,q,s),v in T.items() if p<=r[0] and q<=r[1] and s<=r[2]))
 return max(map(abs,L))
for end in (F(17,25),):
 klo=F(33,83);khi=end/(1+end);zlo=F(5,6);zhi=F(25,26)
 M=[B(u,zlo,zhi,klo,khi) for u in U]
 beta=(1+zhi)*khi
 q=1
 while (1-beta)**3<=F(1,q*q):q+=1
 print('TIME',end,'beta',beta,'angular cap',q,'norm rounded uppers',[(-(-m.numerator//m.denominator)) for m in M],flush=True)
 for R in (18,12):
  ER=sum(F(R**n,factorial(n)) for n in range(65))+F(R**65,factorial(65))/(1-F(R,66))
  om=sum(v*R**j for j,v in enumerate(M))*ER/R*F(2,3)*beta**121/(1-beta)
  N,I,SS=105,120,10**164
  et=10**8*F(R**N,factorial(N))
  E=50*(om+16*UN*(R+1)**4*q*et+32*UN*R**(N+5)*(I+1)*(N+1)*(N+5)**2/SS)
  assert E<1
  print('phase',R,'exact error numerator upper',(-(-(E*10**9).numerator//(E*10**9).denominator)),'over 1e9', 'PASS' if E<1 else 'UNRESOLVED',flush=True)
