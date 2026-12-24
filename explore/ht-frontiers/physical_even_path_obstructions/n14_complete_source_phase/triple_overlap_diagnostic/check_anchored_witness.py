import json,sys
from fractions import Fraction as F
from math import comb,prod
from pathlib import Path
if len(sys.argv)!=7: raise SystemExit('need three coefficient boxes and three directed Newton moment receipts')
P=list(map(Path,sys.argv[1:4]))
Q=list(map(Path,sys.argv[4:]))
C=[[tuple(F(x)*(F(prod(range(5,18,2)),128)*10**28 if r==1 else 1) for x in row) for row in json.loads(p.read_text())['coefficients']] for r,p in enumerate(P,1)]
Ms={}
for r in (1,2,3):
 M=[F(1)]+[F(0)]*7
 for _ in range(2*r):M=[sum(M[j]*F(comb(k,j),k-j+1) for j in range(k+1)) for k in range(8)]
 Ms[r]=[q/r**k for k,q in enumerate(M)]
def vec(r,x,g):return [sum(comb(k,j)*(x/r)**(k-j)*g**(-j)*Ms[r][j] for j in range(k+1)) for k in range(8)]
N=[]
for k in range(3):
 d=json.loads(Q[k].read_text());N.append(tuple(map(F,[d['lower'],d['upper']])))
anchors=[tuple(-F(10**28,r**7)*sum(comb(r-1,k)*N[k][u] for k in range(r)) for u in (1,0)) for r in (1,2,3)]
def mid(q):return (q[0]+q[1])/2
AA=[vec(r,F(1000),F(1)) for r in (1,2,3)]
x,g=F(133,10),F(279,1000)
D=[]
for r in (1,2,3):
 V=vec(r,x,g);z=r-1;T=AA[z];h=V[7]/T[7];anchor=mid(anchors[z]);row=C[z]
 Re=[a-h*b for a,b in zip(V,T)]
 lo=[row[j][0 if Re[j]>=0 else 1] for j in range(7)]
 hi=[row[j][1 if Re[j]>=0 else 0] for j in range(7)]
 def ev(t):return h*anchor+sum(a*b for a,b in zip(Re,t))
 p,q=ev(lo),ev(hi);assert p<0<q
 s=-p/(q-p);d=[a+s*(b-a) for a,b in zip(lo,hi)]
 d.append((anchor-sum(a*b for a,b in zip(T,d)))/T[7])
 assert all(a<b<c for (a,c),b in zip(row,d))
 assert sum(a*b for a,b in zip(V,d))==0 and sum(a*b for a,b in zip(T,d))==anchor
 W=[float(abs(Re[j])*(row[j][1]-row[j][0])) for j in range(7)]
 print(r,'anchor constrained root residual',float(p),float(q),'individual span',W,'chosen c7',float(d[7]))
 D.append(d)
Path('anchor_independent_witness.json').write_text(json.dumps(dict(xi=str(x),g=str(g),C=[list(map(str,row)) for row in D]),indent=2)+'\n')
