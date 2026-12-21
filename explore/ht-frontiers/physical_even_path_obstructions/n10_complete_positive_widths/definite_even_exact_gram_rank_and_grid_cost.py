#!/usr/bin/env python3
import sympy as S,json,itertools as I,math
from fractions import Fraction as F
CINPUT="{\"edges\":[[0,4],[0,6],[0,8],[1,2],[1,5],[1,7],[1,9],[2,3],[2,6],[3,5],[4,7],[4,9],[5,6],[5,8],[6,7],[8,9],[3,4]],\"C\":[[0,0,0,-1,1,0,0,-1,0,-1,0,0,0,0,0,0,0],[1,-1,0,1,0,-1,0,0,1,0,1,0,0,0,0,0,0],[1,-1,0,1,0,0,-1,0,1,0,0,1,0,0,0,0,0],[0,0,0,-1,1,0,0,0,-1,0,0,0,1,0,0,0,0],[0,1,-1,-1,1,0,0,0,-1,0,0,0,0,1,0,0,0],[0,0,0,1,0,-1,0,0,1,0,0,0,0,0,1,0,0],[0,-1,1,1,0,0,-1,0,1,0,0,0,0,0,0,1,0],[-1,1,0,0,0,0,0,1,-1,0,0,0,0,0,0,0,1]],\"I\":[2,3,6,7,10,12,14,15]}"
D=json.loads(CINPUT); C=S.Matrix(D["C"]);E=D["edges"]
edges=[(0,8),(1,2),(2,3),(5,6),(0,4)]
idx=[E.index(list(e)) for e in edges]
cols=[i for i in range(17) if i not in idx]
m1=next((r,int(C[list(r),idx].det())) for r in I.combinations(range(8),5) if C[list(r),idx].det())
m2=next((r,int(C[:,list(r)].det())) for r in I.combinations(cols,8) if C[:,list(r)].det())
B=S.zeros(8)
for i in cols:
 v=C[:,i];B+=(1000 if i in D["I"] or i==16 else 1)*v*v.T
assert B.det()==6041079043003000 and B.is_positive_definite
V=C[:,idx];G=V.T*B.inv()*V
assert G.is_positive_definite
edges4=[(i,j) for i,j in I.combinations(range(4),2) if G[i,j]!=0];seen={0}
while True:
 more=seen|{j for i,j in edges4 if i in seen}|{i for i,j in edges4 if j in seen}
 if seen==more:break
 seen=more
assert len(seen)==4 and G[0,4]!=0
Bmax=B+10*sum((V[:,i]*V[:,i].T for i in range(4)),S.zeros(8))
aMax=Bmax.det();Jmin=(V[:,4].T*Bmax.inv()*V[:,4])[0];Jmax=G[4,4]
dMax=aMax*Jmin
Xbits=list(I.product((0,1),repeat=4));samp={}
for v in Xbits:
 M=B+sum((t*V[:,i]*V[:,i].T for i,t in enumerate(v)),S.zeros(8))
 a=M.det();d=(M+V[:,4]*V[:,4].T).det()-a
 samp[v]=[a,d]
co=[ [int(sum((-1)**(sum(q)-sum(v))*samp[v][i] for v in Xbits if all(x<=y for x,y in zip(v,q)))) for q in Xbits] for i in (0,1)]
contents=[math.gcd(*p) for p in co]
def pts(n,lo=1):
 if not n:
    yield []
 for k in range(lo,n+1):
    for p in pts(n-k,k):yield [k]+p
cube=math.lcm(*(math.prod(i+1 for i in p) for n in range(9) for p in pts(n)))
# A deliberately safe scalar estimate for the old compact-polynomial interpolation.
frac=lambda z:F(int(z.numerator),int(z.denominator))
H=max(F(1),*(frac((C[:,i].T*B.inv()*C[:,i])[0]) for i in range(17)))
Jlo,Jhi=frac(Jmin),max(F(1),frac(Jmax))
# s in 1/8,...,7/8, θ=s/J0, Q=1-s.
U=1+H+1016*max(F(1),H/Jlo)
M=max(H,F(1),H/Jlo)
pcBound=1240*129*math.factorial(8)**2*105*16*8**4*8*(8*Jhi)**4*M**12*U**8
lag=2**12*8**6/F(math.factorial(6))
qBound=128*max(int(aMax),int(dMax))**11*pcBound*lag*cube*math.gcd(*contents)**5
assert qBound.denominator>0
crtBits=qBound.numerator.bit_length()-qBound.denominator.bit_length()+3
print(json.dumps(dict(varied5=[m1[0],m1[1]],held8=[m2[0],m2[1]],residualDet=str(B.det()),oldConnect=[(i,j,str(G[i,j])) for i,j in edges4],firstReturnCross=str(G[0,4]),contents=contents,Dcontent=math.gcd(*contents),positiveGridMax=[str(aMax),str(dMax)],Jbounds=[str(Jmin),str(Jmax)],cubeDenominator=cube,safeScaledQBits=crtBits)))
