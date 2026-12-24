
from itertools import combinations
from functools import lru_cache
import sympy as S
from htk.graph import Graph
E=sorted({(0,1),(1,2),(2,3),(3,4),(0,4),(5,6),(6,7),(1,5),(3,5),(0,6),(2,6),(1,7),(4,7),(0,8),(8,9),(1,9),(5,8),(4,9)}-{(0,1),(3,4)})+[(3,4)]
A={0,1,2,3,8,9}
I=[e for e,(u,v) in enumerate(E) if (u in A)==(v in A)]
J=[e for e in range(len(E)) if e not in I]
B=S.Matrix(Graph(10,E).incidence()); C=S.Matrix(Graph(10,E).cycle_matrix())
assert len(I)==8
D=1000

e=E.index((0,4));assert e in J
E=E+[(0,10),(4,10),(0,11),(4,11)]
Cp=S.zeros(10,len(E));Cp[:8,:17]=C
for k in range(2):
 Cp[8+k,e]=-1;Cp[8+k,17+2*k]=1;Cp[8+k,18+2*k]=-1
C=Cp
I=I+[18,20]
B=S.Matrix(Graph(12,E).incidence())
assert B.T*C.T==S.zeros(11,10)
assert B[[j for j in range(len(E)) if j not in I],:].rank()==11

for mask in range(1,1<<12):
 nv=mask.bit_count()
 if nv<2: continue
 ec=sum(1 for u,v in E if (mask>>u)&(mask>>v)&1)
 assert ec<=2*nv-3

C=C[:8,:17]
marked=[E.index(edge) for edge in ((0,8),(1,2),(2,3),(5,6))]
p=C[:,marked[-1]]
v=C[:,marked[-2]]
r=C[:,e]
assert S.Matrix.hstack(p,v,r).rank()==3
F=S.zeros(8)
for j in range(17):
    if j in marked or j==e: continue
    F+=(1000 if j in I or j==16 else 1)*C[:,j]*C[:,j].T
f=F.det()
assert f==6041079043003000
Q=C[:,marked]
U=Q.T*F.inv()*Q
H=Q.T*F.inv()*r
J=(r.T*F.inv()*r)[0]
V=U-H*H.T/J
def coeffs(M,fac):
    z=[]
    for mask in range(16):
        inds=[j for j in range(4) if mask & (1<<(3-j))]
        z.append(fac*M.extract(inds,inds).det())
    return z
aa=coeffs(U,f)
dd=coeffs(V,f*J)
assert dd[0]==24089084023001 and min(aa)>0 and min(dd)>0
for b in range(4):
    mask=1<<(3-b)
    rows=[(aa[i|mask],aa[i],dd[i],dd[i|mask]) for i in range(16) if not i&mask]
    K0=max(i/j for i,j,k,l in rows)*max(k/l for i,j,k,l in rows)
    assert 0<K0-1<[503,669,670,1169][b]
    if b==3:
        assert K0==S.Rational(28381019402841202571502036000,24267147467810629410024000)
        print('independent original-cycle W rows:',rows)
# Actual positive fixed XYZ fixture and signed mixed cofactor.
M=F+Q[:,:3]*Q[:,:3].T
G=M.inv()
a=M.det()
b=a*(p.T*G*p)[0]
c=a*(r.T*G*r)[0]
h=a*(p.T*G*r)[0]
d=(b*c-h*h)/a
assert (a,b,c,d,h)==(24220606600200017,20212644718299039,96465639277031,80442701388069,38140137026994)
print('all four Gram coefficient tables positive; W cofactor square and stated kappa maxima verified.')

for table in (aa,dd):
  controls=[(9**m.bit_count())*val/table[0] for m,val in enumerate(table)]
  assert min(controls)>=1 and max(controls)<=130,(min(controls),max(controls))
  print('compact controls',min(controls),max(controls))
