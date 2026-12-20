from itertools import combinations
from math import prod
import sympy as S
E0=[(0,1),(0,2),(0,3),(0,4),(0,5),(1,2),(2,3),(3,4),(4,5),(5,6),(6,1)]
D0=[(0,1),(0,2),(1,3),(1,5),(2,4),(2,5),(3,4),(3,5),(4,5)]
def geom(E,t,source):
 N=len(E);V=sorted({v for e in E for v in e})
 B=S.Matrix([[int(v==a)-int(v==b) for a,b in E] for v in V[1:]])
 TR=B.rref()[1];F=[]
 for j in range(N):
  if j in TR:continue
  row=[0]*N;row[j]=1
  for i,z in zip(TR,-B[:,TR].inv()*B[:,j]):row[i]=z
  F.append(row)
 C=S.Matrix(F)
 T=S.diag(*t);R=T.inv();L=(B*R*B.T).inv()
 y=R*B.T*L*S.Matrix([source[v] for v in V[1:]])
 cov=R*B.T*L*B*R/2
 U=(C*T*C.T).det()
 return C,y,cov,U
def dens(E,t,G,src,axis=None,mark=None):
 C,y,cov,U=geom(E,t,src);rest=tuple(i for i in range(len(E)) if i!=G)
 z=0
 for A in combinations(rest,4):
  H=tuple(i for i in rest if i not in A)
  b=C[:,A if axis is None else (axis,*A)].det()*C[:,H].det()*(-1)**sum(i>j for i in A for j in H)
  if not b:continue
  a,d,c,e=A
  g=cov[a,d]*cov[c,e]+cov[a,c]*cov[d,e]+cov[a,e]*cov[d,c]
  z+=b*g*prod(y[i] for i in H)
 if axis is not None:z*=S.sqrt(t[axis])
 if mark is not None:z*=mark[1]*y[mark[0]]
 return z,U
for f,other,sourceax,nn in [(6,1,2,7),(7,3,3,8)]:
 k,l=E0[f];Q=[tuple(k if a==l else a for a in e) for i,e in enumerate(E0) if i!=f]
 a=2;b=other
 H=[e for i,e in enumerate(Q) if i!=b]
 axis=a-int(b<a)
 V=sorted({v for e in H for v in e})
 mp=dict(zip(V,[5,1,3,4,2,0]))
 hf=[frozenset(mp[v] for v in e) for e in H]
 perm=[list(map(frozenset,D0)).index(e) for e in hf]
 assert sum(i>j for k,i in enumerate(perm) for j in perm[k+1:])==27
 p=S.Rational(3,7);q=S.Rational(2,5)
 S0=[-3+1-p,2,0,1+p,-2,0,1];S0[k]+=S0[l]
 t=list(map(S.Rational,(1,2,3,5,7,11,13,17,19)))
 x=t[axis]
 tq=[]
 for i in range(len(Q)):
  if i==a:tq.append(x/q)
  elif i==b:tq.append(x/(1-q))
  else:tq.append(t[i-int(i>b)])
 h,U0=dens(H,t,0,S0,mark=(axis,1))
 v,U1=dens(Q,tq,0,S0,axis=a)
 J=x/(q*q*(1-q)**2)
 assert U1/U0==x/(q*(1-q))
 assert S.simplify(v*J/(U1/U0)**S.Rational(3,2))==-S.sqrt(1-q)*h
 print('face',f,'inherited signed primitive equals negative marked core times sqrt(1-q)',h,'U0',U0,flush=True)
 ec=[None]*9
 for i,j in enumerate(perm):ec[j]=t[i]
 rn=[None]*6
 for i,j in mp.items():rn[j]=S0[i]
 # the corresponding chart edge of the canonical graph has index 3, an odd chart gauge;
 # densities in the chart must be multiplied by (-1)^G to compare projective orientations.
 M,G=dens(D0,ec,perm[0],rn,mark=(nn,1))
 # omitted-edge column does not appear in the determinant structure; restore ordered chart sign.
 assert G==U0 and h==(-1)**perm[0]*M,(h,M,perm)
 print('face',f,'canonical marked W4 data',rn,nn,'direct same signed projective density',h,flush=True)

