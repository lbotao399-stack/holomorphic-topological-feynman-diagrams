from collections import defaultdict
def w(A,B):
 C=defaultdict(int)
 for a,u in A.items():
  for b,v in B.items():
   if set(a)&set(b):continue
   s=(-1)**sum(i>j for i in a for j in b)
   C[tuple(sorted(a+b))]+=s*u*v
 return {a:u for a,u in C.items() if u}
def edge(v,D):
 ans=defaultdict(int)
 for j,x in enumerate(v):
  if not x:continue
  z={():(-1)**j*x}
  for k in range(len(v)):
   if j!=k:z=w(z,D[k])
  for a,y in z.items():ans[a]+=y
 return {a:x for a,x in ans.items() if x}

import sympy as S
from itertools import permutations
def e(K,i):return [int(j==i) for j in range(K)]
def sub(a,b):return [x-y for x,y in zip(a,b)]
def compose(H,coeff,v):
 K=H+1
 W={():1}
 for c,X in zip(coeff,v):
  D=[{(K*i+j,):q for i,q in enumerate(c) if q} for j in range(K)]
  W=w(W,edge(X,D))
 return W.get(tuple(range(K*len(coeff[0]))),0)
for ii in range(2):
 H=2;K=3;vx=[2,7,3];vy=[17,5,11];q=sub(vy,vx)
 coeff=[(0,1,0,0),(1,-1,0,0),(0,0,1,0),(-1,0,-1,0),(0,0,0,1),(-1,0,0,-1)]
 va=e(K,ii);vb=e(K,0);vc=e(K,1)
 v=[va,sub(vx,va),vb,sub(q,vb),vc,sub(q,vc)]
 D=vy[-1]*vx[1-ii]-vx[-1]*vy[1-ii]
 wait=(-1)**ii*q[-1]*D
 assert compose(H,coeff,v)==wait,(ii,compose(H,coeff,v),wait)
 print('H2 raw sign',ii+1,compose(H,coeff,v))
for i,j,k in permutations(range(3)):
 H=3;K=4;vx=[2,7,4,3];vy=[17,5,29,11];q=sub(vy,vx)
 coeff=[(0,1,0),(1,-1,0),(0,0,1),(-1,0,-1)]
 va=e(K,i);vb=e(K,j)
 eps=(-1)**sum(a>b for l,a in enumerate((i,j,k)) for b in (i,j,k)[l+1:])
 D=vy[-1]*vx[k]-vx[-1]*vy[k]
 assert compose(H,coeff,[va,sub(vx,va),vb,sub(q,vb)])==-eps*D
 print('H3 raw sign',i+1,j+1,k+1,compose(H,coeff,[va,sub(vx,va),vb,sub(q,vb)]))
# Rate and real-volume constants independently simplified.
C2=2*S.pi**3
H2central=S.pi**S.Rational(5,2)/(2*S.gamma(S.Rational(3,2))*S.gamma(3))
H2=C2**3*4*H2central/2
assert S.simplify(H2-8*S.pi**11)==0
J1=S.beta(2,S.Rational(3,2)).rewrite(S.gamma)
J2=S.beta(3,S.Rational(1,2)).rewrite(S.gamma)
assert S.simplify(H2*J1-32*S.pi**11/15)==0
assert S.simplify(H2*J2/2-64*S.pi**11/15)==0
C3=-8*S.I*S.pi**S.Rational(7,2)*S.gamma(S.Rational(5,2))
H3central=S.pi**S.Rational(7,2)*S.gamma(S.Rational(1,2))/(2*S.gamma(S.Rational(5,2))**2)
H3=C3**2*(-8*S.I)*H3central
assert S.simplify(H3-256*S.I*S.pi**11)==0
print('H2 and H3 projective beta normalizations checked')

def ins(form,v):
 D=defaultdict(int)
 for mon,c in form.items():
  for k,i in enumerate(mon):
   D[mon[:k]+mon[k+1:]]+=(-1)**k*c*v[i]
 return {m:c for m,c in D.items() if c}
for H in range(3,7):
 K=H+1;i,l=0,1
 vx=[2*j+1 for j in range(K)];vy=[j*j+3 for j in range(K)];q=sub(vy,vx)
 va=e(K,i);vb=e(K,l)
 coeff=[(0,1,0,0),(1,-1,0,0),(0,0,1,0),(-1,0,-1,1)]
 W={():1}
 for c,X in zip(coeff,[va,sub(vx,va),vb,sub(q,vb)]):
  D=[{(K*i+j,):u for i,u in enumerate(c) if u} for j in range(K)]
  W=w(W,edge(X,D))
 pure={tuple(i-3*K for i in m[3*K:]):c0 for m,c0 in W.items() if m[:3*K]==tuple(range(3*K))}
 want=ins(ins(ins(ins({tuple(range(K)):1},vy),vb),vx),va)
 want={t:(-1)**(H*H-1)*v for t,v in want.items()}
 assert pure==want,(H,pure,want)
 assert pure
print('Higher residual cofactor signs checked exactly for H=3,4,5,6')
