from pathlib import Path
import sys,json,hashlib
from fractions import Fraction as F
from math import comb,factorial
from functools import lru_cache
from collections import defaultdict
from itertools import product
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=='c181f3112f6b8b165727214f51c9a0273bb06851f09cc71fb8117cb155aeb413'
U=json.loads(raw)
zm,km,vl,vr=map(F,['.6540','.108','-4.695','-3.064'])
vmax=-vl;qmax=F(18,100)
assert (1+zm)*km<qmax
M=20;J=36
mu=[F(comb(2*n,n),4**n) for n in range(80)]
@lru_cache(None)
def CE(i,j,n,m):
 return (2*n+1)*mu[n]*mu[i+n+m]/(factorial(m)*(j+m+1))
H=defaultdict(F)
for j,L in enumerate(U):
 for (i,a,b),u,v in L:
  c=F(u,v)
  for n in range(M+1):
   C=[c*CE(i,j,n,m) for m in range(J+1)]
   for r in range(n+1):
    cn=comb(n,r)
    for m,d in enumerate(C):
     H[a+r,b+n,j+m]+=cn*d
def deriv(P,l):
 return {I[:l]+(I[l]-1,)+I[l+1:]:c*I[l] for I,c in P.items() if I[l] and c}
def face(P,l,q):
 R=defaultdict(F)
 for I,c in P.items():
  if c and (q or I[l]==0):R[I[:l]+I[l+1:]]+=c*q**I[l]
 return R
def total(*Q):
 R=defaultdict(F)
 for P,a in Q:
  for I,c in P.items():R[I]+=a*c
 return R
Hz=deriv(H,0); Hv=deriv(H,2); Hvv=deriv(Hv,2)
# Rigorous analytic error for original H, and desired derivatives.
A=[sum(F(abs(n),d)*zm**a*km**b for ((i,a,b),n,d) in L) for L in U]
Az=[sum(F(abs(n),d)*a*zm**(a-1)*km**b for ((i,a,b),n,d) in L if a) for L in U]
W=2;Wz=2 # angular bounds: (1−q)^−3/2<2 and (3/2)km(1−q)^−5/2<2
assert (1-qmax)**3>F(1,W**2)
assert (1-qmax)**5>(F(3,2)*km/Wz)**2
ratio=F(2,5)
assert qmax*F(2*M+5,2*M+3)*F(M+2,M+1)<ratio
T=(2*M+3)*qmax**(M+1)/(1-ratio)
Tz=km*(M+1)*(2*M+3)*qmax**M/(1-ratio)
def S(A,a):
 return sum(A[j]*comb(a,l)*factorial(j)*vmax**(j-l)/factorial(j-l) for j in range(4) for l in range(min(a,j)+1))
def P(a):
 return vmax**(J+1-a)/factorial(J+1-a)
def E(a):
 return S(A,a)*(W*P(a)+T)
Ez=S(Az,0)*(W*P(0)+T)+S(A,0)*(Wz*P(0)+Tz)
print('analytic remainders upper 1e9',[(10**9*x).__ceil__() for x in (E(0),E(1),E(2),Ez)],flush=True)
# Exact power->tensor Bernstein with rational transform, directed int thereafter.
D=2**70
def rd(v):
 x=v*D;return x.__floor__(),x.__ceil__()
@lru_cache(None)
def matrix(n,a,b):
 return [[sum(F(comb(p,j)*comb(i,j),comb(n,j))*a**(p-j)*(b-a)**j for j in range(min(i,p)+1)) for p in range(n+1)] for i in range(n+1)]
def tobern(P,R):
 P={I:c for I,c in P.items() if c}
 V=tuple(max(I[j] for I in P) for j in range(len(R)))
 for j,(a,b) in enumerate(R):
  B=matrix(V[j],a,b)
  P={I:sum(P.get(I[:j]+(k,)+I[j+1:],0)*B[I[j]][k] for k in range(V[j]+1) if B[I[j]][k]) for I in product(*[range(n+1) for n in V])}
 return V,{I:rd(c) for I,c in P.items()}
def split(V,B,j):
 L={};R={};n=V[j]
 for K in product(*[range(d+1) for d in V[:j]+V[j+1:]]):
  def ins(i):return K[:j]+(i,)+K[j:]
  T=[B[ins(i)] for i in range(n+1)]
  L[ins(0)]=T[0];R[ins(n)]=T[-1]
  for i in range(1,n+1):
   T=[((a[0]+b[0])//2,-(-(a[1]+b[1])//2)) for a,b in zip(T,T[1:])]
   L[ins(i)]=T[0];R[ins(n-i)]=T[-1]
 return L,R
def positive(label,Q,dom,err):
 V,B=tobern(Q,dom); e=rd(err)[1]; todo=[(0,B)]; N=depth=0; M=D
 while todo:
  l,B=todo.pop();m=min(x[0] for x in B.values())-e
  if m>0:
   N+=1;depth=max(depth,l);M=min(M,m);continue
  assert l<15,(label,'nonpass',l,m)
  todo.extend([(l+1,X) for X in split(V,B,l%len(V))])
 print(label,V,N,depth,M,flush=True)




def kdom(a,b):
 tl,th=map(F,[a,b]);return (tl/(1+tl),th/(1+th))
K0=kdom('.08','.12')
Ak=[sum(F(abs(n),d)*b*zm**a*km**(b-1) for ((i,a,b),n,d) in L if b) for L in U]
Wk=5
assert (1-qmax)**5>(F(3,2)*(1+zm)/Wk)**2
Tk=(1+zm)*(M+1)*(2*M+3)*qmax**M/(1-ratio)
Ek=S(Ak,0)*(W*P(0)+T)+S(A,0)*(Wk*P(0)+Tk)
for label,Z,X,sz in [
 ('intervening shared',('.21531','.21864'),('-3.079','-3.064'),1),
 ('terminal shared',('.64510','.6540'),('-4.695','-4.485'),-1)]:
 Z=tuple(map(F,Z));X=tuple(map(F,X))
 positive(label+' H_k',deriv(H,1),[Z,K0,X],Ek)
 positive(label+' H_xixi',Hvv,[Z,K0,X],E(2))
 positive(label+' oriented H_z',total((Hz,sz)),[Z,K0,X],Ez)
slabs=[
 ('.08','.085', ('.21784','.21864','-3.079','-3.064','-3.0721'), ('.64510','.64665','-4.635','-4.485','-4.5603')),
 ('.085','.09', ('.21744','.21824','-3.079','-3.064','-3.0719'), ('.64616','.64770','-4.64','-4.497','-4.5687')),
 ('.09','.095', ('.21708','.21784','-3.078','-3.065','-3.07170'), ('.64720','.64875','-4.65','-4.505','-4.5771')),
 ('.095','.10', ('.21670','.21745','-3.078','-3.065','-3.07148'), ('.64828','.64978','-4.665','-4.52','-4.5855')),
 ('.10','.105', ('.21635','.21702','-3.078','-3.065','-3.07124'), ('.64935','.65081','-4.66','-4.53','-4.5940')),
 ('.105','.11', ('.21600','.21671','-3.078','-3.065','-3.07100'), ('.65035','.65186','-4.675','-4.535','-4.6025')),
 ('.11','.115', ('.21562','.21634','-3.079','-3.064','-3.07074'), ('.65139','.65290','-4.684','-4.54','-4.6111')),
 ('.115','.12', ('.21531','.21600','-3.079','-3.064','-3.07046'), ('.65242','.6540','-4.695','-4.55','-4.6197'))]
for t0,t1,P1,P2 in slabs:
 K=kdom(t0,t1)
 for label,BB,sz in [('intervening',P1,1),('terminal',P2,-1)]:
  label=label+t0+'..'+t1;zlo,zhi,xlo,xhi,v=map(F,BB);Z=(zlo,zhi);X=(xlo,xhi)
  positive(label+' minus left H_xi',total((face(Hv,2,xlo),-1)),[Z,K],E(1))
  positive(label+' right H_xi',face(Hv,2,xhi),[Z,K],E(1))
  pp,nn=(zhi,zlo) if sz>0 else (zlo,zhi)
  Hp=face(face(H,0,pp),1,v); Dp=face(face(Hv,0,pp),1,v)
  for x in X:
   positive(label+' positive z-side tangent '+str(x),total((Hp,1),(Dp,x-v)),[K],E(0)+abs(x-v)*E(1))
  positive(label+' negative z-side center',total((face(face(H,0,nn),1,v),-1)),[K],E(0))
print('PASS both minima on eight exact t slabs')
