from axis_exterior_portable import *
from collections import defaultdict
ZERO=(F(0),F(0))
def wide(a):return max(map(abs,a))
class Aff:
 def __init__(self,c=0,v=None,r=ZERO):
  self.c=F(c);self.v={} if v is None else v;self.r=r
 @staticmethod
 def unit(k,I):
  lo,hi=I;return Aff((lo+hi)/2,{k:(hi-lo)/2})
 def rad(self):return sum(map(abs,self.v.values()))
 def err(self):a=self.rad();return plus((-a,a),self.r)
 def box(self):return plus((self.c,self.c),self.err())
 def __add__(self,q):
  if not isinstance(q,Aff):q=Aff(q)
  V=defaultdict(F,self.v)
  for k,u in q.v.items():V[k]+=u
  return Aff(self.c+q.c,dict(V),plus(self.r,q.r))
 __radd__=__add__
 def __neg__(self):return self*(-1)
 def __sub__(self,q):return self+(-q)
 def __mul__(self,q):
  if not isinstance(q,Aff):return Aff(q*self.c,{k:q*u for k,u in self.v.items()},normal(self.r,q))
  V=defaultdict(F,{k:q.c*v for k,v in self.v.items()})
  for k,u in q.v.items():V[k]+=self.c*u
  return Aff(self.c*q.c,dict(V),plus(plus(normal(self.r,q.c),normal(q.r,self.c)),times(self.err(),q.err())))
 __rmul__=__mul__


def iso(A,B):
 T=(F(0),F(0));a=F(3,1000);b=F(41,10000)
 def V(z):
  W=[q.box(B) for q in axis_controls(A,T,(z,z))]
  return min(x[0] for x in W),max(x[1] for x in W)
 assert V(a)[1]<0<V(b)[0]
 l,h=a,b
 for _ in range(15):
  m=(l+h)/2
  if V(m)[1]<0:l=m
  else:h=m
 L=l;l,h=a,b
 for _ in range(15):
  m=(l+h)/2
  if V(m)[0]>0:h=m
  else:l=m
 assert V(L)[1]<0<V(h)[0] and L<h
 return L,h
def analyze(C,B):
 eps=F(1,10**9)
 for k in range(8):
  L=list(C[k])+[Z]*(8-k-len(C[k]));assert not any(L[8-k:])
  C[k]=[q+var(f'ERR_{k}_{j}') for j,q in enumerate(L[:8-k])]
 B.update({f'ERR_{k}_{j}':(-eps,eps) for k in range(8) for j in range(8-k)})
 A=prep(C); ZI=iso(A,B)
 print('limiting lower root bracket exact',str(ZI[0]),str(ZI[1]))
 def signcell(I,B0):
  z=Aff.unit('_z',I);P=[Aff(1)]
  for _ in range(16):P.append(P[-1]*z)
  V={k:Aff.unit(k,B0[k]) for k in B0};V['_const']=Aff(1)
  def val(L):
   return sum((v*V[k] for k,v in L.items()),Aff())
  # Eliminate A0 = −Σ_{j>=1} A_j z^j at the exact low root; no scaling needed.
  l=sum((-V['A'+str(j)]*P[j] for j in range(1,8)),Aff())
  def E(d,e):
   q=Aff()
   for j in range(e,8):
    L=Lin({k:v for k,v in A[j][d].items() if k!='A0'}) if len(A[j])>d else Lin()
    k=A[j][d].get('A0',0) if len(A[j])>d else 0
    f=F(factorial(d)*factorial(j),factorial(j-e))
    q+=f*(P[j-e]*val(L)+k*P[j-e]*l)
   return q
  D=E(0,1);X=E(1,0);Y2=E(0,2);X2=E(2,0)*F(1,2);Z=E(1,1)
  K=X2*D*D-X*Z*D+(X*X)*Y2*F(1,2)
  Kf=K+X*(z*Y2)*D*F(1,6)
  return Kf.box(),K.box(),D.box(),(X*X*D+z*K).box(),X.box()
 out=[];queue=[(ZI,B,0)];count=0
 while queue:
  assert count<1200
  I,BB,k=queue.pop()
  a,b,D,G,X=signcell(I,BB);count+=1
  if all(u<0 or l>0 for l,u in (a,b,G)) and D[0]>0 and X[0]>0:
   den=poweri(D,3)
   out.append((times(neg(a),inv(den)),times(neg(b),inv(den)),times(G,inv(times(den,poweri(I,3)))),times(X,inv(D)),times(G,inv(times(times(I,poweri(D,2)),X)))));continue
  assert k<8,(I,k)
  m=sum(I)/2
  queue.extend([((I[0],m),BB,k+1),((m,I[1]),BB,k+1)])
 assert out and count==2*len(out)-1
 assert min(x[0][0] for x in out)>0 and min(x[1][0] for x in out)>0 and max(x[2][1] for x in out)<0
 print('complete centered affine cover, total/leaves',count,len(out))
 for idx,name in enumerate(['fixed limiting second gauge','straight critical window correction','second gauge coefficient','a=minus first derivative','gauge reciprocal onset offset']):
  l=min(x[idx][0] for x in out);u=max(x[idx][1] for x in out)
  W=(F((10**8*l).__floor__(),10**8),F((10**8*u).__ceil__(),10**8))
  assert W[0]<l<=u<W[1]
  
  if idx in (0,1,3):assert W[0]>0
  else:assert W[1]<0
  print(name,'exact outward',*[str(v) for v in W], 'decimal',*[float(v) for v in W],flush=True)

if __name__=='__main__':
 b=Path(sys.argv[1]).read_bytes()
 assert hashlib.sha256(b).hexdigest()=='9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04'
 s=json.loads(b)
 C={int(k):[Lin({a:F(v) for a,v in q.items()}) for q in V] for k,V in s['affineCoefficients'].items()}
 B={k:tuple(map(F,v)) for k,v in s['boxes'].items()}
 analyze(C,B)
