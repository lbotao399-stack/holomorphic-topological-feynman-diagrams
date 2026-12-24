"""Exact shared-source count-order audit on a bounded reciprocal gauge band."""
from axis_exterior_portable import *
from functools import lru_cache

def make(C):
 P={}
 for k in range(8):
  for j,M in MU.items():
   if j>k:continue
   for i,q in enumerate(mul(C[k],M)):
    if q:P[i,k-j,j]=q*comb(k,j)
 return P

def deriv(P,idx):
 Q={}
 for K,v in P.items():
  if K[idx]:
   u=list(K);u[idx]-=1;Q[tuple(u)]=v*K[idx]
 return Q

def raw(P,Ph,Pt):
 Q={}
 for D,shift,f in [(Ph,(0,1,0),1),(Ph,(0,0,1),-1),(Pt,(1,0,0),1)]:
  for z,q in D.items():
   k=tuple(x+y for x,y in zip(z,shift));Q[k]=Q.get(k,Z)+q*f
 return {k:v for k,v in Q.items() if v}

@lru_cache(None)
def one(n,T):
 if T[0]==T[1]:return [[T[0]**j for j in range(n+1)]]
 return [[power(j,i,n,*T) for j in range(n+1)] for i in range(n+1)]

def ctr(P,T,H,Y,B,s=1):
 N=[max(k[i] for k in P) for i in range(3)]
 D=[one(n,tuple(map(F,R))) for n,R in zip(N,(T,H,Y))]
 Q=[]
 for tt in D[0]:
  V={}
  for (i,j,k),q in P.items():
   if tt[i]:V[j,k]=V.get((j,k),Z)+q*tt[i]
  for hh in D[1]:
   W={}
   for (j,k),q in V.items():
    if hh[j]:W[k]=W.get(k,Z)+q*hh[j]
   for yy in D[2]:
    L=sum((q*yy[k] for k,q in W.items() if yy[k]),Z)*s
    Q.append(L.box(B))
 return min(q[0] for q in Q),max(q[1] for q in Q)

def euler(R,A,left=1,right=0,fac=6):
 H={}
 for (i,j,k),v in R.items():H[i,j+1,k]=v
 for (i,j,k),v in A.items():
  H[i,j+left,k]=H.get((i,j+left,k),Z)-fac*v
  if right:H[i,j,k+right]=H.get((i,j,k+right),Z)+fac*v
 return {k:v for k,v in H.items() if v}

def align_raw(P,t,a):
 Q={}
 for (i,j,k),v in P.items():
  for b in range(j+1):
   key=(0,b,j-b+k);Q[key]=Q.get(key,Z)+v*(t**i*comb(j,b)*a**b*(1-a)**(j-b))
 return {k:v for k,v in Q.items() if v}

# All candidate h bounds are dyadic rationals. The program rechecks every
# height, comparison and derivative. No candidate search is necessary.
P0=[
 (1,1,'2169/128','4627/256'),(2,2,'10637/1024','11283/1024'),(3,3,'8359/1024','4443/512'),
 (4,5,'6523/1024','7679/1024'),(5,6,'6047/1024','1737/256'),
 (6,7,'1431/256','6455/1024'),(7,8,'5469/1024','6115/1024'),
 (8,12,'4891/1024','5843/1024'),(12,16,'4585/1024','5231/1024'),(16,0,'1859/512','1227/256')]
def analyze(C,B):
 eps=F(1,10**9)
 for k in range(8):
  E=list(C[k])+[Z]*(8-k-len(C[k]));assert not any(E[8-k:])
  C[k]=[q+var(f'ERR_{k}_{j}') for j,q in enumerate(E[:8-k])]
 B.update({f'ERR_{k}_{j}':(-eps,eps) for k in range(8) for j in range(8-k)})
 P=make(C);Ph=deriv(P,1);Pt=deriv(P,0);Q=raw(P,Ph,Pt)
 E1=euler(Ph,P,0,0,6);E2=euler(Q,P,1,1,6)
 Y=F(0),F(2)
 slopes=[[],[]]
 counts=[]
 assert [(l,h) for l,h,*_ in P0[:3]]==[(1,1),(2,2),(3,3)]
 assert P0[3][0]==4 and P0[-1][1]==0
 assert all(x[1]==z[0] for x,z in zip(P0[3:],P0[4:]))
 for l,h,a,b in P0:
  T=(F(0) if h==0 else F(1,h),F(1,l)); H=(F(a),F(b)+(F(1,16) if l in (1,2,6,8,16) else 0))
  assert Y[1]<H[0]<H[1]
  margins=[ctr(P,T,(H[0],)*2,Y,B),ctr(P,T,(H[1],)*2,Y,B,-1)]
  if l==h:
   margins.extend([ctr(align_raw(P,F(1,l+1),F(l,l+1)),(0,0),H,Y,B),
                   ctr(P,(F(1,l+1),)*2,H,Y,B,-1)])
  else:
   D=ctr(E1,T,H,Y,B,-1);E=ctr(Pt,T,H,Y,B);R=ctr(E2,T,H,Y,B,-1)
   margins.extend([D,E,R])
   assert min(v[0] for v in margins)>0
   slopes[0].append(times(R,inv(D)))
   slopes[1].append(times(times(H,E),inv(D)))
  assert min(v[0] for v in margins)>0
  print('certified cell',l,h, 'h in',a,b,'strict signs', [float(v[0]) for v in margins],flush=True)
 for name,S in zip(('d raw xi / dr','-r^2 d(xi/r)/dr'),slopes):
  l=min(q[0] for q in S);u=max(q[1] for q in S)
  l0=F((l*1000).__floor__(),1000);u0=F((u*1000).__ceil__(),1000)
  assert 0<l0<l<=u<u0
  print('certified derivative limits',name,str(l0),str(u0),float(l0),float(u0))
 print('PASS all integer-count ordering on uniform gauge g>=1/2 and shared 20D physical radius 10^-1089')
if __name__=='__main__':
 b=Path(sys.argv[1]).read_bytes()
 assert hashlib.sha256(b).hexdigest()=='9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04'
 s=json.loads(b)
 assert s['kind']=='portable-directed-shared-axis-jet-v1'
 C={int(k):[Lin({a:F(v) for a,v in q.items()}) for q in V] for k,V in s['affineCoefficients'].items()}
 B={k:tuple(map(F,v)) for k,v in s['boxes'].items()}
 analyze(C,B)
