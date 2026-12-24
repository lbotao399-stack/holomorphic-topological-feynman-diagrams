#!/usr/bin/env python3
from finite_gauge_portable import *
from second_entry_onset_portable import Aff
def fixed(Q,t):
 P={}
 for (i,j,k),v in Q.items():P[j,k]=P.get((j,k),Z)+t**i*v
 return P
def product(A,B):
 P={}
 for (i,j),a in A.items():
  for (u,v),b in B.items():P[i+u,j+v]=P.get((i+u,j+v),Z)+a*b
 return P
def main(C,B,s):
 e=F(1,10**9)
 for k in range(8):C[k]=[q+var(f'ERR_{k}_{j}') for j,q in enumerate((C[k]+[Z]*(8-k))[:8-k])]
 B.update({f'ERR_{k}_{j}':(-e,e) for k in range(8) for j in range(8-k)})
 P=make(C); N=deriv(P,1); L={}
 for (i,j,k),v in P.items():
  if k:L[i-1,j,k-2]=v*F(k,2)
 M={(i-1,j,k-2):v*F(k,2) for (i,j,k),v in L.items() if k}
 Qs=(N,L,M,deriv(L,1),deriv(N,1))
 Co={k:Aff.unit(k,v) for k,v in B.items()}
 for r in (1,2,3):
  t=F(1,r); T=(t,t); A=fixed(P,t)
  ax=tuple(map(F,s['directedAxisCandidates']['integer'][str(r)][1]))
  D={}; 
  for (j,k),v in A.items():D[0,j+k,0]=D.get((0,j+k,0),Z)+v
  assert ctr(D,(0,0),(ax[0],)*2,(0,0),B)[0]>0>ctr(D,(0,0),(ax[1],)*2,(0,0),B)[1]
  G={a:v['A7'] for a,v in A.items() if v.get('A7')}
  assert G and all(v>0 for v in G.values())
  def reduce(Q):
   Q=fixed(Q,t); U={k:v['A7'] for k,v in Q.items() if v.get('A7')}
   a,b=product(Q,G),product(A,U)
   out={k:a.get(k,Z)-b.get(k,Z) for k in a.keys()|b.keys()}
   assert all(not v.get('A7') and not v.get('ERR_7_0') for v in out.values())
   return {x:sum((a*Co[k] for k,a in v.items()),Aff()) for x,v in out.items() if v}
  forms=[reduce(Q) for Q in Qs]
  def interval(Y):
   def br(sign):
    a,b=F(3),F(24)
    for j in range(14):
     p=(a+b)/2;good=ctr(P,T,(p,p),Y,B,sign)[0]>0
     if (sign==1 and good) or (sign==-1 and not good):a=p
     else:b=p
    return a if sign==1 else b
   H=br(1),br(-1)
   assert ctr(P,T,(H[0],)*2,Y,B)[0]>0>ctr(P,T,(H[1],)*2,Y,B)[1]
   assert H[0]>Y[1] and Y[1]<ax[0] and ctr(N,T,H,Y,B)[1]<0
   out=[]
   for i in range(4):
    a,b=H;HH=a+(b-a)*F(i,4),a+(b-a)*F(i+1,4)
    Q=ctr(P,T,HH,Y,B)
    if Q[0]>0 or Q[1]<0:continue
    hp=[Aff(1)];yp=[Aff(1)];h=Aff.unit('H',HH);y=Aff.unit('Y',Y)
    for _ in range(14):hp.append(hp[-1]*h);yp.append(yp[-1]*y)
    def E(Q):return sum((v*hp[i]*yp[j] for (i,j),v in Q.items()),Aff())
    d,l,m,l1,d1=map(E,forms)
    cub=d*d*d+3*t*y*l*d*d+2*t*t*yp[3]*(m*d*d-2*l1*l*d+d1*l*l)
    den=neg(d.box());assert den[0]>0
    out.append(times(cub.box(),inv(poweri(den,3))))
   return min(q[0] for q in out),max(q[1] for q in out)
  for a,b in [('3','3.25'),('3.25','3.5'),('3.5','3.75'),('3.75','4'),('4.95','5.05'),{1:('7.95','8.05'),2:('5.95','6.05'),3:('5.95','6.05')}[r]]:
   Y=F(a),F(b);V=interval(Y);assert -F("5.51")<V[0]<=V[1]<-F(".42");print(r,a,b,tuple(map(float,V)),flush=True)
b=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(b).hexdigest()=='9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04'
s=json.loads(b)
main({int(k):[Lin({a:F(v) for a,v in q.items()}) for q in V] for k,V in s['affineCoefficients'].items()},
     {k:tuple(map(F,v)) for k,v in s['boxes'].items()},s)
