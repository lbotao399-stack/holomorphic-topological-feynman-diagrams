#!/usr/bin/env python3
from finite_gauge_portable import *
from second_entry_onset_portable import Aff
def product(A,B):
 P={}
 for (i,j,k),a in A.items():
  for (u,v,w),b in B.items():P[i+u,j+v,k+w]=P.get((i+u,j+v,k+w),Z)+a*b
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
 D={}
 for (i,j,k),v in P.items():D[i,j+k,0]=D.get((i,j+k,0),Z)+v
 G={a:v['A7'] for a,v in P.items() if v.get('A7')}
 def reduce(Q):
  U={k:v['A7'] for k,v in Q.items() if v.get('A7')}
  a,b=product(Q,G),product(P,U)
  out={k:a.get(k,Z)-b.get(k,Z) for k in a.keys()|b.keys()}
  assert all(not v.get('A7') and not v.get('ERR_7_0') for v in out.values())
  return {x:sum((a*Co[k] for k,a in v.items()),Aff()) for x,v in out.items() if v}
 forms=[reduce(Q) for Q in Qs]
 for rl,rr,cap in [(48,64,F('4.15'))]:
  T=(F(1,rr),F(1,rl));t=Aff.unit('T',T)
  assert ctr(D,T,(F('3.625'),)*2,(0,0),B)[0]>0>ctr(D,T,(cap,cap),(0,0),B)[1]
  assert ctr({k:Lin({'UNIT':v}) for k,v in G.items()},T,(F('3.625'),F('4.6')),(F(0),cap),B|{'UNIT':(1,1)})[0]>0
  tubes=[]
  def interval(Y):
   def br(sign):
    a,b=F("3.625"),F("4.6")
    for j in range(14):
     p=(a+b)/2;good=ctr(P,T,(p,p),Y,B,sign)[0]>0
     if (sign==1 and good) or (sign==-1 and not good):a=p
     else:b=p
    return a if sign==1 else b
   H=br(1),br(-1);tubes.append(H)
   assert ctr(P,T,(H[0],)*2,Y,B)[0]>0>ctr(P,T,(H[1],)*2,Y,B)[1]

   out=[]
   for i in range(4):
    a,b=H;HH=a+(b-a)*F(i,4),a+(b-a)*F(i+1,4)
    Q=ctr(P,T,HH,Y,B)
    if Q[0]>0 or Q[1]<0:continue
    tp=[Aff(1)];hp=[Aff(1)];yp=[Aff(1)];h=Aff.unit('H',HH);y=Aff.unit('Y',Y)
    for _ in range(14):tp.append(tp[-1]*t);hp.append(hp[-1]*h);yp.append(yp[-1]*y)
    def E(Q):return sum((v*tp[k]*hp[i]*yp[j] for (k,i,j),v in Q.items()),Aff())
    d,l,m,l1,d1=map(E,forms)
    cub=d*d*d+3*t*y*l*d*d+2*t*t*yp[3]*(m*d*d-2*l1*l*d+d1*l*l)
    den=neg(d.box());assert den[0]>0
    out.append(times(cub.box(),inv(poweri(den,3))))
   return min(q[0] for q in out),max(q[1] for q in out)
  for a,b in [('0','1'),('1','2'),('2','3'),('3','3.6'),('3.6','4.15')]:
   Y=F(a),F(b);V=interval(Y);assert F("-3.28")<V[0]<=V[1]<F("-.19");print(rl,rr,a,b,tuple(map(float,V)),flush=True)
  assert all(max(A[0],B0[0])<min(A[1],B0[1]) for A,B0 in zip(tubes,tubes[1:]))
  assert tubes[-1][1]<cap
b=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(b).hexdigest()=='9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04'
s=json.loads(b)
main({int(k):[Lin({a:F(v) for a,v in q.items()}) for q in V] for k,V in s['affineCoefficients'].items()},
     {k:tuple(map(F,v)) for k,v in s['boxes'].items()},s)
