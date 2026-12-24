import argparse,contextlib,io,json,runpy,sys
from math import comb
from pathlib import Path
from fractions import Fraction as F
p=argparse.ArgumentParser()
p.add_argument('--drift-checker',type=Path,required=True)
p.add_argument('--leading',type=Path,required=True)
p.add_argument('--receipts',type=Path,required=True)
p.add_argument('--refined',type=Path,required=True)
p.add_argument('--majorants',type=Path,required=True)
p.add_argument('--r2',type=Path,required=True)
p.add_argument('--r3',type=Path,required=True)
p.add_argument('--newton-dir',type=Path,required=True)
a=p.parse_args()
sys.argv=[str(a.drift_checker),'--leading',str(a.leading),'--receipts',str(a.receipts),'--refine-leading',str(a.refined)]
with contextlib.redirect_stdout(io.StringIO()): W=runpy.run_path(str(a.drift_checker))
def scale(P,u):return W['scale'](P,u)
def sign(P):return W['sign'](P)
def bern(*p):return W['bern'](*p)
def absu(P):return max(map(abs,P))
A=[scale(P,10**28) for P in W['C']]
B=[scale(P,10**28) for P in W['B']]
S=[W['add'](p,scale(c,-F(k*(k-1),12))) for k,(p,c) in enumerate(zip(B,A,strict=True))]
S[7]=(F(0),F(0)) # exact: unheated top coefficient is constant.
J=json.loads(a.majorants.read_text());V=list(map(F,J['quadratic_remainder_upper']));t0=F(J['cutoff_t0'])
assert V[-2:]==[0,0] and t0==F(1,512)
# M_k(t)=E(1+centered)^k; centered moments are the exact finite polynomials for physical integral r.
mu={0:[F(1)],2:[F(0),F(1,6)],4:[F(0),F(0),F(1,12),-F(1,60)],
    6:[F(0),F(0),F(0),F(5,72),-F(1,24),F(1,126)]}
def M(k):
 m=[F(0)]*6
 for h,p in mu.items():
  if h<=k:
   for d,v in enumerate(p):m[d]+=comb(k,h)*v
 assert m[0]==1 and m[1]==F(k*(k-1),12)
 return m
Ms=list(map(M,range(8)))
def norm(poly,h,j=0):
 # absolute coefficients, evaluated at t0, for dividing out t^h; derivative first when j=1.
 return sum(abs(v)*((k if j else 1))*t0**(k-j-h) for k,v in enumerate(poly) if k>=j+h)
H=[];D=[]
for c,s,v,m in zip(A,S,V,Ms,strict=True):
 a0,s0=absu(c),absu(s)
 M0,M1,Mp=norm(m,0),norm(m,1),norm(m,0,1)
 H.append(a0*norm(m,2)+s0*M1+v*M0)
 D.append(a0*norm(m,1,1)+s0*(M1+Mp)+v*(2*M0+t0*Mp))
# norm(m,1,1) excludes the linear coefficient and measures U'(t)/t.
def EV(P,y):return W['ev'](P,y)
def scalar(P,y):return sum(v*y**k for k,v in enumerate(P))
boxes=[(F(19,5000),F(41,10000)),(F(18,5),F(39,10))]

# Exact known finite-count pure-source boxes, in the same 10^28 r^-7 Q normalization.
from math import prod
R2=[tuple(map(F,c)) for c in json.loads(a.r2.read_text())['coefficients']]
R3=[tuple(map(F,c)) for c in json.loads(a.r3.read_text())['coefficients']]
R1j=json.loads((a.leading.parent/'receipts/pure_lambda_small_certificate.json').read_text())
u=F(1,1<<53)
Merr=F(4096)*u/(1-F(4096)*u)*6**4
for ratio,ell,rho,n in [(23,45,F(4,3),74),(27,39,F(21,16),79),(27,39,F(21,16),79),(35,29,F(51,40),90)]:
 ee=(rho+1/rho-2)/4;eta=(1-ee*(ratio-1))/(1+ee*(ratio+1))
 Merr+=F(8,3)*ell*6**3*eta**(-16)*rho**(1-2*n)/(rho-1)
R1=[]
for k,(p,c) in enumerate(zip(R1j['ordered_center_dyadics'],R1j['ordered_envelope_caps'],strict=True)):
 e=Merr*F(*map(int,c))+F(1,10**100);q=F(p)
 R1.append(scale((q-e,q+e),F(prod(range(5,18,2)),128)*F(10**28,1000**k)))
def ssum(T):
 z=(F(0),F(0))
 for q in T:z=W['add'](z,q)
 return z
extra={}
for k in (3,4,5):
 n=7-k
 T=[F(1,r) for r in range(1,n)]
 Y=[]
 for i,t in enumerate(T):
  Y.append(scale(ssum([(R1,R2,R3)[i][k],scale(A[k],-1),scale(S[k],-t)]),1/t**2))
 out=[(F(0),F(0))]*(n-1)
 for i,t in enumerate(T):
  pp=[F(1)]
  for j,w in enumerate(T):
   if j!=i:
    pp=[((pp[h-1] if h else 0)-(pp[h] if h<len(pp) else 0)*w)/(t-w) for h in range(len(pp)+1)]
  out=[W['add'](x,scale(Y[i],p)) for x,p in zip(out,pp,strict=True)]
 extra[k]=out
 print('pure higher jet recovered',k,[[float(v) for v in x] for x in out])
from math import factorial
def evder(P,j):
 return ssum(scale(c,F(factorial(k),factorial(k-j))) for k,c in enumerate(P) if k>=j)
N=[];poly=[F(1)]
for k in range(8):
 if k>=5:
  q=json.loads((a.newton_dir/f'newton{k}.moments.90-95-95-110.json').read_text())
  assert q['k']==k and q['orders']==[90,95,95,110]
  mid=F(q['center']);rad=sum(map(F,q['analytic']))+F(q['arithmetic'])
  assert (mid-rad,mid+rad)==(F(q['lower']),F(q['upper']))
  N.append(scale((mid-rad,mid+rad),-10**28*poly[5]))
 poly=[((poly[j-1] if j else 0)-(k+1)*(poly[j] if j<len(poly) else 0))/(k+1) for j in range(len(poly)+1)]
xi=F(1000)
aggregate=ssum([ssum(N),scale(evder(S,1),-xi),scale(evder(S,2),-F(1,12)),
                scale(evder(A,2),-xi**2/2),scale(evder(A,3),-xi/12),scale(evder(A,4),-F(1,288))])
T2=ssum([aggregate,(-V[0]-V[1],V[0]+V[1])]+[scale(extra[k][0],-1) for k in (3,4,5)])
assert -V[2]<=T2[0]<T2[1]<=V[2]
print('quadratic aggregate',list(map(float,aggregate)),'c2 jet after eliminating other channels',list(map(float,T2)))
weights=[F(1),F(1,2),F(1,3)]
Y=[]
for i,t in enumerate(weights):
 Y.append(scale(ssum([(R1,R2,R3)[i][2],scale(A[2],-1),scale(S[2],-t),scale(T2,-t*t)]),1/t**3))
out=[(F(0),F(0))]*3
for i,t in enumerate(weights):
 pp=[F(1)]
 for j,w in enumerate(weights):
  if j!=i:pp=[((pp[h-1] if h else 0)-(pp[h] if h<len(pp) else 0)*w)/(t-w) for h in range(len(pp)+1)]
 out=[W['add'](x,scale(Y[i],v)) for x,v in zip(out,pp,strict=True)]
extra[2]=[T2]+out
# Re-interpolate with T2=0, then retain its exact response t^2 phi.
base2=[(F(0),F(0))]*3
for i,t in enumerate(weights):
 Y0=scale(ssum([(R1,R2,R3)[i][2],scale(A[2],-1),scale(S[2],-t)]),1/t**3)
 pp=[F(1)]
 for j,w in enumerate(weights):
  if j!=i:
   pp=[((pp[h-1] if h else 0)-(pp[h] if h<len(pp) else 0)*w)/(t-w) for h in range(len(pp)+1)]
 base2=[W['add'](x,scale(Y0,v)) for x,v in zip(base2,pp,strict=True)]
phi=[F(1),F(-6),F(11),F(-6)]
assert all(sum(a*t**j for j,a in enumerate(phi))==0 for t in weights)

def bweights(n,i,l,u):
 return [sum(F(comb(k,h)*comb(i,h),comb(n,h))*l**(k-h)*(u-l)**h for h in range(min(i,k)+1)) for k in range(n+1)]
def correlated_pure(N,l,u,d):
 # Map independent interval coordinates to tensor Bernstein control slots.
 # H[primitive box, t degree, s degree] stores exact signed coefficients.
 t=F(1,N)
 H=[]
 def put(J,*terms):
  H.append((J,terms))
 for k in range(8):
  put(A[k],(0,k,F(1))); put(S[k],(1,k,F(1)))
 for j,q in enumerate(base2,3):put(q,(j,2,F(1)))
 for k in (0,1,3,4,5):
  q=(-V[k],V[k]) if k<2 else extra[k][0]
  put(q,(2,k,F(1)),*((2+j,2,-v) for j,v in enumerate(phi)))
 for k in (3,4,5):
  for j,q in enumerate(extra[k][1:],3):put(q,(j,k,F(1)))
 put(aggregate,*((2+j,2,v) for j,v in enumerate(phi)))
 # The coefficientwise t^2 tail implies the remaining c0,c1 error.
 for k in (0,1):put((-V[k]/t0,V[k]/t0),(3,k,F(1)))
 S0=[bweights(7-d,i,l,u) for i in range(8-d)]
 T0=[bweights(5,i,F(0),t) for i in range(6)]
 z=[]
 for ss in S0:
  for tt in T0:
   q=ssum(scale(J,sum(v*tt[j]*ss[k-d]*(k if d else 1) for j,k,v in terms if k>=d)) for J,terms in H)
   z.append(q)
 return min(q[0] for q in z),max(q[1] for q in z)

def dyad(q):
 box=1<<90
 return F((q[0]*box).__floor__(),box),F((q[1]*box).__ceil__(),box)
A=list(map(dyad,A)); S=list(map(dyad,S)); aggregate=dyad(aggregate)
base2=list(map(dyad,base2)); extra={k:list(map(dyad,v)) for k,v in extra.items()}

R=F(6)
def candidate_count(N):
 t=F(1,N)
 C=[]
 for k,(c,s,v) in enumerate(zip(A,S,V,strict=True)):
  if k in extra:
   tail=ssum((min(0,t**j*z[0]),max(0,t**j*z[1])) for j,z in enumerate(extra[k],2))
  else: tail=(-v*t*t,v*t*t)
  C.append(ssum((c,(min(0,t*s[0]),max(0,t*s[1])),tail)))
 if C[-1][1]+sum(absu(p)*R**(k-7) for k,p in enumerate(C[:-1]))>=0:return False,'tail'
 # Center X=V_r/r has exact even moments; upper for all 0<=1/r<=t.
 mom={2:t/6,4:t*t/12,6:5*t**3/72+t**5/126}
 polys=[[scale(p,F(factorial(k),factorial(k-d))) for k,p in enumerate(C) if k>=d] for d in range(8)]
 steps=[(F(0),F(2,1000),-1,0),(F(2,1000),F(6,1000),1,1),
        (F(6,1000),F(7,2),1,0),(F(7,2),F(41,10),-1,1),
        (F(41,10),R,-1,0)]
 checked=[]
 def cell(l,u,sig,d,depth):
  Z=[bern(P,l,u) for P in polys]
  e=sum(q*u**a*absu(Z[a+d])/factorial(a) for a,q in mom.items())
  if d:e+=sum(a*q*u**(a-1)*absu(Z[a])/factorial(a) for a,q in mom.items())
  margin=min(sig*x for x in correlated_pure(N,l,u,d))-e
  if margin>0:checked.append(margin);return True
  if not depth:return False
  h=(l+u)/2;return cell(l,h,sig,d,depth-1) and cell(h,u,sig,d,depth-1)
 for q in steps:
  if not cell(*q,7):return False, q
 return True,(len(checked),float(min(checked)))
lo,hi=512,2**29
assert not candidate_count(lo)[0] and candidate_count(hi)[0]
while lo+1<hi:
 mid=(lo+hi)//2
 if candidate_count(mid)[0]:hi=mid
 else:lo=mid
print('minimum accepted count for these fixed tubes and depth',hi,candidate_count(hi))
print('previous count unresolved',lo,candidate_count(lo))
