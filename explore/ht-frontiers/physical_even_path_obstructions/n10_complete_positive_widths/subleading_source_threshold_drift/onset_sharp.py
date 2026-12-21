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
def candidate(N):
 t=F(1,2**N)
 C=[W['add'](c, (min(0,t*s[0])-v*t*t,max(0,t*s[1])+v*t*t)) for c,s,v in zip(A,S,V,strict=True)]
 cc=[sign(c) for c in C]
 if cc!=[-1,1,1,1,1,1,1,-1]:return False,'coefficients'
 if bern(C,F(1),F(51,50))[0]<=0:return False,'central positivity'
 if sum(k*C[k][1]*F(7,2)**(k-7) for k in range(1,7))+7*C[7][1]>=0:return False,'high-side derivative'
 # The roots of the physical boundary remain in boxes for all 0<=t<=2^-N,
 # so the existing all-positive-y phase argument applies without alteration.
 for i,(l,u) in enumerate(boxes):
  for y,sig in [(l,(-1)**(i+1)),(u,(-1)**i)]:
   f=EV(A,y); b=absu(EV(B,y))
   e=t*b+t*t*scalar(H,y)
   if min(sig*v for v in f)<=e:return False,'boundary bracket '+str((i,y))
  if bern(B,l,u)[0] <= t*scalar(D,u):return False,'boundary monotonic '+str(i)
 return True,'all exact conditions'
N=None
for n in range(10,80):
 ok,why=candidate(n)
 if ok:
  N=n;break
assert N is not None
print('First sufficient tested dyadic exponent',N,'r >=',2**N)
print('Preceding dyadic exponent fails this certificate:',*candidate(N-1))
for l,u in boxes:
 t=F(1,2**N)
 print(float(l),float(u),'B lower',float(bern(B,l,u)[0]),'derivative error upper',float(t*scalar(D,u)))

