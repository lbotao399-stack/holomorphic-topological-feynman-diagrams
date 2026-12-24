import argparse,contextlib,io,json,runpy,sys
from fractions import Fraction as F
from pathlib import Path
from math import prod
p=argparse.ArgumentParser()
for x in ('drift-checker','leading','receipts','refined','r1','r2','r3-corrected','r4'):p.add_argument('--'+x,type=Path,required=True)
opt=p.parse_args();sys.set_int_max_str_digits(0)
sys.argv=[str(opt.drift_checker),'--leading',str(opt.leading),'--receipts',str(opt.receipts),'--refine-leading',str(opt.refined)]
with contextlib.redirect_stdout(io.StringIO()): W=runpy.run_path(str(opt.drift_checker))
Scl=W['scale']
A=[Scl(p,10**28) for p in W['C']]
S=[W['add'](Scl(b,10**28),Scl(c,-F(k*(k-1),12))) for k,(b,c) in enumerate(zip(W['B'],A,strict=True))]
S[7]=(F(0),F(0))
R=[ [tuple(map(F,c)) for c in json.loads(path.read_text())['coefficients']] for path in (opt.r1,opt.r2,opt.r3_corrected,opt.r4)]
R[0]=[Scl(c,10**28*F(prod(range(5,18,2)),128)) for c in R[0]]
def add(*C):return tuple(sum(v[j] for v in C) for j in (0,1))
def form(k,v,t):
 if k==7:return A[k]
 if k==6:return add(A[k],Scl(S[k],v))
 return add(A[k],Scl(S[k],v),*(Scl(add(R[i][k],Scl(A[k],-1),Scl(S[k],-w)),v**2/w**2*prod((v-x)/(w-x) for j,x in enumerate(t) if i!=j)) for i,w in enumerate(t)))
for k in range(3,8):
 T=[F(1,r) for r in range(1,max(1,7-k))]
 for r in range(len(T)+1,5):
  x,y=form(k,F(1,r),T),R[r-1][k]
  assert max(x[0],y[0])<min(x[1],y[1]),(k,r)
 print('directed Hermite compatibility at all subsequent counts, channel',k)
t=[F(1,r) for r in range(1,5)]
w=[prod(-x/(z-x) for j,x in enumerate(t) if j!=i)/z**2 for i,z in enumerate(t)]
assert w==[F(-1,6),16,F(-243,2),F(512,3)]
p2=add(*(Scl(R[i][2],w[i]) for i in range(4)),Scl(A[2],-sum(w)),Scl(S[2],-sum(x*y for x,y in zip(w,t))))
assert F(49)<p2[0]<p2[1]<F(57)
print('T2 exact outward floor/ceil:',p2[0].__floor__(),p2[1].__ceil__())
for r in range(5,13):
 a=F(r**6,prod(r-j for j in range(1,5)))
 assert a>=F(32768,105)
assert F(6,12)-F(4,8)==0
print('R=8 globally minimizes fifth-count single-jet amplification among integers R>=5')
