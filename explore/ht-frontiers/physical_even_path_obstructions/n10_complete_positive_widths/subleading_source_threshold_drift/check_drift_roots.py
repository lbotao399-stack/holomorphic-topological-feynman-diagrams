import argparse,contextlib,io,json,runpy,sys
from pathlib import Path
from fractions import Fraction as F
from math import comb
from itertools import product
p=argparse.ArgumentParser()
p.add_argument('--leading',type=Path,required=True)
p.add_argument('--receipts',type=Path,required=True)
p.add_argument('--refine-leading',type=Path)
a=p.parse_args()
sys.argv=[str(a.leading),'--receipts',str(a.leading.parent/'receipts')]
with contextlib.redirect_stdout(io.StringIO()):
 C=runpy.run_path(str(a.leading))['C']
def get(k):
 v=json.loads((a.receipts/f'newtonB{k}.moments.90-95-95-110.json').read_text())
 m=F(v['center']);r=sum(map(F,v['analytic']))+F(v['arithmetic'])
 assert v['k']=='B'+str(k) and v['orders']==[90,95,95,110] and (F(v['lower']),F(v['upper']))==(m-r,m+r)
 return m-r,m+r
if a.refine_leading is not None:
 for file in sorted(a.refine_leading.glob('newtonR*.moments.90-95-95-110.json')):
  v=json.loads(file.read_text());k=int(v['k'][1:]);m=F(v['center']);r=sum(map(F,v['analytic']))+F(v['arithmetic'])
  nxt=m-r,m+r
  assert v['orders']==[90,95,95,110] and (F(v['lower']),F(v['upper']))==nxt
  assert C[k][0]<=nxt[0]<=nxt[1]<=C[k][1],('refinement not included',k)
  C[k]=nxt
B=[get(k) for k in range(7)]+[tuple(F(7,2)*v for v in C[7])]
def add(A,B):return A[0]+B[0],A[1]+B[1]
def mul(A,B):
 l=[x*y for x,y in product(A,B)];return min(l),max(l)
def scale(A,c):return mul(A,(c,c))
def sign(A):return 1 if A[0]>0 else -1 if A[1]<0 else 0
def ev(P,x):return tuple(sum(v[j]*x**k for k,v in enumerate(P)) for j in [0,1])
def bern(P,l,u):
 n=len(P)-1
 def b(i):
  return tuple(sum(P[k][j]*sum(F(comb(k,h)*comb(i,h),comb(n,h))*l**(k-h)*(u-l)**h for h in range(min(i,k)+1)) for k in range(n+1)) for j in (0,1))
 pts=[b(i) for i in range(n+1)];return min(x[0] for x in pts),max(x[1] for x in pts)
dC=[scale(v,k) for k,v in enumerate(C) if k]
out={}
for tag,l,u in [('low',F(3,1000),F(3,500)),('high',F(18,5),F(39,10))]:
 oldL,oldU=l,u
 # Locate where known R signs cease; handle possibly interval-uncertain values
 # independently on each side. Valid invariants: oldL,oldU bracket the single root,
 # l is always a guaranteed lower endpoint and u a guaranteed upper endpoint.
 s=sign(ev(C,l));assert s and sign(ev(C,u))==-s
 a,b=l,u
 for _ in range(20):
  t=(a+b)/2
  if sign(ev(C,t))==s:a=t
  else:b=t
 l=a;a,b=oldL,u
 for _ in range(20):
  t=(a+b)/2
  if sign(ev(C,t))==-s:b=t
  else:a=t
 u=b
 assert l<u and sign(ev(C,l))==s and sign(ev(C,u))==-s
 d=bern(dC,l,u);x=bern(B,l,u)
 den=mul(d,(l*l,u*u))
 drift=mul(x,(1/den[1],1/den[0])) if sign(den) else None
 print(tag, 'root box',*[float(v) for v in (l,u)],'B box',*[float(v) for v in x],
       'derivative sign',sign(d), 'drift', None if drift is None else [float(v) for v in drift])
 out[tag]=dict(root=list(map(str,[l,u])),B=list(map(str,x)),derivative=list(map(str,d)),
               drift=None if drift is None else list(map(str,drift)),driftSign=0 if drift is None else sign(drift))
print(json.dumps(out,separators=(',',':')))

