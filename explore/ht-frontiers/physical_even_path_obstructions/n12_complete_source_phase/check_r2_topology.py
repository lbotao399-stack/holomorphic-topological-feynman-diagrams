#!/usr/bin/env python3
"""Exact interval r=2 source root acceptance; refuse unresolved pivot/signs."""
import sys,json,hashlib
from fractions import Fraction as F
from pathlib import Path
from math import comb,prod
from itertools import product
BASE=Path(__file__).resolve().parent
def load(path,sha=None):
 a=Path(path).read_bytes()
 if sha:assert hashlib.sha256(a).hexdigest()==sha
 return json.loads(a)
L=load(BASE/'limiting_positive_roots_receipt.json',"830e41ce23f2285156c3564f9f365fe45aac788ecede323c78eec5c1127be8d9")
P=load(BASE/'pure_lambda_small_certificate.json',"d0aeec9962aa9aefecd6b393fcf5f53d1220a6811a951afbead01aca69a4f50a")
B5=load(BASE/'newtonB5.moments.90-95-95-110.json',"5bc1349ba7c0b4d37a297b43e15fc3d236ab6527ca3335c287b9eb0975b05f40")
u=F(1,1<<53)
M=4096*u/(1-4096*u)*6**4
for H,E,rho,n in [(23,45,F(4,3),74),(27,39,F(21,16),79),(27,39,F(21,16),79),(35,29,F(51,40),90)]:
 e=(rho+1/rho-2)/4;eta=(1-e*(H-1))/(1+e*(H+1))
 M+=F(8,3)*E*6**3*eta**(-16)*rho**(1-2*n)/(rho-1)
Q1=F(prod(range(5,18,2)),2**7)
def pure_ref(k):
 x=F(P['ordered_center_dyadics'][k]); e=M*F(*map(int,P['ordered_envelope_caps'][k]))+F(1,10**100)
 s=Q1*F(10**28,1000**k)
 return (x-e)*s,(x+e)*s
def zint(A,k):
 assert A['k']==k and A['orders']==[90,95,95,110]
 l,h=map(F,[A['lower'],A['upper']]);ct=F(A['center']);err=sum(map(F,A['analytic']))+F(A['arithmetic'])
 assert l==ct-err and h==ct+err and l<h
 return l,h
def compact(a):
 d=1<<100
 return F((a[0]*d).__floor__(),d),F((a[1]*d).__ceil__(),d)
def add(a,b):return compact((a[0]+b[0],a[1]+b[1]))
def neg(a):return -a[1],-a[0]
def mul(a,b):
 z=[x*y for x,y in product(a,b)]
 return compact((min(z),max(z)))
def sc(a,v):return mul(a,(F(v),F(v)))
def sgn(a):return 1 if a[0]>0 else -1 if a[1]<0 else 0
def div(a,b):
 if not sgn(b):raise ArithmeticError('interval division by possibly zero pivot')
 return mul(a,(1/b[1],1/b[0]))
L5=tuple(map(F,L['interval_coefficients'][5]));L6=tuple(map(F,L['interval_coefficients'][6]))
C5=add(sc(L5,F(1,3)),sc(add(pure_ref(5),sc(zint(B5,'B5'),10**28)),F(1,4)))
C6=sc(add(L6,pure_ref(6)),F(1,2))
C7=pure_ref(7)
assert C5[1]<0<C6[0] and C7[1]<0
if len(sys.argv)==2 and sys.argv[1]=='--high-only':
 print('Pinned high channels pass',[(float(l),float(h)) for l,h in [C5,C6,C7]])
 sys.exit(0)
directory=Path(sys.argv[1])
T=[]
for k in range(5):
 tag='R2C'+str(k);name='newton'+tag
 a=load(directory/(name+'.moments.90-95-95-110.json'))
 tf=directory/(name+'.json')
 if tf.exists():
  template=tf.read_bytes(); d=json.loads(template)
  assert hashlib.sha256(template).hexdigest()==a['tensorSHA']
  assert d['scale']==str(64*2**(7-k)) and d['definition']=='10^28 * 2^(-7) * [z^k] Q(2,2z,0)'
  assert d['k']==tag and d['degree']==16
 else:
  manifest=dict((n,h) for h,n in (line.split() for line in (directory/'aligned_tensor.sha256').read_text().splitlines()))
  assert manifest[name+'.json']==a['tensorSHA']
 assert a['nodeSHA']=='b73f34aad4abf71d75c3227a1b438611badb519ae326ecec87bf0b42dbc1cceb'
 T.append(compact(zint(a,tag)))
T += [C5,C6,C7]
I=(F(0),F(0))
def plus(coeff):
 out=I
 for x in coeff:out=add(out,x)
 return out
def val(v,x):
 out=I
 for a in reversed(v):out=add(a,sc(out,x))
 return out
R=[F(1)]+[F(0)]*7
for _ in range(4):
 R=[sum(comb(j,k)*R[k]/(j-k+1) for k in range(j+1)) for j in range(8)]
mom=[r/2**k for k,r in enumerate(R)]
assert mom[:3]==[F(1),F(1),F(13,12)]
def sturm(A):
 def clean(a):
  while a and a[-1]==I:a.pop()
  return a
 K=[list(A),[sc(x,j) for j,x in enumerate(A) if j]]
 while K[-1]:
  a=list(K[-2]); b=K[-1]
  while a and len(a)>=len(b):
   shift=len(a)-len(b); q=div(a[-1],b[-1])
   for j in range(len(b)-1):
    a[j+shift]=add(a[j+shift],neg(mul(q,b[j])))
   # Polynomial Euclidean arithmetic cancels this coefficient identically.
   a.pop();clean(a)
  if not a:
   if len(b)>1:raise ArithmeticError('possible nontrivial gcd or repeated root')
   return K
  if not sgn(a[-1]):raise ArithmeticError('remainder degree may drop')
  K.append([neg(x) for x in a])
 return K
def variations(A):
 S=[]
 for a in A:
  ss=sgn(a)
  if not ss and a!=I:raise ArithmeticError('ambiguous sign')
  if ss:S.append(ss)
 return sum(a!=b for a,b in zip(S,S[1:]))
def isolate(A,ans):
 if ans["positiveRootCount"]==0:return []
 bound=F(1)+max(max(map(abs,c)) for c in A[:-1])/min(map(abs,A[-1]))
 bound=F(bound.__ceil__()+1)
 if ans["method"]=="Descartes":
  a,b=F(0),bound; d=sgn(val(A,a))
  if not d or sgn(val(A,b))!=-d:return None
  for _ in range(42):
   candidates=[(a+b)/2,(3*a+b)/4,(a+3*b)/4]
   m=next((m for m in candidates if sgn(val(A,m))),None)
   if m is None:break
   if sgn(val(A,m))==d:a=m
   else:b=m
  return [[str(2*a),str(2*b)]]
 K=sturm(A)
 def count_at(x):return variations([val(z,x) for z in K])
 def boxes(a,b,ca,cb,n):
  if ca==cb:return []
  if n==0:return [[str(2*a),str(2*b),ca-cb]]
  for m in [(a+b)/2,(3*a+b)/4,(a+3*b)/4]:
   try:cm=count_at(m)
   except ArithmeticError:continue
   assert ca>=cm>=cb
   return boxes(a,m,ca,cm,n-1)+boxes(m,b,cm,cb,n-1)
  return [[str(2*a),str(2*b),ca-cb]]
 return boxes(F(0),bound,count_at(F(0)),count_at(bound),38)
def report(y):
 A=[plus(sc(T[j],comb(j,k)*mom[j-k]*y**(j-k)) for j in range(k,8)) for k in range(8)]
 ans=dict(y=str(y),coefficientSigns=[sgn(z) for z in A],
          probes={str(x): list(map(str,val(A,x))) for x in (F(0),F(1,2),F(1),F(10),F(500))})
 try:
  V=variations(A)
  if V<=1:
   ans.update(method='Descartes',positiveRootCount=V)
  else:
   K=sturm(A)
   ans.update(method='intervalSturm',positiveRootCount=variations([v[0] for v in K])-variations([v[-1] for v in K]))
 except ArithmeticError as e:ans.update(method='unresolved',reason=str(e))
 if "positiveRootCount" in ans:
  try:ans["xi_isolating_intervals"]=isolate(A,ans)
  except ArithmeticError:ans["xi_isolating_intervals"]=None
 print(json.dumps(ans,separators=(',',':')))
def cover(maxdepth):
 assert 0<=maxdepth<=14
 # All shifts W=w+yX have mean z=w+y. Their normalized moment sequence
 # is nonnegative/log-convex with m_1=1, hence m_j<=m_7, j<=7.
 P=[max(F(0),h) for l,h in T]
 Z=F(1)
 while sum(P[j]*Z**(j-7) for j in range(7))>=-T[7][1]:
  Z*=2
 assert Z<=4096
 def coeff_box(l,h):
  return [plus(mul(sc(T[j],comb(j,k)*mom[j-k]),(l**(j-k),h**(j-k))) for j in range(k,8)) for k in range(8)]
 def rec(l,h,n):
  A=coeff_box(l,h)
  try:
   V=variations(A)
   if V<=1:return [(l,h,V)]
   K=sturm(A)
   return [(l,h,variations([v[0] for v in K])-variations([v[-1] for v in K]))]
  except ArithmeticError:
   if n==maxdepth:return [(l,h,None)]
   m=(l+h)/2
   return rec(l,m,n+1)+rec(m,h,n+1)
 out=[]
 for l,h,v in rec(F(0),Z,0):
  if out and out[-1][1]==l and out[-1][2]==v:out[-1]=(out[-1][0],h,v)
  else:out.append((l,h,v))
 print(json.dumps(dict(outer_none_from=str(Z),coverage=[[str(l),str(h),v] for l,h,v in out],
                       legend='null = unresolved on entire closed gauge box; no count asserted')))
if sys.argv[2:3]==["--export"]:
 print(json.dumps({"coefficients":[list(map(str,c)) for c in T]}));sys.exit(0)
if sys.argv[2:3]==['--cover']:
 cover(int(sys.argv[3]) if len(sys.argv)>3 else 10)
else:
 for y in map(F,sys.argv[2:] or ['1','1/10','1/100','3','4']):report(y)
