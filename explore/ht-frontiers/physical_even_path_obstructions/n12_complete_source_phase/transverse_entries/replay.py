import hashlib,json,sys
from fractions import Fraction as F
from math import comb
from itertools import product
from pathlib import Path
raw=Path(sys.argv[1]).read_bytes()
C=[tuple(map(F,t)) for t in json.loads(raw)['coefficients']]
assert hashlib.sha256(raw).hexdigest()=='9d9a36e992b58200cd7c3a1575bf21b8bd82be7ee757ab25f2a6e3ca13e54d20'
print('input SHA',hashlib.sha256(raw).hexdigest())
def s(x,q):return tuple(sorted(t*q for t in x))
def add(p):return tuple(sum(x[i] for x in p) for i in (0,1))
def mul(a,b):
 z=[x*y for x,y in product(a,b)];return min(z),max(z)
def bern(P,a,b):
 n=len(P)-1
 rows=[add([s(v,sum(F(comb(k,h)*comb(i,h),comb(n,h))*a**(k-h)*(b-a)**h for h in range(min(i,k)+1))) for k,v in enumerate(P)]) for i in range(n+1)]
 return min(r[0] for r in rows),max(r[1] for r in rows)
def sg(x):return 1 if x[0]>0 else -1 if x[1]<0 else 0
M=[F(1)]+[F(0)]*7
for _ in range(4):M=[sum(M[j]*F(comb(k,j),k-j+1) for j in range(k+1)) for k in range(8)]
M=[v/2**k for k,v in enumerate(M)]
assert M[:3]==[1,1,F(13,12)]
B=[s(c,m) for c,m in zip(C,M)]
D=[s(C[k],k*M[k-1]) for k in range(1,8)]
N=[s(B[k],k) for k in range(1,8)]
out={}
for name,l,u in [('low_y',F('0.00196'),F('0.00198')),('high_y',F('7.7'),F('8.2'))]:
 a,b=l,u
 z=sg(bern(B,l,l));assert z and sg(bern(B,u,u))==-z
 for _ in range(24):
  h=(a+b)/2
  if sg(bern(B,h,h))==z:a=h
  else:b=h
 l=a;a,b=l,u
 for _ in range(24):
  h=(a+b)/2
  if sg(bern(B,h,h))==-z:b=h
  else:a=h
 u=b
 assert l<u and sg(bern(B,l,l))==z and sg(bern(B,u,u))==-z
 num=bern(N,l,u);den=bern(D,l,u)
 assert sg(num)==sg(den)==z*-1
 quo=mul(mul(num,(1/den[1],1/den[0])),(2*l*l,2*u*u))
 # Bound 2 y² B'−r A_w with the same c_k kept jointly in both terms.
 def test(r,lower):
  n=8
  def wt(i,k):
   return sum(F(comb(k,h)*comb(i,h),comb(n,h))*l**(k-h)*(u-l)**h for h in range(min(k,i)+1))
  ab=[add([s(C[k], k*(2*M[k]*wt(i,k+1)-r*M[k-1]*wt(i,k-1))) for k in range(1,8)]) for i in range(9)]
  return all(sg(x)==sg(den)*(1 if lower else -1) for x in ab)
 a,b=quo
 for _ in range(24):
  h=(a+b)/2
  if test(h,True):a=h
  else:b=h
 qlo=a
 a,b=quo
 for _ in range(24):
  h=(a+b)/2
  if test(h,False):b=h
  else:a=h
 quo=(qlo,b)
 out[name]={'y':list(map(str,[l,u])),'g':list(map(str,[1/u,1/l])), 'Bprime':list(map(str,num)), 'Aw':list(map(str,den)), 'dXi_dg':list(map(str,quo))}
 for key,r in out[name].items():print(name,key,*[float(F(x)) for x in r])
Path('receipt.json').write_text(json.dumps(out,indent=2)+'\n')
