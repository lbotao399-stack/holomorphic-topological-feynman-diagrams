
from fractions import Fraction as F
import json,hashlib,base64,lzma,sys
from math import prod,isqrt
v=json.load(open(sys.argv[1]))
assert hashlib.sha256(json.dumps(v,sort_keys=True,separators=(',',':')).encode()).hexdigest()=='e0c19f627cfe9cfad3f45506bf401ee4d0518b16a60e3b9ed2d5a092999123e8'
A,D=[[int(v[k][int(f'{i:04b}'[::-1],2)]) for i in range(16)] for k in ('a','d')]
assert min(A+D)>0
def inds(i,s):return tuple(i//s**(3-k)%s for k in range(4))
def idx(x,s):return ((x[0]*s+x[1])*s+x[2])*s+x[3]
def conv(P,n,Q): 
 m=n+1;R=[0]*m**4; o=[idx(inds(i,2),m) for i in range(16)]
 for i,v in enumerate(P):
  if v:
   p=idx(inds(i,n),m)
   for k,w in enumerate(Q):R[p+o[k]]+=v*w
 return R
def envelope(P,deg,aexp,dexp,mult):
 assert aexp+dexp==deg+2
 den=[1];s=1
 for i in range(aexp+dexp):
  den=conv(den,s,A if i<aexp else D);s+=1
 assert min(den)>0 and len(den)==(deg+3)**4
 dims=[deg+1]*4;num=list(map(abs,P));pw=[81,18,1]
 for axis in range(4):
  sd=prod(dims[axis+1:]);f=sd*dims[axis];g=f+2*sd
  out=[0]*(len(num)//f*g)
  for i in range(len(num)//f):
   for j in range(f):
    v=num[i*f+j]
    if v:
     for k,c in enumerate(pw):out[i*g+j+k*sd]+=c*v
  num=out;dims[axis]+=2
 m=max((F(v,w) for v,w in zip(num,den)))
 astar=min(a*9**sum(inds(i,2)) for i,a in enumerate(A))
 return m*abs(mult)/ (9**8*isqrt(astar))




from math import floor
def getlayers():
 for i in range(7):
  assert sys.stdin.readline().strip()==f'U{i}'
  e=[]
  for row in sys.stdin:
   if row.strip()=='END':break
   e.append(row.strip())
  m=manifest[f'U{i}']; xz=base64.b64decode(''.join(e),validate=True);raw=lzma.decompress(xz)
  assert hashlib.sha256(xz).hexdigest()==m['xz_sha256'] and hashlib.sha256(raw).hexdigest()==m['raw_sha256']
  j=json.loads(raw);assert j['theta_power']==i and j['active_degree']==6 and len(j['T'])==2401
  yield list(map(int,j['T']))
manifest=json.load(open(sys.argv[2]))['files']
U=list(getlayers())



from math import comb,factorial
a=int(v['a'][31]); b0=int(v['d'][15])
bs=[int(v['d'][16+15-(1<<j)]) for j in range(4)]
assert int(v['d'][31])==0 and min(bs)>0 and a>0 and b0>0
def poch(k):return prod((F(2*j+3,2) for j in range(k)),start=F(1))

from collections import defaultdict
def add(A,B,fac=1):
 R=defaultdict(F,A)
 for e,c in B.items():R[e]+=fac*c
 return R
def mul(A,B):
 R=defaultdict(F)
 for e,c in A.items():
  for f,d in B.items():R[tuple(x+y for x,y in zip(e,f))]+=c*d
 return R
def mon(j):
 return tuple(int(i==j) for i in range(5))


from math import isqrt,lcm
from functools import lru_cache
from itertools import product
K=21
R=32
ws=[R**k for k in range(5)]
def code(e):return sum(w*j for w,j in zip(ws,e))
def decode(i):return tuple(i//w%R for w in ws)
def conv(P,Q,cap):
 T=[defaultdict(int) for _ in range(cap+1)]
 for i,p in enumerate(P):
  if i>cap or not p:continue
  for j,q in enumerate(Q[:cap-i+1]):
   if not q:continue
   w=T[i+j]
   for a,c in p.items():
    for b,d in q.items():w[a+b]+=c*d
 return T
def cp(key,m,M):
 return sum((-1)**(M^j).bit_count()*int(v[key][16*(1-m)+15-j]) for j in range(16) if j&~M==0)
def raw(key,floor):
 arr=[defaultdict(int) for _ in range(6)]
 for m,M in product(range(2),range(16)):
  e=(m,*(M>>i&1 for i in range(4))); d=sum(e)
  if d>=floor:arr[d][code(e)]=cp(key,m,M)
 return arr
A=raw('a',1);D=raw('d',2)
N=[defaultdict(int) for _ in range(K+1)]
for m in range(7):
 for j,c in enumerate(U[6-m]):
  if not c:continue
  e=inds(j,7);al=tuple(6-u for u in e);left=K-m-sum(al)
  if left<0:continue
  for f in product(*(range(min(i,left)+1) for i in e)):
   depth=sum(f)
   if depth<=left:
    ix=(m,*(x+y for x,y in zip(al,f)))
    N[sum(ix)][code(ix)]+=c*(-1)**depth*prod(comb(x,y) for x,y in zip(e,f))
assert all(b==b0 for b in bs)
@lru_cache(None)
def odd(k):return prod(range(3,2*k+2,2))
@lru_cache(None)
def scale_weights(n,j,m):
 z=n-m
 if z<0:return 0
 p=7+j
 # factored common denominator factorial(6+j+n)*2^(n+1+j)*b0^(1+j)
 return (-1)**z*comb(p+z-1,z)*2**m*(factorial(6+j+n)//factorial(6+j+z))
def angular(poly,n,j):
 Z=0
 for q,c in poly.items():
  if not c:continue
  m,*e=decode(q)
  w=scale_weights(n,j,m)
  if w:Z+=c*w*prod(odd(k) for k in e)
 return F(Z,factorial(6+j+n)*2**(n+1+j)*b0**(1+j))
ns=(9,10,11)
out={n:F(0) for n in ns}
W=N
for j in range(max(ns)-1):
 P=W
 f=F(1)
 for i in range(max(ns)-1-j):
  for n in ns:
   if j+i<=n-2:
    out[n]+=f*(-1)**j*comb(6+j,j)*angular(P[n+1+j],n,j)
  f*=F(-2*(i+1)-1,2*(i+1)*a)
  P=conv(P,A,K)
 W=conv(W,D,K)
for n,S in out.items():
 val2=(720*10**28)**2*S**2/F(16**2*a**3*prod(bs)**3)
 sign=-1 if S>0 else 1
 fl=isqrt(val2.numerator//val2.denominator)
 assert F(fl**2)<val2<F((fl+1)**2)
 assert type(S) is F and (sign,fl)=={9:(-1,185796594716231729115),10:(1,3688749278039360434066),11:(-1,40560903741815227917411)}[n]
 print(n,sign,fl,flush=True)
