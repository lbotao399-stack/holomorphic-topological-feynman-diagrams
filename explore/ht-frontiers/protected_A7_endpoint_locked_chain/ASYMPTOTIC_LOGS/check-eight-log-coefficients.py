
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

from math import isqrt
K=15
def fullmul(A,B):
 R=defaultdict(F)
 for e,c in A.items():
  if not c:continue
  for f,d in B.items():
   if not d:continue
   w=tuple(x+y for x,y in zip(e,f))
   if sum(w)<=K:R[w]+=c*d
 return R
def degree(P,q):return {e:c for e,c in P.items() if sum(e)==q and c}
N=defaultdict(F)
for m in range(min(K,6)+1):
 for n,c in enumerate(U[6-m]):
  if not c:continue
  e=inds(n,7); al=tuple(6-u for u in e); left=K-m-sum(al)
  if left<0:continue
  from itertools import product
  for f in product(*(range(min(i,left)+1) for i in e)):
   jf=sum(f)
   if jf<=left:
    N[m,*(x+y for x,y in zip(al,f))]+=c*(-1)**jf*prod(comb(x,y) for x,y in zip(e,f))
def cp(key,m,M):
 return sum((-1)**(M^j).bit_count()*int(v[key][16*(1-m)+15-j]) for j in range(16) if j&~M==0)
def raw(key):
 return {(m,*(M>>i&1 for i in range(4))):cp(key,m,M) for m in range(2) for M in range(16)}
A={e:c/F(a) for e,c in raw('a').items() if sum(e)>0 and c}
D={e:c for e,c in raw('d').items() if sum(e)>1 and c}
one={(0,)*5:F(1)}
AN=N.copy(); W=N.copy(); f=F(1)
for i in range(1,K-2):
 f*=F(-2*i-1,2*i)
 W=fullmul(W,A)
 AN=add(AN,W,f)
Ws=[AN]
for j in range(1,K-2):Ws.append(fullmul(Ws[-1],D))
def logs(P,p,n):
 S=F(0)
 for (m,*e),c in P.items():
  j=n-m
  if j<0 or not c:continue
  assert p+j==sum(e)+6
  S+=c*F((-1)**j*comb(p+j-1,j)*b0**j,factorial(p+j-1))*prod(poch(u)/b**u for u,b in zip(e,bs))
 return S
expected={2:(1,502840),3:(-1,1742006326),4:(1,201045613285),5:(-1,33358188968325),6:(-1,12723126211208849),7:(-1,889674562998730718),8:(1,3961568989619960199)}
for n in range(2,K):
 S=sum((-1)**j*comb(6+j,j)*logs(degree(Ws[j],n+1+j),7+j,n) for j in range(n-1) if n+1+j<=K)
 # powers of D2 increase total degree by 2, but denominator also increases, so n through 4 needs K>=2n-1
 if 2*n-1>K:continue
 coef2=(720*10**28)**2*S**2/F(16**2*a**3*prod(bs)**3)
 sgn=-1 if S>0 else 1
 fl=isqrt(coef2.numerator//coef2.denominator)
 assert F(fl**2)<coef2<F((fl+1)**2)
 assert type(S) is F and type(coef2) is F and (sgn,fl)==expected[n]
 print(n,sgn,fl)

X=F(1,10**4)
lo=F(502840)-sum(F(j+1)*X**(k-2) for k,(sg,j) in expected.items() if k>2)
tail=F(36*10**18,9)*40**9*X**7/(1-40*X)
assert lo-tail>220000
print("PASS strict B/(pi^2 v^2)>220000 on real 0<|v|<=1e-4")
