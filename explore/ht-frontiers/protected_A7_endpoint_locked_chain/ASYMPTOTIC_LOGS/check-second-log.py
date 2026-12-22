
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
def poch(k):return prod((F(2*j+3,2) for j in range(k)), start=F(1))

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
N3,N4=defaultdict(F),defaultdict(F)
for m in range(5):
 for n,c in enumerate(U[6-m]):
  e=tuple(6-u for u in inds(n,7)); k=m+sum(e)
  if k==4:N4[m,*e]+=c
  if k==3:
   N3[m,*e]+=c
   for j in range(4):
    f=tuple(u+int(i==j) for i,u in enumerate(e))
    N4[m,*f]-=(6-e[j])*c
AA={mon(0):int(v['a'][15])};DD=defaultdict(F)
for j in range(4):
 J=1<<j
 AA[mon(j+1)]=int(v['a'][31-J])-a
 DD[tuple(p+q for p,q in zip(mon(0),mon(j+1)))]=int(v['d'][15-J])-b0
 for k in range(j):
  K=1<<k
  DD[tuple(p+q for p,q in zip(mon(j+1),mon(k+1)))]=int(v['d'][31-J-K])-bs[j]-bs[k]
def logs(P,p,n):
 S=F(0)
 for (m,*e),c in P.items():
  j=n-m
  if j<0 or not c:continue
  assert p+j==sum(e)+6
  S+=c*F((-1)**j*comb(p+j-1,j)*b0**j,factorial(p+j-1))*prod(poch(u)/b**u for u,b in zip(e,bs))
 return S
S2=logs(N3,7,2)
assert S2<0
S3=logs(add(N4,mul(AA,N3),-F(3,2*a)),7,3)-7*logs(mul(N3,DD),8,3)
coef2=(720*10**28)**2*S3**2/F(16**2*a**3*prod(bs)**3)
assert S3>0 and 1742006326**2<coef2<1742006327**2
print('PASS negative second log coefficient: -L3/pi^2 within (1742006326,1742006327)')
