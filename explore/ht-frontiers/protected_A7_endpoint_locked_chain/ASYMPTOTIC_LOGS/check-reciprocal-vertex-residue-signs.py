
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
from sympy import symbols,Poly
r=symbols('r')
baseA=int(v['a'][15]); baseD=int(v['d'][15])
def pf(k):
 out=F(1)
 for j in range(k):out*=F(-3-2*j,2*(j+1))
 return out
for j in range(4):
 a1=int(v['a'][15-(1<<j)])-baseA
 d1=int(v['d'][15-(1<<j)])-baseD
 rr=-F(baseD,d1)
 assert rr<0 and d1>0
 ar=baseA+a1*rr
 assert ar>0
 co=[F(0)]*12
 for n,z in enumerate(U[0]):
  e=inds(n,7)
  if not z or any(k!=j and t!=6 for k,t in enumerate(e)):continue
  for i in range(e[j]+1):
   co[11-e[j]+i]+=z*(-1)**i*comb(e[j],i)
 M=[]
 for i in range(7):
  M.append(sum(vv*comb(k,i)*rr**(k-i) for k,vv in enumerate(co) if k>=i))
 Z=sum(M[6-i]*pf(i)*(F(a1,1)/ar)**i for i in range(7))
 assert Z != 0 and (-1 if Z>0 else 1)==(-1,1,1,1)[j]
 print(j,rr,'physical radial-residue sign',-1 if Z>0 else 1)
