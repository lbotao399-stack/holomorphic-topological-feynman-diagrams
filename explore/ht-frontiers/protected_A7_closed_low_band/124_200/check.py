
import json,hashlib,base64,lzma,sys
v=json.load(open(sys.argv[1]))
assert hashlib.sha256(json.dumps(v,sort_keys=True,separators=(',',':')).encode()).hexdigest()=='e0c19f627cfe9cfad3f45506bf401ee4d0518b16a60e3b9ed2d5a092999123e8'
if not __debug__:
 raise RuntimeError("Run without Python optimization; certificate assertions must be enabled.")
for key in ("a", "d"):
 a = list(map(int, v[key]))
 assert len(a) == 32
 assert all(25*a[i]+m*a[16+i] > 0 for i in range(16) for m in (31, 50))
def inds(i,s):return tuple(i//s**(3-k)%s for k in range(4))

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

from sympy import ZZ
from sympy.polys.rings import ring
rr,*x=ring('a,b,c,d',ZZ)

from math import factorial
coef_bytes=open(sys.argv[3],'rb').read()
assert hashlib.sha256(coef_bytes).hexdigest()=="689eaa7d93929ad785984ffd795d8fa41a159fa3c447ab3bbc0d5ae48ad87f95"
C=json.loads(coef_bytes)
assert len(C)==392 and all(type(c)==int for c in C)
scale=475*10**6
def residue(T):
 def dd(k):
  return rr.from_dict({tuple(i>>j&1 for j in range(4)):int(v[k][i])+T*int(v[k][16+i]) for i in range(16)})
 A,D=dd('a'),dd('d')
 H=[sum(t*T**k for k,t in enumerate(p)) for p in zip(*U)]
 h=rr.from_dict({inds(i,7):z for i,z in enumerate(H) if z})
 ad=A*D
 P=4*scale*ad*h
 for j in range(4):
  d={}
  for e,z in h.items():
   i=e[j]
   for k in range(1,8):
    et=(*e[:j],k,*e[j+1:])
    d[et]=d.get(et,0)+((50-25*T)*C[(j*7+k-1)*7+i]+(25*T-31)*C[196+(j*7+k-1)*7+i])*z
  Q=rr.from_dict({e:z for e,z in d.items() if z})
  assert all(e[j]>=1 and e[j]<=7 and all(u<=6 for k,u in enumerate(e) if k!=j) for e in Q)
  P+=2*ad*Q.diff(x[j])-3*A.diff(x[j])*D*Q-14*A*D.diff(x[j])*Q
 assert all(all(0 <= n <= 8 for n in e) for e in P)
 return P
p=residue(1)
assert all(max(e)<=8 for e in p)

from itertools import product
pfs=[p]+[residue(t) for t in range(2,11)]
ds=[]
while pfs:
 ds.append(pfs[0])
 pfs=[b-a for a,b in zip(pfs,pfs[1:])]
d=9;cc=[0]*(d+1); falling=[1]
for k in range(d+1):
 f=factorial(d)//factorial(k)
 for i,w in enumerate(falling): cc[i]+=f*w*ds[k]
 nxt=[0]*(k+2)
 for j,w in enumerate(falling):nxt[j]-=k*w;nxt[j+1]+=w
 falling=nxt
from math import comb,lcm
l=lcm(*(comb(d,i) for i in range(9)))
def bern(a,b,den):
 K=[[sum(comb(i,j)*a**(i-j)*(b-a)**j*den**(d-i)*comb(k,j)*(l//comb(d,j)) for j in range(min(i,k)+1)) for i in range(d+1)] for k in range(d+1)]
 for e in product(range(9),repeat=4):
  c=[P.get(e,0) for P in cc]
  if any(sum(t*z for t,z in zip(k,c))<=0 for k in K):return False
 return True


for A,B,N,tag in ((6,25,25,"[31/25,2]"),(24,75,100,"[31/25,7/4]"),(24,58,100,"[31/25,79/50]")):
 if bern(A,B,N):
  print("PASS all exact global signed IBP Bernstein coefficients on",tag)
  break
else:raise AssertionError("none of three prescribed overlaps certified")
