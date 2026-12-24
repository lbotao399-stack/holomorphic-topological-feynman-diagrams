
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

from sympy import ZZ
from sympy.polys.rings import ring
rr,*x=ring('a,b,c,d',ZZ)

from math import factorial
coef_bytes=open(sys.argv[3],'rb').read()
assert hashlib.sha256(coef_bytes).hexdigest()=="0f577af207182a0a626a6837e6a4bc712445ce35f2505f7f2bba7e8c05f4370d"
C=json.loads(coef_bytes)
assert len(C)==196 and all(type(c)==int for c in C)
scale=10**6
def residue(T):
 def dd(k):
  return rr.from_dict({tuple(i>>j&1 for j in range(4)):int(v[k][i])+T*int(v[k][16+i]) for i in range(16)})
 A,D=dd('a'),dd('d')
 H=[sum(t*T**k for k,t in enumerate(p)) for p in zip(*U)]
 h=rr.from_dict({inds(i,7):z for i,z in enumerate(H) if z})
 ad=A*D
 P=2*scale*ad*h
 for j in range(4):
  d={}
  for e,z in h.items():
   i=e[j]
   for k in range(1,8):
    et=(*e[:j],k,*e[j+1:])
    d[et]=d.get(et,0)+C[(j*7+k-1)*7+i]*z
  Q=rr.from_dict({e:z for e,z in d.items() if z})
  assert all(e[j]>=1 and e[j]<=7 and all(u<=6 for k,u in enumerate(e) if k!=j) for e in Q)
  P+=2*ad*Q.diff(x[j])-3*A.diff(x[j])*D*Q-14*A*D.diff(x[j])*Q
 return P
p=residue(1)
assert len(p)==9**4 and min(p.values())>0
print('PASS fixed θ=1 full four-axis signed IBP: all 6561 integer active coefficients strictly positive',flush=True)

from itertools import product
pfs=[p]+[residue(t) for t in range(2,10)]
ds=[]
while pfs:
 ds.append(pfs[0])
 pfs=[b-a for a,b in zip(pfs,pfs[1:])]
d=8;cc=[0]*(d+1); falling=[1]
for k in range(d+1):
 f=factorial(d)//factorial(k)
 for i,w in enumerate(falling): cc[i]+=f*w*ds[k]
 nxt=[0]*(k+2)
 for j,w in enumerate(falling):nxt[j]-=k*w;nxt[j+1]+=w
 falling=nxt
def guard(num,den):
 return min(cc[0][e]*den**8-sum(abs(P.get(e,0))*num**i*den**(8-i) for i,P in enumerate(cc[1:],1)) for e in cc[0])

from math import comb,lcm
l=lcm(*(comb(8,i) for i in range(9)))
def bern(a,b,den):
 K=[[sum(comb(i,j)*a**(i-j)*(b-a)**j*den**(8-i)*comb(k,j)*(l//comb(8,j)) for j in range(min(i,k)+1)) for i in range(9)] for k in range(9)]
 for e in cc[0]:
  c=[P.get(e,0) for P in cc]
  if any(sum(t*z for t,z in zip(k,c))<=0 for k in K):return False
 return True

assert bern(-1,1,50)
print("PASS all exact active/parameter Bernstein coefficients positive; A7(theta)<0 on [49/50,51/50].")
