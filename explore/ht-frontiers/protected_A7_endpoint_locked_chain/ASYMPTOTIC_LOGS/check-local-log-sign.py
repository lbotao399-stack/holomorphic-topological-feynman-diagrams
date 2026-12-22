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



def coeff(key,vpower,mask):
 # y=1−u for compact determinant, original coefficient i corresponds x^i
 return sum((-1)**(mask^s).bit_count()*int(v[key][16*(1-vpower)+15-s]) for s in range(16) if s&~mask==0)
b0=coeff('d',1,0)
bs=[coeff('d',0,1<<j) for j in range(4)]
aa=coeff('a',0,0)
assert b0>0 and min(bs)>0 and aa>0
from itertools import product



def test(R,V,tau):
 rr=V+tau
 A=sum(abs(coeff('a',m,M)-251*coeff('d',m,M))*V**m*R**M.bit_count() for m,M in product(range(2),range(16)) if (m,M)!=(0,0))/aa
 
 E=G=F(0)
 for j,b in enumerate(bs):
  ej=gj=0
  for m,M in product(range(2),range(16)):
   if not M>>j&1 or (m,M)==(0,1<<j):continue
   k=M.bit_count()-1;c=F(abs(coeff('d',m,M)),(k+1)*b)
   ej+=c*V**m*R**k;gj+=k*c*V**m*R**k
  E=max(E,ej);G=max(G,gj)
 assert min(bs)==max(bs)==b0
 if not(rr/(1-E)<R and rr/R*G/(1-E)**2<1):return None
 rho=rr/(1-E)
 def poch(k):return prod(F(2*j+3,2) for j in range(k))
 W=[F(0)]*2401
 from math import factorial
 for j in range(2401):
  e=inds(j,7); al=tuple(6-u for u in e); d=sum(al)
  W[j]=rho**d*(1+R)**sum(e)*F(10,16*factorial(d+5))*prod(poch(k) for k in al)
 N=sum(abs(c)*V**(6-k)*W[j] for k,row in enumerate(U) for j,c in enumerate(row))
 amin=aa*(1-A-251*tau)
 if amin<=0:return None
 jac=1/(b0*(1-E-G))**4
 weight=1/(b0*(1-E))**2
 K=1/(amin*isqrt(amin.numerator//amin.denominator))
 C=720*10**28*N*jac*weight*K*(b0*rr)**5/(b0*tau)**6
 return C/V**7,C


x=test(F(1,8),F(1,40),F(1,600))
assert x is not None
Q,C=x
assert C<36*10**18 and Q<6*10**30
X=F(13,10**6)
L=F(502840)-sum(F(j+1)*X**(k-2) for k,j in ((3,1742006326),(4,201045613285),(5,33358188968325),(6,12723126211208849)))
assert L-Q*X**5/(9*(1-40*X))>200000
print("PASS B(v)/(pi^2 v^2)>200000 for real 0<|v|<=13e-6")
