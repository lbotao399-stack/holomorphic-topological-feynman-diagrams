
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
from math import factorial




from itertools import product
def smax(M):
 k=M.bit_count()
 return F(1,k**k) if k else F(1)
def rd(V,T):
 R=V+T
 D=sum(F(abs(coeff('d',m,M)),b0)*V**m*R**M.bit_count()*smax(M) for m,M in product(range(2),range(1,16)) if m or M.bit_count()>1)
 A=sum(F(abs(coeff('a',m,M)-251*coeff('d',m,M)),aa)*V**m*R**M.bit_count()*smax(M) for m,M in product(range(2),range(16)) if (m,M)!=(0,0))
 return D,A

V=F(1,200);T=F(1,450);D,A=rd(V,T);R=V+T
ap=1-A-251*(T+D)
assert T>D and ap>F(8,25)
def poch(k):return prod((F(2*j+3,2) for j in range(k)),start=F(1))
W=[]
for j in range(2401):
 e=inds(j,7);al=tuple(6-u for u in e);k=sum(al)
 W.append(R**k*(1+R)**sum(e)*F(10,16*factorial(k+5))*prod(poch(u) for u in al))
N=sum(abs(c)*V**(6-k)*W[j] for k,row in enumerate(U) for j,c in enumerate(row))
amin=aa*ap
C=720*10**28*N/(amin*isqrt(amin.numerator//amin.denominator))*R**5*T/(b0*(T-D))**7
assert C<702*10**6 and C/V**9<36*10**28
X=F(29,10**5)
assert 2*201045613285*X <1742006327
P=F(502840)-1742006327*X+201045613285*X**2
L=P-sum(j*X**(k-2) for k,j in ((5,33358188968326),(6,12723126211208850),(7,889674562998730719)))
tail=C/V**9*X**7/(9*(1-X/V))
print(float(L-tail))
assert L-tail>6000
print("PASS B(v)/(pi^2 v^2)>6000 on real 0<|v|<=29/100000")

loX=F(31,10**5); hiX=F(49,10**5)
J=[(1,502840),(-1,1742006326),(1,201045613285),(-1,33358188968325),(-1,12723126211208849),(-1,889674562998730718),(1,3961568989619960199)]
def upper(x):
 return sum((a+1 if sg>0 else -a)*x**i for i,(sg,a) in enumerate(J))+C/V**9*x**7/(9*(1-x/V))
# Upper function is convex on loX..hiX: retain positive polynomial quadratic and discard positive tail and degree-six curvature.
assert 2*(J[2][1]+1)>sum(i*(i-1)*J[i][1]*hiX**(i-2) for i in (3,4,5))
assert upper(loX)<-7000 and upper(hiX)<-7000
# Uniform negative derivative of B(v)/(pi^2 v^2) on [0,loX].
# Derivative of all unknown terms is bounded by derivative of unsigned geometric envelope.
tailprime=C/(9*V**9)*(7*loX**6/(1-loX/V)+loX**7/(V*(1-loX/V)**2))
assert -J[1][1]+2*(J[2][1]+1)*loX+6*(J[6][1]+1)*loX**5+tailprime<-10**9
print("PASS exactly one simple positive root in (29e-5,31e-5), and B/(pi^2 v^2)<-7000 on [31e-5,49e-5]")
