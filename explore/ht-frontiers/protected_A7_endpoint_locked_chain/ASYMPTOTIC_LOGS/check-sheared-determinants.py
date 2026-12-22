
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




def coeff(key,vpower,mask):
 # y=1−u for compact determinant, original coefficient i corresponds x^i
 return sum((-1)**(mask^s).bit_count()*int(v[key][16*(1-vpower)+15-s]) for s in range(16) if s&~mask==0)
b0=coeff('d',1,0)
bs=[coeff('d',0,1<<j) for j in range(4)]
aa=coeff('a',0,0)
assert b0>0 and min(bs)>0 and aa>0
from itertools import product


for Q in (12,):
 R=V=F(1,Q); H=251
 A=sum(abs(coeff('a',m,M)-H*coeff('d',m,M))*V**m*R**M.bit_count() for m,M in product(range(2),range(16)) if (m,M)!=(0,0))/aa
 E=G=0
 for j,b in enumerate(bs):
  ej=gj=0
  for m,M in product(range(2),range(16)):
   if not M>>j&1 or (m,M)==(0,1<<j):continue
   k=M.bit_count()-1; c=F(abs(coeff('d',m,M)),(k+1)*b)
   ej+=c*V**m*R**k;gj+=k*c*V**m*R**k
  E=max(E,ej);G=max(G,gj)
 assert A<F(42,100) and E<F(45,100) and G<F(21,100)
 assert F(12,22)/(1-E)<1 and F(12,22)*G/(1-E)**2<1
 assert min(bs)==b0
 print("PASS B analytic on complex |v|<1/22 by a-251d shear")
for j,(fac,p,q) in enumerate(((576,417917792,167375917),(64,376000625,502127751),(64,751876000,502127751),(64,626500750,502127751))):
 M=1<<j
 aa0=coeff('a',1,0); aaj=coeff('a',0,M); aac=coeff('a',1,M)
 dc=coeff('d',1,M)
 assert (aa*bs[j],aa*dc+aa0*bs[j]-b0*aaj,aa0*dc-b0*aac)==(fac*q*q,2*fac*p*q,fac*p*p)
print("PASS four radial vertex elimination polynomials are exact perfect squares (candidate obstruction only)")
