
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


from math import comb,factorial
from itertools import product
def sb(k,e):
 if any(x>y for x,y in zip(e,k)):return F(0)
 return F(prod(comb(y,x) for x,y in zip(e,k)),comb(4,sum(e))*factorial(sum(e))//prod(factorial(x) for x in e))
simp=[q for q in product(range(5),repeat=4) if sum(q)==4]
def tb(k,i,lo,hi,n):
 return sum(comb(i,j)*lo**(i-j)*(hi-lo)**j*F(comb(k,j),comb(n,j)) for j in range(min(k,i)+1))
def poly(kind):
 for m,M in product(range(2),range(16)):
  e=tuple(M>>j&1 for j in range(4));n=sum(e)
  d=cp('d',m,M)
  if kind=='a':yield (m+n,n,e,(-1)**n*(cp('a',m,M)-251*d))
  elif kind=='d' and m+n>=1:yield(m+n-1,n,e,(-1)**n*d)
  elif kind=='p' and n:yield(m+n-1,n-1,e,(-1)**(n-1)*n*d)

from functools import lru_cache
sb=lru_cache(None)(sb);tb=lru_cache(None)(tb)
def bounds(kind,V,cl,ch,sign=1):
 P=list(poly(kind))
 return min(sum(sign*z*tb(i,m,LOW,V,5)*tb(j,n,cl,ch,4)*sb(k,e) for m,n,e,z in P) for i,j,k in product(range(6),range(5),simp))
def cp(key,m,M):return coeff(key,m,M)



LOW=F(3,4);V=F(4,3);lo=F(1,8);hi=F(3,5)
assert bounds('d',V,lo,lo)>F(3,8)*aa
assert bounds('d',V,hi,hi,-1)>F(38,1000)*aa
assert bounds('p',V,lo,hi)>F(38,100)*aa
assert bounds('a',V,lo,hi)>F(23,100)*aa
for j,(f,p,q) in enumerate(((576,417917792,167375917),(64,376000625,502127751),(64,751876000,502127751),(64,626500750,502127751))):
 M=1<<j
 aa0=cp('a',1,0);aaj=cp('a',0,M);aac=cp('a',1,M);dc=cp('d',1,M)
 assert dc>0
 assert (aa*bs[j],aa*dc+aa0*bs[j]-b0*aaj,aa0*dc-b0*aac)==(f*q*q,2*f*p*q,f*p*p)
# Exact failure for older fixed wide tube: v=1, c=1, angular vertex e2.
bad=sum(z for m,n,e,z in poly('a') if e[0]==e[1]==e[3]==0)
assert F(bad,aa)==-F(154747249,502127751)
print("PASS adaptive radial continuation through v=4/3; exact vertex factors and old-tube bad direction")
