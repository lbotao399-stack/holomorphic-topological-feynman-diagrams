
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




LOW=F(5,4);V=F(7,4);lo=F(1,10);hi=F(9,20)
assert bounds('d',V,lo,lo)>F(3,8)*aa
assert bounds('d',V,hi,hi,-1)>F(8,1000)*aa
assert bounds('p',V,lo,hi)>F(61,100)*aa
assert bounds('a',V,lo,hi)>F(33,100)*aa
print("PASS full angular branch through v=7/4")
from sympy import Poly,symbols,resultant,sqf_list
r,t=symbols('r v')
for ss in ([F(1,4)]*4,[F(1,3),F(1,3),F(1,3),0]):
 D=sum(coeff('d',m,M)*t**m*r**M.bit_count()*prod(ss[j] for j in range(4) if M>>j&1) for m,M in product(range(2),range(16)))
 A=sum(coeff('a',m,M)*t**m*r**M.bit_count()*prod(ss[j] for j in range(4) if M>>j&1) for m,M in product(range(2),range(16)))
 fac,ff=sqf_list(Poly(resultant(A,D,r),t))
 assert fac>0 and len(ff)==1 and ff[0][1]==2 and min(ff[0][0].all_coeffs())>0
print("PASS no a/d determinant coincidence for any positive real v on balanced and three-axis equal-angle rays")
