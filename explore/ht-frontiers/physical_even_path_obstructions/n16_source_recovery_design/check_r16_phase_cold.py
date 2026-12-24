"""Cold phase signs: only 2 frozen JSON inputs, no original gate/production imports."""
import argparse,hashlib,json,sys
from fractions import Fraction as F
from math import factorial,comb
from itertools import product
from pathlib import Path
sys.set_int_max_str_digits(0)
p=argparse.ArgumentParser();p.add_argument('box',type=Path);p.add_argument('config',type=Path);p.add_argument('--check-seal',action='store_true');a=p.parse_args()
def read(p,h):
 b=p.read_bytes();assert hashlib.sha256(b).hexdigest()==h
 return json.loads(b)
sha='d859fadd369da2a97df9610816d338d546916eb4d20fc47130c2f3efb6036ca0'
D=read(a.box,sha); C=read(a.config,'077b9e82b9172b96d8d5886984aef98c5b419af61485df186a66a8336a258db8')
assert D['normalization']=='10^28 r^-7 Q(r,rz,0)' and D['t']=='1/4' and C['coefficient_sha']==sha and C['uniforms']==8
if a.check_seal:
 seal=a.box.parent/'DIRECTED_ACCEPTED.sha256'
 b=seal.read_bytes();assert hashlib.sha256(b).hexdigest()=='8bbce6db41c9f9bbcf1e3ebdd38baf79e34155e449ff2829280c2f47bc08e100'
 items=dict((n,h) for h,n in [line.split('  ') for line in b.decode().splitlines()])
 assert len(items)==25 and items.pop(a.box.name)==sha and items==D['pins']
 assert all(hashlib.sha256((a.box.parent/n).read_bytes()).hexdigest()==h for n,h in items.items())
N=1<<96
def outward(q):
 l,u=map(F,q);return F((l*N).__floor__(),N),F((u*N).__ceil__(),N)
L=list(map(outward,D['coefficients']));assert L[0][1]<0 and L[-1][1]<0
M=[F(factorial(k),4**k*factorial(k+8))*sum((-1)**(8-i)*comb(8,i)*i**(8+k) for i in range(9)) for k in range(8)]
def support(q):
 return tuple(sum(sorted([z*l,z*u])[j] for z,(l,u) in zip(q,L)) for j in range(2))
def powers(k,l,u,n):
 # Bernstein of (l+(u-l)x)^k by binomial expansion in native Bernstein degree k
 # and explicit elevation to n. Different implementation from the gate runner.
 return [sum(F(comb(k,i)*comb(n-k,j-i),comb(n,j))*l**(k-i)*u**i
          for i in range(max(0,j-n+k),min(j,k)+1)) for j in range(n+1)]
def bounds(T,x,y,degree,sg):
 nx,ny=degree
 Bx=[powers(i,*x,nx) for i in range(nx+1)]
 By=[powers(j,*y,ny) for j in range(ny+1)]
 return min(support([sg*sum(v*Bx[i][I]*By[j][J] for i,j,v in t) for t in T])[0]
            for I,J in product(range(nx+1),range(ny+1)))
def W(name,T,x,y,d,sg=1):
 q=bounds(T,x,y,d,sg); assert q>0,(name,q)
 print(name,'strict',float(q))
def pt(w,y):
 return support([sum(comb(k,j)*M[j]*w**(k-j)*y**j for j in range(k+1)) for k in range(8)])
d,e,Lh,Uh=map(F,[C[k] for k in ('delta','edge','pureLower','pureUpper')]);mid=lambda a,b:(a+b)/2
lo,lu=map(F,C['lowBracket']);hi,hu=map(F,C['highBracket']);z=(F(0),F(0))
assert 0<lo<lu<=d<e<=hi<hu and 3*d<Lh<Uh
single=lambda f:[f(k) for k in range(8)]
W('P prime low',single(lambda k:[(k-1,0,k)] if k else []),(0,3*d),z,(6,0))
assert pt(d,0)[0]>0>pt(Uh,0)[1]
for l,u in [(d,mid(d,Lh)),(mid(d,Lh),Lh)]:
 W('P middle',single(lambda k:[(k,0,1)]),(l,u),z,(7,0))
W('P reciprocal prime',single(lambda k:[(6-k,0,7-k)] if k<7 else []),(0,1/Lh),z,(6,0))
W('B prime low',single(lambda k:[(k-1,0,k*M[k])] if k else []),(0,d),z,(6,0))
assert pt(0,lo)[1]<0<pt(0,lu)[0] and pt(0,hi)[0]>0>pt(0,hu)[1] and pt(0,e)[0]>0
for l,u in [(d,mid(d,e)),(mid(d,e),e)]:
 W('G middle',single(lambda k:[(k-j,j,comb(k,j)*M[j]) for j in range(k+1)]),(0,d),(l,u),(7,7))
W('reciprocal G derivative w',single(lambda k:[(k-j-1,6-j,(k-j)*comb(k,j)*M[j]) for j in range(k)]),(0,d),(0,1/e),(6,6),-1)
W('reciprocal G derivative s',single(lambda k:[(k-j,6-j,(7-j)*comb(k,j)*M[j]) for j in range(min(k,6)+1)]),(0,d),(0,1/e),(7,6))
print('g early/late brackets',list(map(str,(1/hu,1/hi,1/lu,1/lo))))
tracked=None; first_negative=None
for i in range(24000,26000):
 x=F(i,1000); v=pt(x/4,1)
 if v[0]>0:tracked=x
 if v[1]<0:
  first_negative=x
  break
assert tracked is not None and first_negative is not None and tracked<first_negative
print('unit gauge directed raw source bracket',str(tracked),str(first_negative))
