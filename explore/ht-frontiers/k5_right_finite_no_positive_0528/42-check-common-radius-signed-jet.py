from fractions import Fraction as F
from math import isqrt,comb
from itertools import product
D=1<<112
def up(n,d):return -((-n)//d)
def Q(x):
 x=F(x);return x.numerator*D//x.denominator,up(x.numerator*D,x.denominator)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[1],-a[0]
def sub(a,b):return add(a,neg(b))
def mul(a,b):
 v=[i*j for i in a for j in b];return min(v)//D,up(max(v),D)
def inv(a):
 assert a[0]>0,a
 return D*D//a[1],up(D*D,a[0])
def root(a):
 assert a[0]>=0,a
 z=isqrt(a[1]*D);return isqrt(a[0]*D),z+(z*z<a[1]*D)
Z=Q(0); O=Q(1);H=Q(F(1,2))
def sc(a,x):return mul(a,Q(x))
def jq(x):return (Q(x),Z,Z)
def ja(a,b):return tuple(add(i,j) for i,j in zip(a,b))
def jn(a):return tuple(map(neg,a))
def js(a,b):return ja(a,jn(b))
def jm(a,b):
 return (mul(a[0],b[0]),add(mul(a[0],b[1]),mul(a[1],b[0])),add(add(mul(a[0],b[2]),mul(a[1],b[1])),mul(a[2],b[0])))
def jsc(a,b):return tuple(mul(i,b) for i in a)
def ji(a):
 b0=inv(a[0]);b1=neg(mul(b0,mul(a[1],b0)));b2=neg(mul(b0,add(mul(a[1],b1),mul(a[2],b0))));return b0,b1,b2
def jr(a):
 b0=root(a[0]); inv2=sc(inv(b0),F(1,2)); b1=mul(a[1],inv2); b2=mul(sub(a[2],mul(b1,b1)),inv2);return b0,b1,b2
def jp(a,n):
 if n==0:return jq(1)
 if n==1:return a
 p=jp(jm(a,a),n//2)
 return jm(p,a) if n%2 else p
def j4(a):return jr(jr(a))
def tailj(a,E):
 return tuple(add(x,(-up((E*100**i).numerator*D,(E*100**i).denominator),up((E*100**i).numerator*D,(E*100**i).denominator))) for i,x in enumerate(a))
def zm(a,b):
 return (sub(mul(a[0],b[0]),mul(a[1],b[1])),add(mul(a[0],b[1]),mul(a[1],b[0])))
def za(a,b):return ja(a[0],b[0]),ja(a[1],b[1])
def zn(a):return jn(a[0]),jn(a[1])
def zs(a,b):return za(a,zn(b))
def zcj(a):return a[0],jn(a[1])
def zjm(a,b):
 return js(jm(a[0],b[0]),jm(a[1],b[1])),ja(jm(a[0],b[1]),jm(a[1],b[0]))
def zji(a):
 d=ji(ja(jm(a[0],a[0]),jm(a[1],a[1])))
 return jm(a[0],d),jn(jm(a[1],d))
def at(x):
 a=sum(F((-1)**j)*x**(2*j+1)/(2*j+1) for j in range(50))
 b=a+x**101/101
 return Q(a)[0],Q(b)[1]
pi=sub(sc(at(F(1,5)),16),sc(at(F(1,239)),4))
rad=(Q(F('0.5315728300'))[0],Q(F('0.5315728301'))[1])
rM=(rad,O,Z);rF=(rad,O,Z)
M2=jm(rM,rM);F2=jm(rF,rF);m0=js(jq(1),M2);f0=js(jq(1),F2)
CM=jm(ja(jq(1),M2),ji(m0));CF=jm(ja(jq(1),F2),ji(f0))
def beta(C):
 z=js(C,jr(js(jm(C,C),jq(1))))
 m=jm(z,z); J=jq(1); c=F(1); M=F(1)
 for j in range(1,33):
  c*=F(2*j-3,2*j);M*=F(2*j+1,2*j+4)
  J=ja(J,jsc(jp(m,j),Q(c*M)))
 J=tailj(J,F(35,100)**33/(1-F(35,100)))
 return jsc(jm(J,ji(jr(z))),Q(F(1,16)))
B=[beta(jm(CM,CF)),jm(beta(CF),ji(jr(m0))),jm(beta(CM),ji(jr(f0)))]
pref=jm(jp(jm(m0,f0),3),jr(jm(m0,f0)))
# Exact spectator coefficients F_n, complex e-jets at e=0.
rot=root(H)
a=[(jsc(rM,rot),jsc(rM,neg(rot))),(jsc(rF,rot),jsc(rF,rot))]
b=[zjm(a[j],zji(zs(a[j],a[1-j]))) for j in (0,1)]
spec={}
for n in range(3):
 total=(jq(0),jq(0))
 for j,k in product(range(2),repeat=2):
  P= zjm(b[j],zcj(b[k])); d=zji(zs((jq(1),jq(0)),zjm(a[j],zcj(a[k]))))
  for _ in range(n): P=zjm(P,a[j])
  total=za(total,zjm(P,d))
 spec[n]=total
spec.update({-j:zcj(spec[j]) for j in (1,2)})
# Axial DFT; as in the right family, the two legs give three- or four-quarter powers.
L=512;N=80
co=Z
for i in range(7): co=root(sc(add(O,co),F(1,2)))
si=root(sub(O,mul(co,co)))
grid=[(O,Z)]
for _ in range(L-1): grid.append(zm(grid[-1],(co,si)))
assert grid[L//4][0][0]<=0<=grid[L//4][0][1] and grid[L//4][1][0]<=D<=grid[L//4][1][1]
AX=[]
for m in range(3):
 j,k=[i for i in range(3) if i!=m]
 for x,y in product((-1,1),repeat=2):
  t=[None]*3;t[m]=2*x;t[j]=-x+2*y;t[k]=-x-2*y
  AX.append((m,tuple((4 if i==m else 5)+t[i] for i in [1,2]),tuple((4 if i==m else 5)-t[i] for i in [1,2]),F(1,4)))
 for y in (-1,1):
  t=[None]*3;t[m]=0;t[j]=3*y;t[k]=-3*y
  AX.append((m,tuple((4 if i==m else 5)+t[i] for i in [1,2]),tuple((4 if i==m else 5)-t[i] for i in [1,2]),F(-1,2)))
PATS=sorted(set(p for m,p,q,w in AX)|set(q for m,p,q,w in AX))
raw={p:[] for p in PATS}
for z in grid:
 d1=ji(js(ja(jq(1),M2),jsc(rM,sc(zm(z,(rot,neg(rot)))[0],2))))
 d2=ji(js(ja(jq(1),F2),jsc(rF,sc(zm(z,(rot,rot))[0],2))))
 powers=[]
 for di in (d1,d2):
  z4=j4(di);arr=[jq(1)]
  for k in range(1,9):arr.append(jm(arr[-1],z4))
  powers.append(arr)
 for p in PATS:raw[p].append(jm(powers[0][p[0]],powers[1][p[1]]))
rho=F(4,5)
CO={}
for p in PATS:
 vals=raw[p]
 for n in range(N+2):
  a=(Z,Z,Z);b=(Z,Z,Z)
  for j,v in enumerate(vals):
   co,si=grid[(-j*n)%L]
   a=ja(a,jsc(v,co));b=ja(b,jsc(v,si))
  alias=2*4**8*rho**(L-n)/(1-rho**L)
  a=tailj(jsc(a,Q(F(1,L))),alias);b=tailj(jsc(b,Q(F(1,L))),alias)
  CO[p,n]=(a,b)
def ff(p,n):return CO[p,n] if n>=0 else zcj(CO[p,-n])
C={s:Q(F(1,2) if s==0 else F(-1,4)) for s in (-1,0,1)}
K=[(s,t,(jsc(spec[s-t][0],mul(C[s],C[t])),jsc(spec[s-t][1],mul(C[s],C[t])))) for s,t in product((-1,0,1),repeat=2)]
def ip(p,q,n):
 x=jq(0)
 for s,t,k in K:x=ja(x,zjm(k,zjm(ff(p,n-s),ff(q,-n+t)))[0])
 return x
co=[sc(inv(pi),F(12,(1-4*n*n)*(9-4*n*n))) for n in range(N+1)]
tot=jq(0)
for m,p,q,w in AX:
 V=jsc(ip(p,q,0),co[0])
 for n in range(1,N+1):V=ja(V,jsc(ip(p,q,n),sc(co[n],2)))
 tot=ja(tot,jsc(jm(B[m],V),Q(w)))
tot=jsc(jm(pref,tot),sc(pi,F(1,512)))
E=600*4**16*rho**(2*N)/((N+1)**4*(1-rho*rho))
assert F(1294,1000)**7<7
tot=tailj(tot,7*F(22,7)/512*E)
print('EXACT physical prephase signed Haar common-r jet',tot,D,[tuple(float(F(k,D)) for k in q) for q in tot],flush=True)
a,b=[F(x,D) for x in tot[1]]
assert F('-.000057475')<a<b<F('-.000057473')
assert F('7.229e-5')<(-b)*F('1.2578167')<(-a)*F('1.2578214')<F('7.230e-5')
print('PASS nonzero actual signed Haar radial slope and along-cusp mass kink',float(a),float(b))

# Exact complex-parameter guard inequalities for all real r in the pinned bracket.
R=F('.542'); rho=F(4,5)
assert F('.5315728301')+F('.01')<R
assert 4*R/(1-R*R)**2<5
assert F('1.78')<(1+F('.5315728300')**2)/(1-F('.5315728300')**2)
assert (1+F('.5315728301')**2)/(1-F('.5315728301')**2)<F('1.8')
assert F('1.78')-F('.05')>F('1.7')
assert F('1.78')**2-2*F('1.8')*F('.05')-F('.05')**2>F('1.7')
assert (F('1.8')+F('.05'))**2<4
assert 1/F('1.7')**2<F('.35') and F(3,16)/(1-F('.35'))/F('.8')<1
assert 1-R*R>F('.8')**2
assert 1-R/rho>F(1,4) and (1-R)**-4<25
assert max(sum(p) for p in PATS)<=16
assert F(12,3)/(F(15,4)*F(7,4))<2
print('PASS analytic coefficient/tail guard arithmetic')
