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

from fractions import Fraction as F
def I(a,b):return Q(F(a))[0],Q(F(b))[1]
rad=I('.5315728300','.5315728301')
x0=I('.08296838','.08296840')
gs=I('-.313797','-.313792')
X=(x0,Z,Z);r=(rad,gs,Z)
r2=jm(r,r);rden=js(jq(1),r2);C=jm(ja(jq(1),r2),ji(rden))
U0=inv(root(add(O,mul(x0,x0))));P0=mul(x0,U0)
def beta(C):
 z=js(C,jr(js(jm(C,C),jq(1))));m=jm(z,z);J=jq(1);cc=F(1);M=F(1)
 for j in range(1,33):
  cc*=F(2*j-3,2*j);M*=F(2*j+1,2*j+4);J=ja(J,jsc(jp(m,j),Q(cc*M)))
 E=F(35,100)**33/(1-F(35,100))
 # Cauchy on |t|=.001 (rather than driver default .01).
 J=tuple(add(x,(-up((E*1000**i).numerator*D,(E*1000**i).denominator),up((E*1000**i).numerator*D,(E*1000**i).denominator))) for i,x in enumerate(J))
 return jsc(jm(J,ji(jr(z))),Q(F(1,16)))
CH=ja(jq(1),jm((O,Q(2),Z),js(jm(C,C),jq(1))))
K=jm(beta(C),ji(beta(CH)))
def sins(c,s,a):
 return (c,sc(s,-a),sc(c,F(-a*a,2))),(s,sc(c,a),sc(s,F(-a*a,2)))
def tip(co,si):
 den=js(ja(jq(1),r2),jsc(jm(r,co),Q(2)))
 B=jsc(jm(jm(r,si),ji(den)),Q(2))
 w=jm(K,jr(jm(den,ji(rden))))
 return B,w
def objective(alpha):
 BM,wM=tip(*sins(U0,P0,alpha-1))
 BF,wF=tip(*sins(neg(P0),U0,alpha+1))
 s=jm(BM,ji(BF));s2=jm(s,s)
 qA=jsc(js(ja(jq(-1),jsc(s,Q(3))),s2),H)
 qF=jsc(js(js(jq(1),s),s2),H)
 qM=jsc(js(js(s2,s),jq(1)),H)
 return ja(qA,ja(jm(wF,qF),jm(wM,qM)))
J0=objective(0); Jp=objective(1); Jm=objective(-1)
b=sc(sub(Jp[2],Jm[2]),F(1,2));c=sub(sc(add(Jp[2],Jm[2]),F(1,2)),J0[2])
opt=add(J0[2],mul(sc(mul(b,b),F(1,4)),inv(neg(c))))
rcc=mul(sc(opt,-2),inv(I('.60007860','.60007965')))
for n,Z0 in [('a',J0[2]),('b',b),('c',c),('opt',opt),('rcc',rcc)]:print(n,tuple(float(F(x,D)) for x in Z0))

cc=C[0]; W=CH[0]; sinhH=root(sub(mul(W,W),O))
Rr=sc(inv(rden[0]),2)
Cr=sc(mul(rad,inv(mul(rden[0],rden[0]))),4)
W_r=sc(mul(cc,Cr),2)
W_g=sc(sub(mul(cc,cc),O),2)
r2_aff=neg(mul(mul(rad,inv(rden[0])),mul(gs,gs)))
Hp=mul(CH[1],inv(sinhH))
W2_aff=sc(mul(W,mul(Hp,Hp)),F(1,2))
g2_aff=mul(sub(sub(W2_aff,CH[2]),mul(W_r,r2_aff)),inv(W_g))
ds2_aff=sub(sub(r2_aff,mul(gs,g2_aff)),sc(rcc,F(1,2)))
opt_aff=add(opt,mul(I('.60007860','.60007965'),sub(r2_aff,mul(gs,g2_aff))))
for n,Z0 in [('r2_aff',r2_aff),('g2_aff',g2_aff),('ds2_aff',ds2_aff),('opt_aff',opt_aff)]:print(n,tuple(float(F(x,D)) for x in Z0))
dalpha=add(b,sc(c,2))
impx=mul(sc(mul(dalpha,dalpha),F(1,4)),inv(neg(c)))
tight=add(Jp[2],impx)
rcc2=mul(sc(tight,-2),inv(I('.60007860','.60007965')))
tightaff=add(tight,mul(I('.60007860','.60007965'),sub(r2_aff,mul(gs,g2_aff))))
det=mul(tightaff,inv(I('.60007860','.60007965')))
for n,x in [('dalpha',dalpha),('imp',impx),('tight',tight),('rcc2',rcc2),('tightaff',tightaff),('det',det)]:print(n,tuple(float(F(t,D)) for t in x))

assert F('-.314')<F(gs[0],D)<F(gs[1],D)<0
assert F('.5315728301')+F('.314')/1000<F('.542')
assert 4*F('.542')/(1-F('.542')**2)**2<5
assert (F('.002')/(1-F('.002')**2))<F('.00201')
assert (F('1.802')+F('1.8'))*F('.00157')+F('.00201')*(F('1.802')**2+1)<F('.015')
assert F('1.78')-F('.00157')>F('1.7') and F('1.78')**2-F('.015')>F('1.7')
assert 1/F('1.7')**2<F('.35')
assert F('-.16821')<F(tight[0],D)<F(tight[1],D)<F('-.16590')
assert F('.55294')<F(rcc2[0],D)<F(rcc2[1],D)<F('.56061')
assert F('.01496')<F(det[0],D)<F(det[1],D)<F('.01883')
assert F('5.40e-10')**2<F('.088218')**2*F('.01496')**9
assert F('.088221')**2*F('.01883')**9<F('1.53e-9')**2
print('PASS opposite second-contact signs for two tangent affine paths')

theta_tan=mul(b,inv(sc(neg(c),2)))
assert F('.99398')<F(theta_tan[0],D)<F(theta_tan[1],D)<F('.99456')
print("PASS exact intrinsic terminal-angle derivative on the equal-leg onset")
