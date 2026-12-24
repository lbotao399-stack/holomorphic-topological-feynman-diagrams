from functools import lru_cache
from itertools import product
from math import comb, factorial
import sympy as s
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
K,l,h,N,j,zs=s.symbols('K l h N j z')
X=(K,l,h,N)
H=h+N; U=K+h; m=K+h+N; v=m+l
R,z,e,t=ring('z,e,t',QQ)
zero=(0,)*4
p=(t,-2*t,t,R.one)
def trim(f,b): return R.from_dict({m:c for m,c in f.items() if m[1]<=b})
def ps(a,n,b):
    return (s.bernoulli(a+1,n+b)-s.bernoulli(a+1,b))/(a+1)
native=[]
for a in range(1,6):
    L=s.Poly(s.Rational((-1)**(a+1),a)*(ps(a,K,1)+ps(a,H,1)+ps(a,U,s.Rational(3,2))+ps(a,N,s.Rational(1,2))+(-1)**a*ps(a,l,s.Rational(1,2))-ps(a,m,2)/2**a-ps(a,v+3,1)),*X)
    for ex,c in L.terms():
        d=2*a-sum(ex)
        if 0<=d<=4: native.append((a,d,ex,QQ.convert(c)))
@lru_cache(None)
def deriv(alpha,b):
    out=R.zero
    for a,d,ex,c in native:
        if d>b or any(n<u for n,u in zip(ex,alpha)): continue
        zt=c*z**a*e**d
        for i,(n,u) in enumerate(zip(ex,alpha)):
            zt*=factorial(n)//factorial(n-u)*p[i]**(n-u)
        out+=zt
    return out
@lru_cache(None)
def bell(alpha,b):
    if alpha==zero: return R.one
    i=next(i for i,k in enumerate(alpha) if k)
    rest=list(alpha);rest[i]-=1
    out=R.zero
    for beta in product(*(range(k+1) for k in rest)):
        d=list(beta);d[i]+=1
        ff=deriv(tuple(d),b)
        if not ff: continue
        c=1
        for k,q in zip(rest,beta):c*=comb(k,q)
        out+=trim(c*ff*bell(tuple(k-q for k,q in zip(rest,beta)),b),b)
    return out
D=[{zero:R.one}]
for ell in range(1,5):
    coeff={}
    for a in range(1,ell+1):
        for alpha,f in D[ell-a].items():
            for i in range(4):
                nn=list(alpha);nn[i]+=a+1; nn=tuple(nn)
                coeff[nn]=coeff.get(nn,R.zero)+f*p[i]*QQ(a,ell*factorial(a+1))
    D.append(coeff)
G=deriv(zero,4)-z/4
assert all(m[1]>0 for m in G)
expG=R.one; power=R.one
for k in range(1,5):
    power=trim(power*G,4)/k
    expG+=power
def make(d):
    Qp=R.zero
    for ell in range(d+1):
        for alpha,f in D[ell].items():
            Qp+=trim((e**ell)*f*bell(alpha,d-ell),d)
    F=trim(expG*Qp,d)
    U=0
    for (a,b,c),v in F.items():
        if b==d: U+=s.Rational(v.numerator,v.denominator)*zs**a/(c+1)
    return s.factor(U)
assert make(1)==-3*zs/2
assert s.expand(make(2)+zs*(zs**2-24*zs+192)/32)==0
a1,a0=make(3),make(4)
def coefficient_relative(P):
    return s.factor(sum(v*(4**(a-2)*s.prod(j-i for i in range(a-2)) if a>=2 else s.Rational(1,4)/(j+1) if a==1 else s.Rational(1,16)/((j+1)*(j+2))) for (a,),v in s.Poly(P,zs).terms()))
ratio=s.factor((2*j+1)*coefficient_relative(a1)+coefficient_relative(a0))
a=j+2
S1=(a+1)*(a+2)/2; S2=(a+1)*(a+2)*(2*a+3)/6
gp=-(8*j-3)/(2*(j+3))
gpp=s.factor(2*(ratio-(S1*S1+S2)/2-(a+1)*gp*(a+2)*(a+3)/2)/((a+1)*(a+2)))
print('U3=',a1)
print('U4=',a0)
print('second moment ratio=',ratio)
print('gpp/g=',gpp)
print('log edge second=',s.factor(gpp-gp**2))
assert s.expand(a1-zs**2*(3*zs**2+16*zs+960)/64)==0
assert s.expand(a0-zs**2*(3*zs**4-80*zs**3-960*zs**2-99840*zs+153600)/6144)==0
assert s.factor(ratio-(j-5)*(3*j**3+13*j**2+128*j-192)/24)==0
assert s.factor(gpp-3*j*(6*j-19)/((j+3)*(j+4)))==0
