from fractions import Fraction as F
from math import isqrt
D=1<<100
def cup(a,b): return -((-a)//b)
class I:
 def __init__(s,a,b=None):
  if isinstance(a,I):s.l,s.h=a.l,a.h;return
  aa,bb=F(a),F(a if b is None else b)
  s.l=aa.numerator*D//aa.denominator;s.h=cup(bb.numerator*D,bb.denominator)
 @staticmethod
 def raw(l,h):
  r=I(0);r.l,r.h=l,h;return r
 def __add__(s,t):
  if isinstance(t,P):return NotImplemented
  t=I(t);return I.raw(s.l+t.l,s.h+t.h)
 __radd__=__add__
 def __neg__(s):return I.raw(-s.h,-s.l)
 def __sub__(s,t):
  if isinstance(t,P):return NotImplemented
  return s+-I(t)
 def __rsub__(s,t):return -s+t
 def __mul__(s,t):
  if isinstance(t,P):return NotImplemented
  t=I(t);a=[s.l*t.l,s.l*t.h,s.h*t.l,s.h*t.h];return I.raw(min(a)//D,cup(max(a),D))
 __rmul__=__mul__
 def rec(s):
  assert s.l*s.h>0
  return I.raw(D*D//s.h,cup(D*D,s.l))
 def __truediv__(s,t):return s*I(t).rec()
 def __rtruediv__(s,t):return t*s.rec()
 def root(s):
  assert s.l>0
  a=isqrt(s.l*D);b=isqrt(s.h*D)
  return I.raw(a,b+(b*b<s.h*D))
 def __repr__(s):return str((s.l/D,s.h/D))


class P:pass
class V:
 def __init__(s,a,b=0,c=0,e=0,q=0):
  if isinstance(a,V):s.a,s.b,s.c,s.e,s.q=a.a,a.b,a.c,a.e,a.q;return
  s.a,s.b,s.c,s.e,s.q=I(a),I(b),I(c),I(e),I(q)
 def __add__(s,t):t=V(t);return V(s.a+t.a,s.b+t.b,s.c+t.c,s.e+t.e,s.q+t.q)
 __radd__=__add__
 def __neg__(s):return V(-s.a,-s.b,-s.c,-s.e,-s.q)
 def __sub__(s,t):return s+-V(t)
 def __rsub__(s,t):return -s+t
 def __mul__(s,t):
  t=V(t)
  return V(s.a*t.a,s.a*t.b+s.b*t.a,s.a*t.c+s.c*t.a,s.a*t.e+s.e*t.a,s.a*t.q+s.q*t.a+s.e*t.e)
 __rmul__=__mul__
 def root(s):
  a=s.a.root();iv=1/(2*a);e=s.e*iv
  return V(a,s.b*iv,s.c*iv,e,(s.q-e*e)*iv)
 def __truediv__(s,t):
  t=V(t);iv=t.a.rec();a=s.a*iv;e=(s.e-a*t.e)*iv
  return V(a,(s.b-a*t.b)*iv,(s.c-a*t.c)*iv,e,(s.q-a*t.q-e*t.e)*iv)
 def __rtruediv__(s,t):return V(t)/s
 def __pow__(s,n):
  t=V(1)
  for i in range(n):t=t*s
  return t
 def __repr__(s):return str((s.a,s.b,s.c,s.e,s.q))
r=V(I('.53157283004977716','.53157283004977719'),1,0)
rr=[r+V(0,e=1),r-V(0,e=1)]
TT=[2*x/(1+x*x) for x in rr]
C=[(1+x*x)/(1-x*x) for x in rr]
SS=[2*x/(1-x*x) for x in rr]
R2=I(F(1,2)).root()
cg,sg=V(R2,0,-R2),V(R2,0,R2)
c2=cg*cg-sg*sg;s2=2*cg*sg
H=C[0]*C[1]-SS[0]*SS[1]*c2
assert F('.5315728301')+F('.001')<F('.535')
assert 4*F('.535')/(1-F('.535')**2)**2<5
assert 2*(1+F('.535')**2)/(1-F('.535')**2)**2<6
assert F('.002')/(1-F('.002')**2)<F('.003')
assert F('1.78')<(1+F('.5315728300')**2)/(1-F('.5315728300')**2)
assert (1+F('.5315728301')**2)/(1-F('.5315728301')**2)+F('.005')<F('1.82')
assert 2*F('.5315728301')/(1-F('.5315728301')**2)+F('.006')<F('1.6')
assert F('1.78')-F('.005')>F('1.7')
assert F('1.78')**2-2*F('1.82')*F('.005')-F('1.6')**2*F('.003')>F('1.7')
assert 1/F('1.7')**2<F('.35')
def beta(C):
 z=C-(C*C-1).root(); mm=z*z
 out=V(1);u=F(1);A=F(1);m0=V(1);n=32
 for i in range(1,n+1):
  u*=F(2*i-3,2*i);A*=F(2*i+1,2*i+4);m0=m0*mm
  out=out+m0*(u*A)
 E=F('.35')**(n+1)/(1-F('.35'))
 return (out+V(I(-E,E),I(-1000*E,1000*E),I(-1000*E,1000*E),I(-1000*E,1000*E),I(-10**6*E,10**6*E)))/z.root()/16
k=[beta(C[1-i])/beta(H)*C[i].root() for i in range(2)]
def cm(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def cj(a):return a[0],-a[1]
ra,rb=rr
q=ra*rb; den=1-2*q*c2+q*q; b=(q*c2-q*q)/den,q*s2/den
ee=((V(1),V(0)),(cg,sg),(c2,s2))
Fnn=[]
for n in range(3):
 zr,zi=V(0),V(0)
 for j in range(n+1):
  p=n-2*j; a=ee[p] if p>=0 else cj(ee[-p])
  w=ra**j*rb**(n-j)
  zr=zr+w*a[0];zi=zi+w*a[1]
 a=cm(ee[n],b);wr=rb**n;wl=ra**n
 den0=(1-ra*ra)*(1-rb*rb)
 Fnn.append(((zr+(wr+wl)*a[0])/den0,(zi+(wr-wl)*a[1])/den0))
def cc(a):return (a+1/a)/2

pden=(1+ra*ra)**2*(1+rb*rb)**2
def fn(c0,s0,z,d):
 c,s=V(c0),V(s0);z,d=V(z),V(d)
 ep=1
 tri=[(c*cg+s*sg,s*cg-c*sg),(c*cg-s*sg,s*cg+c*sg)]
 DD=[1-T*z*co for T,(co,si) in zip(TT,tri)]
 Bs=[T*si/v for T,(co,si),v in zip(TT,tri,DD)]
 if ep==0:
  ls=[V(0)]+Bs;Ds=[V(1),V(1)]
  Ws=[V(1)]+[kk*v.root() for kk,v in zip(k,DD)]
  terms=[]
  for i in range(3):
   j,l=(i+1)%3,(i+2)%3
   X=ls[i]-(ls[j]+ls[l])/2;Y=ls[j]-ls[l]
   terms.append(X*X/2-5*Y*Y/8)
 else:
  bs=[d*v for v in Bs];Ds=[1-u*u for u in bs]
  pp=[V(1)]+[(1+u).root()/v.root().root() for u,v in zip(bs,Ds)]
  Ws=[V(1)]+[kk*v.root()*w.root().root() for kk,v,w in zip(k,DD,Ds)]
  terms=[]
  for i in range(3):
   j,l=(i+1)%3,(i+2)%3
   zz=pp[j]/pp[l]
   terms.append(cc(pp[i]**2/(pp[j]*pp[l]))*cc(zz**2)-cc(zz**3))
 P=pden*(DD[0]*DD[1])**2*Ds[0]*Ds[1]
 K=Fnn[0][0]*(1+2*z*z)/8-cm(Fnn[1],(c,s))[0]*z/2+cm(Fnn[2],(c*c-s*s,2*c*s))[0]/8
 return K*sum(w*q for w,q in zip(Ws,terms))/(P*P.root().root())


# Exact full dyadic-angle tables except the 192 angle table.
def table(cstep,N):
 sstep=(1-cstep*cstep).root()
 c,s=I(1),I(0);out=[]
 for j in range(N):
  out.append((c,s));c,s=c*cstep-s*sstep,s*cstep+c*sstep
 return out
ct=I(F(1,2))
for j in range(5):ct=((1+ct)/2).root()
angles=table(ct,192)[:97]
ca=I(0)
for j in range(7):ca=((1+ca)/2).root()
aa=table(ca,512)
gain=F('-21.20160');eg=F('.23024');eq=F('.35578');off=F('.0008024')
ErrA=8*F(10)**23/(F(8,3)**76-1)
assert 1+abs(gain)+abs(eg)+abs(eq)<24
samples=[I(0)]
for j,(z,d) in enumerate(aa[1:129],1):
 W=V(0)
 for k0,(c,s) in enumerate(angles):
  Vj=fn(c,s,z,d);W=W+V(Vj.a,Vj.b,Vj.c,0,Vj.q)*(1 if k0 in (0,96) else 2)
 Vt=W/192
 Qj=(Vt.b+eg*Vt.c+eq*Vt.q+gain*Vt.a)*d*d*d/8
 samples.append(Qj+I(-ErrA,ErrA))
 if j%32==0: print("primitive-angle samples",j,flush=True)
terms=[]
for k0 in range(1,256,2):
 av=I(0)
 for j in range(1,128):av=av+samples[j]*aa[(k0*j)%512][1]*8
 av=av+samples[128]*aa[(k0*128)%512][1]*4
 terms.append((k0,av/512))
# Bounds Fourier alias and true unretained tail using e>8/3 and 1/(1-e^(-.4))<7/2.
M=F(10)**25
Tail=F(14)*M*F(3,8)**102/(1-F(3,8)**204)+7*M*F(3,8)**102
assert Tail<F('1e-15')
dg=I(0)
for j in range(11):dg=((1+dg)/2).root()
grid=table(dg,8192)
S=F(0); mx=F(0)
for k0,t in terms:S+=max(abs(F(t.l,D)),abs(F(t.h,D)))
for j in range(2049):
 u=I(off)
 for k0,t in terms:u=u+t*(1-grid[(k0*j)%8192][0])/k0
 mx=max(mx,abs(F(u.l,D)),abs(F(u.h,D)))
margin=(S+Tail)*F(22,7*8192)+2*Tail
print("direction grid sup, derivative magnitude sum, extension",float(mx),float(S),float(margin))
print("CONTINUUM SUP",float(mx+margin),flush=True)
assert mx+margin<F('.0008101')
print("PASS exact physical continuum radius tangent upper norm .001")

assert F('1425.53')*F('.0008101')<F('1.155')
print("PASS radius continuum benchmark and 15.5-percent design comparison")
