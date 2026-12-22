# One five-level signed cut protocol valid at all three K5 apex choices near actual right onset

Use the SAME five strictly interior levels (.001,.040,.134,.455,.999) at whichever vertex is accessible, without needing to know its role in advance. For raw signed cumulative F, use scalar
    H = |F(.999)−F(.455)| − (376/25)|F(.040)−F(.001)|.
The two signatures are disjoint at the reference, hence throughout an open near-right shape patch:
* if H>0, the tested apex is the distinguished vertex opposite the unique longest edge; use local shape inverse in (r,γ,q=e²), then |e|=sqrt(q). At actual equality the raw sensitivity of |e| itself is of square-root type from this even trace.
* if H<0, tested vertex is one of the two active alternatives; use the local shape inverse in (r,γ,e) defined relative to the selected alternate, then take |e|. The choice of which alternate is only a reflection of e and needs no orientation. Here |e| is locally Lipschitz even at equality.

Thus precisely FIVE raw data suffice in either case for the underlying local unordered shape and independent unknown common per-scan gain+offset. Choosing another apex for linear split response only if initial center was distinguished uses no extra levels but up to ten readings. The type guard, first-order conditioning and local inverse are distinct statements; no finite-noise radius for the inverse, no global shape uniqueness, and no minimum claim for a calibrated experiment. Unknown cap-independent complex gain/phase simply multiplies H by modulus and cancels from log ratios; common additive offset cancels exactly.

## Direct directed distinguished-apex result and exact comparison

Reuse already independently established original-apex signed Fourier primitive methodology (192 angle nodes, θ reflection justified for value,r,γ,e² jets at exact tip equality, α512 quarter nodes and alias). Same math as [the original-apex five-cap method](100-SIGNED-FIVE-CAPS-JOINT-NEAR-CONTINUUM-OPTIMAL.md), but the current aperture levels are evaluated exactly. Independent cold replay EXIT0: signed pair increments in sequence
    (−.0002295665648,−.0002295573139),
    (−.0042988558713,−.0042988440055),
    (−.0180014348233,−.0180014216460),
    (−.0109516495252,−.0109516352688)
(round these displayed decimals further outward in other code if precision matters). Directed log-ratio determinant (144.13088159274616,144.3710903742338); raw ℓ1 inverse rows in units of unit reduced gain upper (2491.72,703.59,897.25) for r,γ,q. The alternate proof, using actual odd e jet, is already independently staged [the independently verified alternate design](112-WIDE-FIVE-ALTERNATE-APEX-RAW-SIGNED-CAPS.md), with alternate increment absolute bounds first >.0062537192 and last <.0865613923.

At unit reduced gain the direct distinguished H>.00749895; alternate H<−.00749454. For actual magnitude |G| per raw scan these margins multiply by |G|, and each raw max error η changes H by at most 2(1+376/25)η=32.08η, even with complex errors. Thus η<.000233 |G| ensures exact type classification at the pin. The result continues to a possibly smaller neighborhood with strict slack by continuity. This 15.04 rational threshold approximately balances the two unit-gain margins; no optimality or equal-gain assumption is needed for branch classification. A more conservative independent screen at threshold 20 was already proved via contained distinguished subintegrals; this direct same-level computation tightens the type guard and supplies the distinguished local inverse.

Standalone Python 3 exact directed replay (author EXIT0 for all quadrature and reported values; guarded exact type comparison uses the direct quantities):
```python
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

M0=F(10)**25
ErrA=2*F(10)**23/(F(8,3)**76-1)
samples=[(I(0),)*4]
for j,(z,d) in enumerate(aa[1:129],1):
 W=V(0)
 for k0,(c,s) in enumerate(angles):
  X=fn(c,s,z,d);W=W+V(X.a,X.b,X.c,0,X.q)*(1 if k0 in (0,96) else 2)
 Vt=W*d*d*d/(8*192)
 samples.append(tuple(x+I(-ErrA,ErrA) for x in (Vt.a,Vt.b,Vt.c,Vt.q)))
 if j%32==0:print("primitive-angle samples",j,flush=True)
terms=[]
for k0 in range(1,256,2):
 av=[I(0) for _ in range(4)]
 for j in range(1,128):
  ph=aa[(k0*j)%512][1]*8
  av=[x+y*ph for x,y in zip(av,samples[j])]
 ph=aa[(k0*128)%512][1]*4
 av=[x+y*ph for x,y in zip(av,samples[128])]
 terms.append((k0,tuple(x/512 for x in av)))
Tail=F(14)*M0*F(3,8)**102/(1-F(3,8)**204)+7*M0*F(3,8)**102
assert Tail<F('1e-15')
def cap(a):
 c=(1-a)/(1+a);T0,T1=F(1),c;T=[T0,T1]
 for j in range(2,256):
  T0,T1=T1,2*c*T1-T0;T.append(T1)
 Z=[I(-2*Tail,2*Tail) for _ in range(4)]
 for k0,row in terms:
  wt=(1-T[k0])/k0
  Z=[x+y*wt for x,y in zip(Z,row)]
 return Z
def report(levels):
 pp=[cap(F(a)) for a in levels]
 Z=[[b-a for a,b in zip(c,d)] for c,d in zip(pp,pp[1:])]
 aa=[z[0] for z in Z]
 gradients=[[v/z[0] for v in z[1:]] for z in Z]
 order=[3,2,1]
 Mat=[[gradients[i][j]-gradients[0][j] for j in range(3)] for i in order]
 def cf(i,j):
  a,b=[k for k in range(3) if k!=i];x,y=[k for k in range(3) if k!=j]
  return (-1)**(i+j)*(Mat[a][x]*Mat[b][y]-Mat[a][y]*Mat[b][x])
 det=sum(Mat[0][j]*cf(0,j) for j in range(3))
 inv=[[cf(j,i)/det for j in range(3)] for i in range(3)]
 def E(k):return [(int(j==k)-int(j==k+1))/aa[k] for j in range(5)]
 base=E(0);W=[[a-b for a,b in zip(E(i),base)] for i in order]
 result=[]
 for i in range(3):
  co=[sum(inv[i][k]*W[k][j] for k in range(3)) for j in range(5)]
  low,high=F(0),F(0)
  for b in co:
   l,h=F(b.l,D),F(b.h,D)
   low+=0 if l*h<0 else min(abs(l),abs(h))
   high+=max(abs(l),abs(h))
  result.append((low,high))
 print("levels",levels,"pair increments",aa,"det",det,"raw inverse",[[float(a),float(b)] for a,b in result])
 return det,result

TestD,TestR=report(('.001','.040','.134','.455','.999'))
assert F('144.1308')<F(TestD.l,D)<F(TestD.h,D)<F('144.3711')
assert all(ub<F(lim) for (lo,ub),lim in zip(TestR,('2491.72','703.59','897.25')))
X0=cap(F('.001'))[0];X1=cap(F('.040'))[0];X3=cap(F('.455'))[0];X4=cap(F('.999'))[0]
assert (X1-X0).h<0 and (X4-X3).h<0
T0=F(376,25)
H0=(X3-X4)-T0*(X0-X1)
Amin=F('.0062537192');Bmax=F('.0865613923')
altneg=T0*Amin-Bmax
assert F('.00749895')<F(H0.l,D)
assert F('.00749454')<altneg
assert 2*(1+T0)*F('.000233')<min(F(H0.l,D),altneg)
print("PASS direct balanced apex type threshold",H0,float(altneg),flush=True)
print("PASS distinguished same five primary levels in q",flush=True)

```
