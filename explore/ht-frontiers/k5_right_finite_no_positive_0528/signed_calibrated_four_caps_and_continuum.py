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

from itertools import combinations
Cf=beta(H)*(((1-ra*ra)*(1-rb*rb))**3)*((1-ra*ra)*(1-rb*rb)).root()
ell=(Cf.b/Cf.a,Cf.c/Cf.a,Cf.q/Cf.a)
print("known physical source log gradient",ell,flush=True)
def report4(levels,physical):
 vals=[cap(F(a)) for a in levels]
 Z=[[b-a for a,b in zip(c,d)] for c,d in zip(vals,vals[1:])]
 X=[[z[j+1]+(ell[j]*z[0] if physical else 0) for j in range(3)] for z in Z]
 def cf(i,j):
  a,b=[k for k in range(3) if k!=i];x,y=[k for k in range(3) if k!=j]
  return (-1)**(i+j)*(X[a][x]*X[b][y]-X[a][y]*X[b][x])
 det=sum(X[0][j]*cf(0,j) for j in range(3))
 if det.l*det.h<=0: print("unverified",physical,levels,det);return
 V0=[[cf(j,i)/det for j in range(3)] for i in range(3)]
 ans=[]
 for i in range(3):
  row=[sum(V0[i][k]*(int(l==k)-int(l==k+1)) for k in range(3)) for l in range(4)]
  sum0=sum(0 if x.l*x.h<0 else min(abs(F(x.l,D)),abs(F(x.h,D))) for x in row)
  sum1=sum(max(abs(F(x.l,D)),abs(F(x.h,D))) for x in row)
  ans.append((sum0,sum1))
 print(physical,levels,det,[[float(a),float(b)] for a,b in ans],flush=True)
 return det,ans

Lv=('.001','.160','.461','.999')
Q4={phys:report4(Lv,phys) for phys in (False,True)}
Cts=[
(False,'r',(F(1),F('2.47131'),F('-.54894')),F('.0105405')),
(False,'gamma',(F('.18613'),F(1),F('-.13254')),F('-.0063842')),
(True,'r',(F(1),F('-.26514'),F('-.25668')),F('.0294530')),
(True,'gamma',(F('.05258'),F(1),F('-.18897')),F('-.0065714')),
]
cstep=I(0)
for i in range(11):cstep=((1+cstep)/2).root()
sstep=(1-cstep*cstep).root();c,s=I(1),I(0);grid=[]
for i in range(8192):
 grid.append(c);c,s=c*cstep-s*sstep,s*cstep+c*sstep
E4={}
for phys,t,v,H0 in Cts:
 vv=sum(x*y for x,y in zip(ell,v)) if phys else I(0)
 tc=[(kk,row[0]*vv+sum(x*y for x,y in zip(row[1:],v))) for kk,row in terms]
 M2=sum(k*max(abs(F(b.l,D)),abs(F(b.h,D))) for k,b in tc)
 max0=F(0)
 for j in range(2049):
  Q0=I(H0)+sum(b*(1-grid[(k*j)%8192])/k for k,b in tc)
  max0=max(max0,abs(F(Q0.l,D)),abs(F(Q0.h,D)))
 rtail=2*Tail*(sum(abs(x) for x in v)+max(abs(F(vv.l,D)),abs(F(vv.h,D))))
 est=max0+M2*F(44,7*8192)**2/8+rtail
 E4[phys,t]=est
 print("calibrated continuum",phys,t,"bound",float(est),"gamma/q directions",v,flush=True)

cases=[
(False,('34.936','156.669','20.784'),('.031554','.006386'),'.13254',('1.103','1.00049','1.00141'),('-.000795947','-.000795944')),
(True,('42.519','152.206','28.781'),('.029835','.006574'),'.18897',('1.269','1.00061','1.00126'),('-.000316426','-.000316423'))
]
for phys,U,V,q,W,di in cases:
 dd,rr=Q4[phys]
 assert F(di[0])<F(dd.l,D)<F(dd.h,D)<F(di[1])
 for j,z in enumerate(U): assert rr[j][1]<F(z)
 assert E4[phys,'r']<F(V[0]) and E4[phys,'gamma']<F(V[1])
 vals=(F(U[0])*F(V[0]),F(U[1])*F(V[1]),F(U[2])*F(V[1])/F(q))
 assert all(a<F(b) for a,b in zip(vals,W))
print("PASS exact calibrated four-cap shape inverse and continuum dual comparison")
