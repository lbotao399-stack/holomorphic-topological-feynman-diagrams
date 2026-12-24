import sympy as s
from sympy.polys.rings import ring
from sympy.polys.domains import QQ_I
from math import factorial as fact,comb
from functools import lru_cache
from collections import defaultdict
RG,X,Y,W,K=ring('X,Y,W,K',QQ_I)
F=QQ_I
I=F.imag_unit
N=10
RS,p,S,Z,t1,t2,t3=ring('p,S,Z,t1,t2,t3',QQ_I)
RP,pp,ss,zz=ring('p,S,Z',QQ_I)
D=11
factors=[pp,pp-1,pp+1]
L=(pp*(pp-1)*(pp+1))**D
def con(v):return {(0,0):RG(v)} if v else {}
def add(*args):
 z={}
 for a in args:
  for k,v in a.items():z[k]=z.get(k,RG.zero)+v
 return {k:v for k,v in z.items() if v}
def mul(a,b):
 z={}
 for (j,k),v in a.items():
  for (l,m),w in b.items():
   if j+l<=N:z[j+l,k+m]=z.get((j+l,k+m),RG.zero)+v*w
 return {k:v for k,v in z.items() if v}
def scale(a,b):return {k:v*b for k,v in a.items() if v*b}
def sh(a,shift):return {(p+shift,q):v for (p,q),v in a.items() if 0<=p+shift<=N}
def powers(a,maxn):
 arr=[con(1)]
 for j in range(maxn):arr.append(mul(arr[-1],a))
 return arr
T={(2,2):RG.one,(4,0):K*K*W}
N=12
Apow=powers(T,6)
a_minus=add(*(scale(Apow[k],F.convert(s.binomial(s.Rational(1,2),k))) for k in range(1,7)))
phase=sh(scale(add(a_minus,{(2,2):RG(-F.convert(s.Rational(1,2)))}),-1),-2)
N=10
exp=add(*(scale(a,F.convert(s.Rational(1,fact(k)))) for k,a in enumerate(powers(phase,5))))
def inva(l):return add(*(scale(Apow[k],F.convert(s.binomial(-s.Rational(l,2),k))) for k in range(6)))
dxshift=add(scale({k:v for k,v in a_minus.items() if k[0]<=N},-I),{(2,0):-K*X})
dyshift={(1,1):RG.one,(2,0):-K*Y}
xp=powers(dxshift,5);yp=powers(dyshift,10)
RX,dx,dy=ring('dx,dy',QQ_I)
dq=-2*I*dx+dx*dx+dy*dy
def trunc(p,k):return RX.from_dict({(a,b):v for (a,b),v in p.items() if 2*a+b<=k})
def approx_inv(const,k):
 out=RX.one/F(const); t=out
 for r in range(1,k//2+1):
  t=trunc(-t*dq/F(const),k);out+=t
 return out
# Extra dx degree needed for derivative terms (d/dx has weight 2).
invQ=approx_inv(-1,14)*approx_inv(3,14)
def genH(sig):
 a,b=sig
 uv=[-I+dx,dy]
 base=trunc(-2*uv[a]*uv[b]*invQ,14)
 def evalpoly(poly,lim):
  return add(*(scale(mul(xp[a],yp[b]),v) for (a,b),v in poly.items() if 2*a+b<=lim))
 H0=evalpoly(base,10);Hx=evalpoly(base.diff(dx),8);Hxx=evalpoly(base.diff(dx).diff(dx),6)
 z=add(mul(inva(3),H0),sh(scale(mul(inva(3),Hx),2*I),2),sh(scale(mul(inva(4),H0),3),2),
  sh(scale(mul(inva(3),Hxx),-1),4),sh(scale(mul(inva(4),Hx),3*I),4),sh(scale(mul(inva(5),H0),3),4))
 f=mul(exp,z)
 def out(j):
  p=RG.zero
  for (k,l),v in f.items():
   if k==2*j and l%2==0:p+=v*int(s.factorial2(l-1) if l else 1)
  return p
 return [out(j) for j in [4,5]]
gm=[genH(s) for s in [(0,0),(0,1),(1,1)]]
print('done generic integrands',[[len(z) for z in row] for row in gm],flush=True)

RT,n,j,A,B,D,E,t1,t2,t3=ring('n,j,A,B,D,E,t1,t2,t3',QQ_I)
RQ,nn,jj,aa,bb,dd,ee=ring('n,j,A,B,D,E',QQ_I)
proj0=[nn-jj,nn+jj,2*nn,2*jj];dep=12
Lden=s.prod(x**dep for x in proj0)
def subterm(gm,cx,cy,V,d,Ix):
 xp=[cx**i for i in range(6)];yp=[cy**i for i in range(6)];vp=[V**i for i in range(6)]
 out={}
 for gp,lf in zip(gm,[d[0]*Ix[0],d[0]*Ix[1]+d[1]*Ix[0],d[1]*Ix[1]]):
  for (x,y,w,k),a0 in gp.items():
   out[k]=out.get(k,RT.zero)+a0*xp[x]*yp[y]*vp[w]*lf
 return out
def elabel(v):
 for i,x in enumerate(proj0):
  if v==x:return i,1
  if v==-x:return i,-1
 raise ValueError(v)
@lru_cache(None)
def quo(i,j,a,b):
 ex=[dep]*4;ex[i]-=a;ex[j]-=b;assert min(ex)>=0
 return s.prod(proj0[r]**ex[r] for r in range(4))
@lru_cache(None)
def moment_num(DEG,k,labels):
 out=RQ.zero; order=k-2
 for j in range(3):
  z=order-(sum(DEG)-DEG[j])
  if not 0<=z<=DEG[j]:continue
  i,l=[m for m in range(3) if m!=j]
  i0,s0=elabel(labels[j]-labels[i]);i1,s1=elabel(labels[j]-labels[l])
  for r in range(z+1):
   d0=DEG[i]+r;d1=DEG[l]+z-r
   c=2*comb(DEG[j],z)*(-1)**z*comb(z,r)*fact(d0)*fact(d1)*s0**(d0+1)*s1**(d1+1)
   out+=c*quo(i0,i1,d0+1,d1+1)
 return out
def eval_mom(Q,labels,kout):
 out=RQ.zero
 for k,p in Q.items():
  k=k-kout
  if k<2:continue
  i0=I**(-k);sub={}
  for mon,v in p.items():
   val=(i0*v).x
   if not val:continue
   deg=mon[-3:]; ext=mon[:-3]
   f=sub.setdefault(deg,{})
   f[ext]=f.get(ext,F.zero)+F.convert(val)
  for deg,q0 in sub.items():
   poly=RQ.from_dict(q0)
   if poly:out+=poly*moment_num(deg,k,labels)
 return out

import os
q0=s.Rational(os.getenv("R","0")); j0=s.Rational(os.getenv("JJ","1"))
# Physical projection labels here are (n,1). Only n is a symbolic variable.
a=(n,A);b=(RT(F.convert(j0)),B);d=(D,E)
dots=lambda a,b:sum(x*y for x,y in zip(a,b))
neg=lambda a:tuple(-x for x in a)
XX={}
for jet in [4,5]:
 for ar,src0,labels in [([a,b,neg(b)],b,(nn,jj,-jj)),([b,a,neg(a)],a,(jj,nn,-nn))]:
  cx=sum(z*c[0] for z,c in zip([t1,t2,t3],ar));cy=sum(z*c[1] for z,c in zip([t1,t2,t3],ar))
  W0=sum(z*dots(c,c) for z,c in zip([t1,t2,t3],ar))-cx*cx-cy*cy
  Q=subterm([row[jet-4] for row in gm],cx,cy,W0,d,src0)
  powers0=range(-2,jet-1)
  for k in powers0:
   val=eval_mom(Q,labels,k)
   XX[jet,k]=XX.get((jet,k),RQ.zero)+val
  print('jet group complete',jet,[(k,len(XX[jet,k])) for k in powers0],flush=True)
N0,A0,B0,D0,E0,z,y,k=s.symbols('n A B D E z y K',real=True)
out={}
for key,poly in XX.items():
 P=s.cancel(poly.as_expr(N0,1,A0,B0,D0,E0)/Lden.as_expr(N0,1,A0,B0,D0,E0))
 if P!=0:out[key]=P
print('m1 powers',list(out),flush=True)
# Compute simple-circle part on its exact saddle q(w)=-1.
# Tiny sparse series in z=sqrt(h) with symbolic coefficient polynomials.
sA=A0;sB=B0
al=sum(s.binomial(s.Rational(1,2),i)*z**(2*i)*y**(2*i) for i in range(5))
X=-s.I*al;Y=z*y
def pm(f,maxd=6):return s.Poly(f,z).as_expr() if s.degree(f,z)<=maxd else s.Poly(f,z).rem(s.Poly(z**(maxd+1),z)).as_expr()
def pprod(x,y):return pm(s.expand(x*y))
def ppow(c,n):
 r=1
 for _ in range(n):r=pprod(r,c)
 return r
def pinv(c):
 c=s.Poly(c,z); a0=c.nth(0); a=pm((c.as_expr()-a0)/a0)
 return sum((-1)**j*ppow(a,j)/a0 for j in range(4))
aX=N0*X+sA*Y; bX=j0*X+sB*Y; dX=D0*X+E0*Y
aM=N0*N0+sA*sA;bM=j0*j0+sB*sB
Ja=3+k*k*z**4*aM;Jb=3+k*k*z**4*bM
ac=pm(s.expand(Ja*Ja-4*k*k*z**4*aX*aX));bc=pm(s.expand(Jb*Jb-4*k*k*z**4*bX*bX))
Pi=pprod(pinv(ac),pinv(bc))
NR=pm(s.expand(-dX*(Ja*bX+Jb*aX))); P=pprod(Pi,NR)
W=pm((1-al+z*z*y*y/2)/z**2)
PW=sum(ppow(W,j)/s.factorial(j) for j in range(4)); inva=pinv(pm(al))
P=pprod(pprod(P,PW),inva)
for jet in [4,5]:
 coeff=s.Poly(P,z).nth(2*(jet-2))
 wg=s.Poly(coeff,y)
 g=s.expand(8*sum(c*(s.factorial2(i-1) if i else 1) for (i,),c in wg.terms() if i%2==0))
 for (ik,),c in s.Poly(g,k).terms():
  out[jet,ik]=s.factor(out.get((jet,ik),0)+c)
print('total list',list(out),flush=True)

assert set(out)=={(4,0),(4,2),(5,0),(5,2)}
print('FULL generic S4/S5 support verified',[(key,len(s.Poly(s.fraction(val)[0],N0,A0,B0,D0,E0).terms())) for key,val in out.items()],flush=True)
# At hot-swap symmetry compare independently swapped normalized source.
for jet,phase in [(4,0),(4,2),(5,0),(5,2)]:
 val=out[jet,phase]
 # Rescaling after swap: A,B divide by n, d multiplies n, and K marker multiplies n.
 new=val.subs({N0:1/N0,A0:B0/N0,B0:A0/N0,D0:N0*D0,E0:N0*E0},simultaneous=True)*N0**phase
 assert s.cancel(val-new)==0, (jet,phase)
print('FULL normalized source swap and K scaling verified',flush=True)

fixture={N0:2,A0:s.Rational(1,3),B0:s.Rational(2,5),D0:s.Rational(7,17),E0:-s.Rational(3,11)}
fixture_truth={(4,2):s.Rational(68303208775687,1533633750000),(5,2):s.Rational(239838348111164879,552108150000000),(4,3):s.Rational(51095642155309,511211250000),(5,3):s.Rational(10688165280815989,10825650000000)}
for j0 in [4,5]:
 for kw in [2,3]:
  ex=s.factor(sum(out[j0,z0].subs(fixture)*kw**z0 for z0 in [0,2]))
  assert ex==fixture_truth[j0,kw]
  print('direct fixture expected',j0,kw,ex,flush=True)
# Exact known low rows, specialized at A=q0 B.

A,B=s.symbols('A B')
dx,dy,m=s.symbols('dx dy m')
rp=216*A**5*dy-648*A**4*B*dy+(216*m-144)*A**4*dx+432*A**3*B**2*dy+(-288*m+576)*A**3*B*dx+(297*m*m+576*m)*A**3*dy+432*A*A*B**3*dy+(-432*m-864)*A*A*B*B*dx+(-873*m*m-1728*m)*A*A*B*dy+(297*m**3+378*m*m)*A*A*dx-648*A*B**4*dy+(864*m+576)*A*B**3*dx+(855*m*m+1728*m)*A*B*B*dy+(-378*m**3-756*m*m)*A*B*dx+(-311*m**4+216*m**3)*A*dy+216*B**5*dy+(-360*m-144)*B**4*dx+(-279*m*m-576*m)*B**3*dy+(81*m**3+378*m*m)*B*B*dx+(-527*m**4-216*m**3)*B*dy+(469*m**5+938*m**4)*dx
terms=s.Poly(rp,A,B,dx,dy,m).terms()

n,j,p,q,t,H,D,E=s.symbols('n j p q t H D E')
def f(n,j,A,B,H):
 return 15*j*A**3-(6*j+15*n)*A*A*B+(-9*j+6*n)*A*B*B+9*n*B**3+H*(A*(19*j**3-10*j*j*n-61*j*n*n+52*n**3)+B*(33*j*j*n-42*j*n*n+9*n**3))
def rows(n,j,a,b,d,e,H):
 x=n*d+a*e; y=j*d+b*e
 g2=2*(x*f(j,n,b,a,H)-y*f(n,j,a,b,H))
 g3=-sum(c*a**i*b**k*d**u*e**v*(n-j)**w*j**(5-i-k-w)*H**(2+(v-i-k)//2) for (i,k,u,v,w),c in terms)
 return g2,g3


r,v=s.symbols('r v')
def low(R0):
 S2n,S3n=rows(N0,s.Integer(1),R0*B0,B0,D0,E0,1)
 f=s.cancel(S2n/(27*(1-N0)**2*(R0*B0-B0*N0)))
 g=s.cancel(S3n/(108*(1-N0)**4))
 return f,g
def detrow(F,G):
 Z=s.cancel((s.diff(F,D0)*s.diff(G,E0)-s.diff(F,E0)*s.diff(G,D0))/B0)
 num,den=s.fraction(Z); ff=s.Poly(num,B0)
 assert all(i%2==0 for (i,),c in ff.terms()) and not den.has(B0)
 return s.factor(sum(c*v**(i//2) for (i,),c in ff.terms())/den)
a2,a3=low(r)
Fc=detrow(a2,a3)
Fscript=-27*(r-1)**3*(r+1)*((13*N0-3)*r+(3*N0-13))*v**2
Fscript+=-6*(N0-1)*(r-1)*((117*N0**2+8*N0+43)*r*r-(8*N0**2+320*N0+8)*r+(43*N0**2+8*N0+117))*v
Fscript+=-(N0-1)**3*(N0+1)*((299*N0+181)*r-(181*N0+299))
alpha=s.cancel(Fc/Fscript)
assert alpha != 0 and alpha.free_symbols<={N0}
assert s.fraction(alpha)[0].free_symbols==set()
croot=(181*N0+299)/(299*N0+181)
assert s.factor(s.Poly(Fscript,v).nth(2).subs(r,croot))==69204507840000*(N0-1)**4*(N0+1)**2/(299*N0+181)**5
assert s.Poly(Fscript.subs(N0,-s.Rational(181,299)),v).nth(0)!=0
for R0,expect in [(0,[1,-1,s.Rational(13,3)]),(s.Rational(1,2),[1,-1,s.Rational(29,19)])]:
 frow,grow=low(R0)
 C0,C2,D5,D52=[detrow(frow,out[j,u].subs(A0,R0*B0)) for j,u in [(4,0),(4,2),(5,0),(5,2)]]
 M=s.fraction(s.cancel(C0*D52-C2*D5))[0]
 F0=Fscript.subs(r,R0)
 H=s.Poly(s.resultant(F0,M,v),N0,domain=s.QQ)
 assert not H.is_zero
 facts=H.factor_list()[1]
 linear=sorted(-e.nth(0)/e.nth(1) for e,k in facts if e.degree()==1)
 assert linear==sorted(expect)
 assert sorted(e.degree() for e,k in facts)==[1,1,1,2,2,13]
 print('projector',R0,'rational roots',linear,'factor degrees',[e.degree() for e,k in facts],flush=True)
assert s.Poly(Fscript.subs({r:s.Rational(1,2),N0:s.Rational(13,3)}),v).degree()==2
print('Every admissible rational ratio has a nonzero projection and no vertical fibre.',flush=True)
