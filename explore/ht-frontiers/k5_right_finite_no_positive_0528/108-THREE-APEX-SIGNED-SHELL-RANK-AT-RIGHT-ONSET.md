# Actual right-onset rank of an equal-weight phase-free three-apex shell scan

At the original right critical source r∈[.53157283004977716,.53157283004977719], γ=π/4, e=0, use the genuinely signed K5 radial shell function J_i(τ) at each of the three vertices i, as opposed to the positive-part shell. Each vertex defines its own cap center. Define
    Q(τ)= (1/3) Σ_i J_i(τ)/J_i(0),
for τ=1/25,1/4,1 and intrinsic radial coordinate τ, in the universal reduced shell convention of the pinned checker. If physical shell ratios have additional universal nonzero factors depending only on τ, simply multiply each row of the observations by that same factor; no conclusion depends on knowing phase or absolute source gain. All three J_i(0) are nonzero at the pin by directed computation and in a neighborhood. For raw cumulative cap F_i(a)=O_i+G_i S_i(a), the profiles are recovered at derivative level because S_i'(a)=−a²J_i(a); even independently unknown common complex per-vertex gains and offsets cancel in exactly the same way. This is not a linear equal average of raw cap amplitudes.

The determinant of d(Q(1/25),Q(1/4),Q(1)) in (r,γ,q=e²) is enclosed in (−.071954600247,−.071954600244). Thus the symmetric shell response gives actual local reconstruction at the physical right onset and on a sufficiently small neighborhood in the unordered quotient q≥0. It is not merely a small-r template calculation or the geometry-weighted comparator. An operational finite variant exists: replace each J_i(τ) by a signed cumulative difference across a small interval abutting or around τ, divided by the known integral of a² over that interval. Use a right one-sided interval near zero and a left one-sided interval near one, or choose all endpoints strictly interior tending to them. These approximate the true shell ratios in template C¹; the nonzero determinant persists for sufficiently narrow choices. No specific finite interval widths and no raw five-reading count are claimed.

## Rooted chart transfer and e² differentiation

For original tip radii r_M=r+e, r_F=r−e set C_j=(1+r_j²)/(1−r_j²) and S_j=2r_j/(1−r_j²). The coshes of three geodesic sides are C_M,C_F,H where H=C_M C_F−S_M S_F cos(2γ). At the alternate apex M the adjacent side coshes are C_M,H, and the opposite is C_F. Hence outward directed alternate tip parameters are
    r'_1=r_M, r'_2=sqrt((H−1)/(H+1)),
    cos(2γ')=(C_M H−C_F)/(sqrt(C_M²−1) sqrt(H²−1)).
This is just exact disk distance and hyperbolic cosine law; choose both positive half-angle roots. The third apex is the same alternate chart with e↦−e because reflection exchanges the two tip labels. Keep the full alternate e-jet until division by its own J_M(0); the first coefficients in the numerator and denominator in general do not vanish and contribute substantially to the second coefficient. THEN take its even part (d/dq is the e² coefficient) before adding twice that result to the original-apex ratio. The original apex ratio is even as a function, and taking the output even part there is harmless. This handles the two coinciding isosceles *values* without declaring their individual derivatives equal in e.

## Directed enclosures and refreshed angular alias

Use the certified original carrier shell formula on both exact recentered shapes, not separate angular heuristics. A 2048-node directed dyadic-angle trapezoid is valid with a common complex angular strip |Im θ|≤1/12 and a single varied original shape-coordinate complex disk of radius 10⁻⁴ in r,γ or e. Here are explicit conservative controls, also partially checked by rational assertions in the source. The original pinned center C0 is between 1.78 and 1.8, the derivatives of C,S on |r_j|≤.535 are below 5,6. Thus deviations of C₁,C₂ are ≤.0005, S₁,S₂ ≤.0006, and |cos 2γ|≤.0003. This gives |H−C0²|<.0026. All marker arguments have real part >1.7 and absolute value <3.25. At the alternate apex |r'_2|<.74 by bounding the ratio (H−1)/(H+1). At center, its cos(2γ') simplifies to C0/sqrt(C0²+1) in [.86,.89]. The denominator of its complex expression has center modulus ≥1.47·3; perturbations to sqrt(H²−1) are ≤.003 by H/sqrt(H²−1), and using S_M variations bounds the whole denominator deviation by .0006·3.1+1.5·.003. The numerator deviation is at most .0005·3.25+1.8·.0026+.0005. The resulting cos(2γ') deviation is <.003. Square root derivatives along these segments are bounded by reciprocals of 4·.23 and 4·.9, giving |exp(±iγ')|<1.01 (also immediate for original γ). Hence all factor exponentials multiplied by their radii have modulus <.74·1.01·exp(1/12)<.85. The four D products have modulus between (.15)² and (1.85)² with continuous branches by factor logarithms.

In the β series z=C−sqrt(C²−1)=1/(C+sqrt(C²−1)), so 1/7<|z|<1/1.7; the series argument modulus is <.35. Each coefficient magnitude is ≤1, and the normalized series is within .35/(1−.35) of 1, giving nonzero β; the finite tail at 48 is bounded by .35^49/(1−.35), with Cauchy factors 10⁴/10⁸. The fixed angular score is <10⁵: finite-shell pp and inverse bounded by 4 from the D ratios, giving at most 4⁸+4⁶, and the generic zero-shell slope magnitude <100 gives the quadratic estimate. Every relative Fermi weight has modulus <100 by β ratio and the explicit (D_+D_-)^(1/4)/sqrt(1-r_j²) factor (at zero use the same factor with D_+=D_-). The finite spectator multiplier is <500: its geometric tail uses |r_M r_F exp(±2iγ')|≤.74²·1.01²<.56, its other denominator factors are bounded below by (1−.74²)^2, and there are at most three terms in each of its three explicit Fourier numerators (n≤2), plus their two geometric tails. For example each real/imag tail coefficient b in the source is <5 by denominator (1−.56)^2 and numerator <.74²·1.01²+.74⁴; each component of the Fourier coefficients is consequently <150 before forming K. The full integrand is bounded by 3·100·10⁵·500·(20/3)^10<10²⁰. Cauchy's estimate on each original-coordinate disk, separately, gives derivative/coefficient bound 10²⁸. Directed alias 2·10²⁸/(2^170−1) then suffices as exp(2048/12)>2^170, including the original, recentered, and endpoint quadratic jets. Ratios propagate interval enclosures afterward. No assumption about individual odd e-jets or mixed source derivatives appears in this bound.

Standalone Python 3, exact interval analysis:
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
def calc(alt):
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
 # Guard center, source disk, and transformed chart alias constants.
 rr0,rr1=F('.5315728300'),F('.5315728301')
 assert F('1.78')<(1+rr0**2)/(1-rr0**2)<(1+rr1**2)/(1-rr1**2)<F('1.8')
 assert 2*F('1.8')*F('.0005')+F('.0005')**2+(F('1.5')+F('.0006'))**2*F('.0003')<F('.0026')
 assert (F('1.8')**2-1+F('.0026'))/(F('1.78')**2+1-F('.0026'))<F('.74')**2
 assert F('3.25')**2+1<F('3.5')**2 and F('1.78')**2-1>F('1.47')**2
 assert (F('1.78')**2-F('.0026'))**2-1>9
 D0=F('1.47')*3
 dD=F('.0006')*F('3.1')+F('1.5')*F('.003')
 dN=F('.0005')*F('3.25')+F('1.8')*F('.0026')+F('.0005')
 assert F('1.78')**2/(1+F('1.78')**2)>F('.86')**2
 assert F('1.8')**2/(1+F('1.8')**2)<F('.89')**2
 assert (dN+F('.89')*dD)/(D0-dD)<F('.003')
 assert (1-F('.893'))/2>F('.23')**2 and (1+F('.857'))/2>F('.9')**2
 assert F('.003')/(4*F('.23'))+F('.003')/(4*F('.9'))<F('.01')
 # e^(1/12) < 1/(1-1/12), via positive geometric series majorization.
 assert F('.74')*F('1.01')*F(12,11)<F('.85')
 assert 3*100*10**5*500*F(20,3)**10<10**20
 if alt:
  rr=[rr[0],((H-1)/(H+1)).root()]
  C,H=[C[0],H],C[1]
  SS=[(x*x-1).root() for x in C]
  TT=[2*x/(1+x*x) for x in rr]
  c2=(C[0]*C[1]-H)/(SS[0]*SS[1])
  cg,sg=((1+c2)/2).root(),((1-c2)/2).root()
  s2=2*cg*sg
 def beta(C):
  z=C-(C*C-1).root(); mm=z*z
  out=V(1);u=F(1);A=F(1);m0=V(1);n=48
  for i in range(1,n+1):
   u*=F(2*i-3,2*i);A*=F(2*i+1,2*i+4);m0=m0*mm
   out=out+m0*(u*A)
  E=F('.35')**(n+1)/(1-F('.35'))
  return (out+V(I(-E,E),I(-10**4*E,10**4*E),I(-10**4*E,10**4*E),I(-10**4*E,10**4*E),I(-10**8*E,10**8*E)))/z.root()/16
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
 shell=[(F(1),F(0)),(F(12,13),F(5,13)),(F(3,5),F(4,5)),(F(0),F(1))]
 pden=(1+ra*ra)**2*(1+rb*rb)**2
 def fn(c0,s0,ep):
  c,s=V(c0),V(s0);z,d=shell[ep]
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
 N=2048
 co=I(0)
 for i in range(9):co=((1+co)/2).root()
 si=(1-co*co).root()
 c,s=I(1),I(0);Z=[V(0) for _ in shell]
 for i in range(N):
  for j in range(len(shell)):Z[j]=Z[j]+fn(c,s,j)
  c,s=c*co-s*si,s*co+c*si
 E=F(2*10**28,2**170-1);er=I(-E,E)
 Z=[z/N+V(er,er,er,er,er) for z in Z]
 return Z
Orig=calc(False)
Alt=calc(True)
print("original",Orig)
print("alternate",Alt)
def even(x): return V(x.a,x.b,x.c,0,x.q)
AA=[even(a/Orig[0]+2*(b/Alt[0]))/3 for a,b in zip(Orig[1:],Alt[1:])]
print("average",AA)
a,b,c=AA[0].b,AA[0].c,AA[0].q
d,e,f=AA[1].b,AA[1].c,AA[1].q
g,h,i=AA[2].b,AA[2].c,AA[2].q
M=a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)
print("det",M)
assert F('-.071954600247')<F(M.l,D)<F(M.h,D)<F('-.071954600244')

```

## Retaining the two alternate traces removes quadratic split loss

The equal average deliberately loses the odd signed split signal. If the same three phase-free vertex scans remain available, define D(τ)=(R_M(τ)−R_F(τ))/2 with R_i(τ)=J_i(τ)/J_i(0). Reflection gives D(r,γ,e)=−D(r,γ,−e). The exact same directed original/alternate intervals at τ=1/25 give D_e=(R_M)_e∈(−.134219,−.134217). The first two Q rows (τ=1/25 and 1/4) have their (r,γ) 2×2 minor in (−.040,−.039), already by the displayed directed output. The opposite block terms vanish exactly by parity at e=0. Thus the three observables (Q(1/25),Q(1/4),D(1/25)) have a nonsingular Jacobian in (r,γ,e) and recover signed split locally if the alternate vertex scans are consistently labeled.

Even if scans are anonymous, the original apex can be found locally from its distinct first ratio: R_original(1/25)∈(.128,.130), both alternate ratios ∈(.022,.024) at the reference, hence still separated in a shape neighborhood. The remaining two scans are unordered; |D| is well-defined with either ordering. By strict D_e and D(r,γ,0)=0, the sign of D on signed e>0 stays fixed on a sufficiently small neighborhood. The restriction of the labeled inverse to that half-space gives a one-sided locally Lipschitz inverse in |e| from (Q(1/25),Q(1/4),|D|). This does not contradict square-root sensitivity of the already averaged scalar scan: it uses the retained inter-apex contrast (not a new raw observable when all vertices were already measured). Pure per-apex normalizations cancel each vertex's gain and offset separately. Passive coordinate relabeling alone cannot reconstruct the missing odd contrast if only the average was kept.
