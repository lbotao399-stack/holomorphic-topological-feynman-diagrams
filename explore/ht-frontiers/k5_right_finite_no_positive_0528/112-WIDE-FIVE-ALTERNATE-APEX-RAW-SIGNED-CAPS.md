# Well-spaced five-reading alternate-apex signed K5 inverse at actual right onset

The primary directed run and an independent cold run both exited successfully. Candidate (.001,.040,.134,.455,.999) was suggested by a numerical scout, but every claimed bound below comes from the directed calculation. The log-ratio determinant in (r,gamma,e) has actual directed endpoints (−2.7111264958889354,−2.709015331466481); one simple strict enclosing interval is (−2.711127,−2.709015). Raw inverse ℓ1 row bounds lie in (55.3077,55.3964), (567.5203,571.8531), (111.2399,112.4124), respectively. Every raw pair magnitude exceeds .00625 at unit reduced gain. This is a wide, dimension-minimal single-scan design for unknown gain and offset, not a global-design optimum theorem. In the same unit-reduced-gain representative its split sensitivity improves the narrow-five direct design (>2,957,637) by >26,000× and the explicit 18-reading retained-contrast estimator (>3523) by >31×, while improving r and gamma relative to both. Unit assignment is emphatically not calibration or a raw comparison under arbitrary per-apex physical gains.

Later optional continuum lower and common-level apex screening blocks are staged separately in `ht_k5_alternate_wide_five_optional_continuum_postprocess_20261222.md.` Add these into the same basis before the global call to avoid any extra angle evaluations. The primary proof does not use them.

Measure one of the two alternate/non-distinguished vertices of the actual near-right source (the distinguished vertex is opposite the unique longest edge). Four adjacent raw increments eliminate arbitrary common additive offset. Three log-magnitude ratios to the first increment eliminate common unknown nonzero gain, cap-independent complex phase and common source normalization. Signed e refers to the whichever alternate was selected; reflection switches e and preserves r,γ and |e|. This is a local statement on the right-onset patch (not distinguished apex linear inversion or global shape inverse). Unit *reduced* gain used for the raw noise representative, not assumed known by inversion. Norms are absolute unlogged raw reading max errors with shape units r, radians gamma, e half leg-radius difference. Ratio derivative adjugate composed with raw pair differences retains shared endpoint correlations; flipping the sign convention cumulative versus remaining cap reverses raw differential globally without changing any row norm.

## Directed Fourier primitive with recalibrated alternate strips

Use the independent actual right-onset signed kernel formula and alternate hyperbolic re-centering from the three-apex shell/fixed finite-pair notes. Preserve source r, gamma and ODD signed e jets, not q=e². Full θ periodic trapezoid uses 384 directed nodes; do NOT use θ-reflection half-grid at the asymmetric alternate. The signed physical primitive derivative with respect to α=2 atan sqrt(a) is sin³(α)/8 times the signed angle-averaged carrier. This is just the previous physical radial weight a/(1+a)^4 transformed by da/dα. The integrand F(α) is odd since sin α switches sign whereas the score is even (pp reciprocates). It satisfies F(π−α)=F(α) after θ↦θ+π: z=cos α and azimuthal sin/cos flip signs together, DD unchanged, finite boosts flip, and spectator harmonic factors unchanged. Thus antiperiodicity and oddness use no equality of the alternate legs or unknown phases. The same identities hold on the actual trapezoid due to even θ count, so 768 Fourier α nodes require only its 192 positive quarter-node evaluations plus exact zero. The quarter endpoints have half of the interior multiplicity in the sine transform.

Use separate original-coordinate Cauchy disks radius 10⁻⁴ and one complex angular strip at a time: |Im θ|≤.24 with real α, or |Im α|≤.24 with real θ. Prior recentered bounds |r'_i|<.74 and |exp(±iγ')|<1.01 apply. Since exp(.24)<1.272, every factor radius product is <.74·1.01·1.272<20/21, so each elementary denominator factor >1/21 and <2, and all four D products have their factor-log branches. This gives pp and inverse modulus <sqrt(42)<7, individual score <10⁷, relative W<100 through the already guarded β argument modulus .35 and its nonzero series, Poisson factor ≤21^10, spectator K<500 by its three finite Fourier numerators (each coefficient components <150, angular and α trigonometric modulus ≤cosh .24<1.03, second azimuthal angle modulus ≤cosh .48<1.12). The bare α primitive density envelope 3·100·10⁷·500·21^10<10²⁶ includes |sin³ α/8|<1. First source derivatives multiply by at most 10⁴ under Cauchy, hence M=10³⁰ suffices everywhere. Neither mixed shape derivatives nor second e coefficient needed. Beta 48-term remainder uses the same 10⁴ source factor.

Take ρ=100/127, valid since exp(.24)>1.27. Angular trapezoid error per sample ≤2Mρ^384/(1−ρ^384). For the exact continuum α density, its k Fourier coefficients bounded by Mρ^|k|, using angular integration first and the independent α strip. Sine coefficients computed from exact α samples via discrete Fourier have k-alias magnitude ≤4Mρ^(768−k)/(1−ρ^768) for k<384. The already outward angular trapezoid error is propagated separately through these sums. The primitive factor is (1−cos kα)/k of modulus ≤2; hence summing all discarded tails and all retained aliased terms with k≤384 gives a uniform cap tail bound
    Tail=8Mρ^384/((1−ρ)(1−ρ^768))+4Mρ^384/(1−ρ).
For rational levels get cos α=(1−a)/(1+a) exactly and evaluate Chebyshev T_k by rational recurrence (not a naive interval recurrence). Cap values thereby have only the angular/sample/arithmetic interval propagation and this explicit uniform tail. No finite differencing in source derivatives.

Standalone Python 3 exact interval source:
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
  if isinstance(a,V):s.a,s.b,s.c,s.e=a.a,a.b,a.c,a.e;return
  s.a,s.b,s.c,s.e=I(a),I(b),I(c),I(e)
 def __add__(s,t):t=V(t);return V(s.a+t.a,s.b+t.b,s.c+t.c,s.e+t.e)
 __radd__=__add__
 def __neg__(s):return V(-s.a,-s.b,-s.c,-s.e)
 def __sub__(s,t):return s+-V(t)
 def __rsub__(s,t):return -s+t
 def __mul__(s,t):
  t=V(t)
  return V(s.a*t.a,s.a*t.b+s.b*t.a,s.a*t.c+s.c*t.a,s.a*t.e+s.e*t.a)
 __rmul__=__mul__
 def root(s):
  a=s.a.root();iv=1/(2*a)
  return V(a,s.b*iv,s.c*iv,s.e*iv)
 def __truediv__(s,t):
  t=V(t);iv=t.a.rec();a=s.a*iv
  return V(a,(s.b-a*t.b)*iv,(s.c-a*t.c)*iv,(s.e-a*t.e)*iv)
 def __rtruediv__(s,t):return V(t)/s
 def __pow__(s,n):
  t=V(1)
  for i in range(n):t=t*s
  return t
 def __repr__(s):return str((s.a,s.b,s.c,s.e))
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

 def table(N,h):
  cstep=I(F(1,2))
  for i in range(h):cstep=((1+cstep)/2).root()
  sstep=(1-cstep*cstep).root()
  c,s=I(1),I(0);out=[]
  for j in range(N):
   out.append((c,s));c,s=c*cstep-s*sstep,s*cstep+c*sstep
  return out
 NT=384;NA=768;quarter=NA//4
 ang=table(NT,6);aa=table(NA,7)
 rho=F(100,127); major=F(10)**30
 EA=2*major*rho**NT/(1-rho**NT)
 Tail=8*major*rho**(NA//2)/((1-rho)*(1-rho**NA))+4*major*rho**(NA//2)/(1-rho)
 assert F('.74')*F('1.01')*F('1.272')<F(20,21)
 assert sum((F(6,25)**k/F(__import__('math').factorial(k)) for k in range(4)),F(0))>F('1.27')
 assert sum((F(6,25)**k/F(__import__('math').factorial(k)) for k in range(5)),F(0))+(F(6,25)**5/F(120))/(1-F(6,25)/6)<F('1.272')
 assert 3*100*10**7*500*21**10<10**26
 assert EA<F('3e-10') and Tail<F('8e-9')
 samples=[(I(0),)*4]
 for j,(z,d) in enumerate(aa[1:quarter+1],1):
  if j==quarter:z,d=I(0),I(1)
  W=V(0)
  for c,s in ang:W=W+fn(c,s,z,d)
  W=W*(d*d*d/(8*NT))
  samples.append(tuple(x+I(-EA,EA) for x in (W.a,W.b,W.c,W.e)))
  if j%16==0:print("exact alternate alpha samples",j,flush=True)
 terms=[]
 for k0 in range(1,NA//2,2):
  total=[I(0)]*4
  for j in range(1,quarter+1):
   w=aa[(j*k0)%NA][1]*(4 if j==quarter else 8)
   total=[v+w*x for v,x in zip(total,samples[j])]
  terms.append((k0,[x/NA for x in total]))
 def cap(level):
  a=F(level);c=(1-a)/(1+a);T=[F(1),c]
  for j in range(2,NA//2):T.append(2*c*T[-1]-T[-2])
  z=[I(-Tail,Tail)]*4
  for k,row in terms:
   w=(1-T[k])/k
   z=[b+w*x for b,x in zip(z,row)]
  return z
 levels=('.001','.040','.134','.455','.999')
 bad=[cap(a) for a in levels]
 rows=[[d-c for c,d in zip(x,y)] for x,y in zip(bad,bad[1:])]
 refs=[X[0] for X in rows]
 gradients=[[v/z[0] for v in z[1:]] for z in rows]
 M=[[a-b for a,b in zip(x,gradients[0])] for x in gradients[1:]]
 def cf(i,j):
  a,b=[k for k in range(3) if k!=i];x,y=[k for k in range(3) if k!=j]
  return (-1)**(i+j)*(M[a][x]*M[b][y]-M[a][y]*M[b][x])
 det=sum(M[0][j]*cf(0,j) for j in range(3))
 inv=[[cf(j,i)/det for j in range(3)] for i in range(3)]
 def E(k): return [(int(j==k)-int(j==k+1))/refs[k] for j in range(5)]
 dR=[[a-b for a,b in zip(E(i),E(0))] for i in (1,2,3)]
 results=[]
 for i in range(3):
  co=[sum(inv[i][k]*dR[k][j] for k in range(3)) for j in range(5)]
  lims=[(F(x.l,D),F(x.h,D)) for x in co]
  results.append((sum(min(abs(l),abs(h)) if l*h>0 else F(0) for l,h in lims),sum(max(abs(l),abs(h)) for l,h in lims)))
 print("ALT optimized levels",levels,"interval increments",refs,"ratio det",det,"raw inverse bounds",[(float(a),float(b)) for a,b in results],flush=True)
 assert F('-2.711127')<F(det.l,D)<F(det.h,D)<F('-2.709015')
 assert all(F(z.h,D)<F('-.00625') for z in refs)
 assert all(b<F(u) for (a,b),u in zip(results, (F('55.40'),F('571.86'),F('112.42'))))
 print("PASS alternate wider five design",flush=True)
calc(True)

```
