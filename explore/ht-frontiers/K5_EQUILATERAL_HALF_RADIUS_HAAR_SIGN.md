# Equilateral r=1/2 — exact sign of the complete radial Haar integral

Source vertices −1/2 and 1/4 ± i√3/4. The three true sides are equal, so remove the one common positive β and the one positive fixed phase. The observable uses the original A−E signed marks and normalized inner/exterior circle means; radial measure is (1−v²)/(2v²)dv throughout (0,1]. It is not the full graph or an arbitrary equilateral family.

## Complete disjoint partition and symmetry

Use outer centers 1,i,−1,−i; with z=ξ_c(1+ir)/(1−ir), each cardinal chart uses |r|≤√2−1. Around centers 1,−1,i split off |r|≤1/4. The remaining wings and entire −i chart form the complement. Anchor chart r=vt, so v∈[0,C(t)] and C(t)=min(1,1/(4|t|)); on reciprocal tails t=±1/u, C=u/4 for u≤1. The computed anchor atlas includes |t|≤1; 1≤|t|≤2; 2≤|t|≤32; and analytic bounds for |t|>32. P5 computed directly for |t|≤32 plus analytic tail. Chart endpoints have measure zero.

Inner equilateral symmetry w→e^(2πi/3)w permutes labels, so the w=i(1+iy)/(1−iy) wedge y∈[-1/√3,1/√3] is exactly one third of inner angular integral. Separately source conjugation and z→−bar z,w→bar w swap P0/P3 and source labels, preserving the complete tilt sum (global axial tilt negation permutes rows). This maps axial +1/−1 charts to each other, P5 signs to one another, and exterior complement representatives to their partners (center1 negative-r ↔ center−1 positive-r, center−1 negative-r ↔ center1 positive-r, center i positive-r ↔ center i negative-r, center −i positive half ↔ its negative half). Reflection maps any inner period wedge onto another equal period, so inner multiplication ×3 and outer reflection ×2 are independent. For main P5 both t signs were computed explicitly, hence only ×3. Old far axial run covers both inner half circles y∈[-1,1], so ×2 only after computing both t signs.

## Geometry and exact interval method

At each site λ=(1-a w)/(1+a w)=A+iB. For outer center ξ_c and anchor ξ, with C0,S0 the cosine/sine of their half-angle difference, put C=C0−r S0, S=S0+r C0. Exact Poisson factor is P=2v A(1+r²)/δ, δ=4[(v A C)^2+(v B C−S)^2]. On anchor arc hot δ=4v² q with q=A²+(B−t)^2, factor out v. Total powers per row are 10, with anchor column powers 7/2,7/2,3, invariant over tilts. Azimuthal Jacobian for r=vt gives normalized factor v/[π(1+r²)]. Therefore the factored prefactors are 8(1+r²)^9/[π²(1+y²)] and radial moment F2 for axial, 16(1+r²)^9/[π²(1+y²)] and F3 for unscaled P5, 1024(1+r²)^9/[π²(1+y²)] and F8 off-axis. F_k(v)=v^(k+1)/(2(k+1))−v^(k+3)/(2(k+3)). The off_half optimization divides out score/v² and switches to F10. Reciprocal Jacobian |dt|=du/u². r=v t exactly; in u-tail r=±zeta/4 with v=C zeta. No baseline subtraction or cap pasting is used in this shape's certificate.

A row at mark i uses d_i=1 and d_j=d_k=5/4; after common positives the projected axial score is cosh X cosh Y−cosh(3Y/2), X=l_i−(l_j+l_k)/2,Y=l_j−l_k,l_i=(1/2)log(P3/P0). For evaluation set R_i=D0_i/D3_i after dropping common hot v² powers; relative fourth-root variables give U=e^X and S=e^(Y/2). The code combines the equivalent two positive terms [(U−1)²/U·(S²+S^-2)/2−(S−1)²(1+S+S²+S³+S⁴)/S³]/2. Mark bases positive; common base factoring and verified sorted Laurent polynomials tighten only uppers. At v≥2/5 the nonpositive clamp is rigorous: R_boost≤log(5/2), all source radius distances=log3, so d_H(placed,0)≤log(15/2). Then Wmax/Wmin≤√cosh(log(15/2))<1954/1000<2 using equal β and P0P3=(4cosh² transverse)^−1. The universal 2:1 score theorem applies. Separate local ratio clamp uses directed computed W bounds; no sign is inferred from samples.

All interval arithmetic is outward 96-bit fixed-point integers; constants π from directed Machin atan and sqrt2/3 from exact isqrt. Input source intervals enclose exact quadratic algebraics. Derivative-guided λ range intersects naive enclosure (mean value, rational quadratic ratio). Scalar cold lower δ bounds follow from completion-square |λ|/A≤5/3; off S²≥1/17, anchor-adjacent S²≥9/32. Every signed density box multiplied by positive exact radial moments and angular area. Code proof obligations are algebraic; all three exact replay drivers below were executed from clean inputs and returned exit code zero.

## Exact numerator ledger (2^96 common denominator)

After prescribed reflections and inner-period weights:
- Axial |t|≤1: upper −380182374215702101595808, main replay, 4 intervals.
- Axial 1≤|t|≤2: upper −1491543273535386915744, main replay, 4 intervals.
- P5 |t|≤32: upper 491212752064123116801504, main replay, 12 intervals.
- Off-axis: upper −172291947212947860842496. Three signed representative uppers from main [−3751172440571632926720,−16324925851198528567296,−15205081318283516077056]; fourth from off_half (−1301757839232942027865088,6565855074562367430656). Sum upper representatives and ×6.
Subtotal exact upper −62753112638062232552544/2^96 and lower −97709376641499177364012128/2^96.
- Axial 2≤|t|≤32: far replay uses 16 exact intervals, total within (−6,+2)/10^9 after reflection. This is actual signed axial mass, not a baseline correction.

For |t|≥32 in any small anchor chart, v≤1/(4|t|), |λ|≤3, q^1/2≥(29/32)|t|. Cold denominators δ>.9, since for adjacent anchors |S|≥3/(4√2), |C|≤5/(4√2), |vB|≤1/96, and opposite anchor |S|=1. With ∏ A^α≤3^10, (1+r²)^9<2, absolute row coefficient sum 6, the fixed chart constants including inner measure are <2^28 before powers |t|^-7 (axial) or |t|^-6 (P5). The angular-normalized inner y factor costs at most 1 after both charts. E.g. use (32/29)^7<3 and (10/9)^7<3 with prefactors 8 or16 respectively. Use F2(1/(4|t|))≤1/(384|t|³) and F3(1/(4|t|))≤1/(2048|t|⁴). Both signs and both axial centers give ≤2^30/(384·9·32^9)<2^-26, and both P5 tails give ≤2^29/(2048·9·32^9)<2^-28. Combined allowance 2^-25 strictly safe.

The complete prephase/common-beta-stripped mass is therefore in [-1234000,-760]/10^9 by exact rational arithmetic. Restoring the common positive β and true phase leaves strict negative sign, no quantitative rescaling asserted here.

## Frozen portable exact replay SHA-256 (Python code only, final newline)

- `main.py` — a079ac6782b6e6e7c39e201cd543b4ab03cc638b242c53cac5436ccbf2178712
- `far.py` — 070ea1734a860dfa8a1f3697d2b762a8ea9cd94b9caa1db8ba71d9f337c8a97a
- `off_half.py` — 76cff4015a10f0fb76f64314e03827107bc70b273843e3df45b47f74f71a38f1
Each driver is standalone and uses the Python standard library only. Save the three code blocks below with the given filenames and run each with Python 3. The independently parsed replay outputs give a tighter outward display interval of (−0.001233301, −0.00000076046).

## Optional strictly local physical persistence (not global equilateral extrapolation)
Use v*=1/128 and E=(1+rho)/(1−rho)=3 for rho=1/2. On v≥v*, paired angular Cauchy gives normalized absolute row mean ≤3/64 without common beta and positive radial interval mass <64, contribution <3. Below v*, with hot P≤E/v, cold P≤2Ev on anchor arcs and off P≤9Ev, integrate one available hot factor. Absolute weighted sum (coefficient 6 without beta) contributions upper 128·3^9/128^3, 48·3^9/128^4, and 27^10/(3·128^9) respectively for axial, P5, complement. Total upper =38783191205187648915/9223372036854775808<17/4. After physical source shifts (divide by the original positive common beta, not a new beta), each positive row changes relatively by ≤e^(14ε) by the previously proved row perturbation. At actual max hyperbolic displacement ε=1/10^8, change ≤(17/4)·14/(10^8−14)<596/10^9. The complete mass remains <−164/10^9 in this local normalization. This is an open ball in actual labeled points and yields a short certified equilateral-radius interval only; no general equilateral classification.

## Standalone replay drivers

### `main.py`

```python
from fractions import Fraction as F
from math import isqrt
from itertools import product
import sys
B=1<<96
def up(n,d):return -((-n)//d)
def Q(q):
 q=F(q);return q.numerator*B//q.denominator,up(q.numerator*B,q.denominator)
def I(a,b):return Q(a)[0],Q(b)[1]
Z=Q(0);O=Q(1)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[1],-a[0]
def sub(a,b):return add(a,neg(b))
def mul(a,b):
 z=[i*j for i in a for j in b];return min(z)//B,up(max(z),B)
def sq(a):
 q=[x*x for x in a];return (0 if a[0]<=0<=a[1] else min(q)//B),up(max(q),B)
def inv(a):
 assert a[0]>0
 return B*B//a[1],up(B*B,a[0])
def sqrt(a):
 assert a[0]>=0
 p=isqrt(a[1]*B);return isqrt(a[0]*B),p+(p*p<a[1]*B)
def sc(a,q):return mul(a,Q(q))
def P(a,n):
 if n==0:return O
 if n==1:return a
 b=P(sq(a),n//2);return b if n%2==0 else mul(b,a)
def fourth(a):return sqrt(sqrt(a))
def rootpower(a,n):return mul(P(a,n//4),P(fourth(a),n%4))
def cmul(a,b):return sub(mul(a[0],b[0]),mul(a[1],b[1])),add(mul(a[0],b[1]),mul(a[1],b[0]))
def at(x):
 p=sum(F((-1)**j)*x**(2*j+1)/(2*j+1) for j in range(50));q=p+x**101/101;return I(p,q)
pi=sub(sc(at(F(1,5)),16),sc(at(F(1,239)),4))
r3=sc(sqrt(Q(3)),F(1,4));src=[(Q(F(-1,2)),Z),(Q(F(1,4)),r3),(Q(F(1,4)),neg(r3))]
c45=sqrt(Q(F(1,2)));CV=[O,c45,Z,neg(c45),neg(O),neg(c45),Z,c45];SV=[Z,c45,O,c45,Z,neg(c45),neg(O),neg(c45)]
def old_cayley(i,y,ori):
 A0,B0=src[i]
 co=mul(sub(O,sq(y)),inv(add(O,sq(y))));si=mul(sc(y,2),inv(add(O,sq(y))))
 ar,ai=cmul((A0,B0),(sc(si,-ori),sc(co,ori)))
 D=add(sq(add(O,ar)),sq(ai));D=(max(D[0],Q(F(1,4))[0]),min(D[1],Q(F(9,4))[1]))
 A=mul(Q(F(3,4)),inv(D)); b=sc(mul(ai,inv(D)),-2)
 # exact radial disc bounds
 b=(max(b[0],Q(F(-4,3))[0]),min(b[1],Q(F(4,3))[1]))
 return A,b
def cayley(i,y,ori):
 A0,B0=old_cayley(i,Z,ori);R0=add(sq(A0),sq(B0))
 d0,d1,d2=O,sc(B0,2),R0
 def poly(p,y):
  p0,p1,p2=p
  return add(p0,add(mul(p1,y),mul(p2,sq(y))))
 D0=poly((d0,d1,d2),y);D=(max(D0[0],Q(F(1,9))[0]),D0[1])
 mid=(y[0]+y[1])//2; ym=(mid,mid);Dm=poly((d0,d1,d2),ym)
 def ratio(p):
  p0,p1,p2=p
  N=poly(p,y); q=mul(N,inv(D))
  der=(sub(mul(p1,d0),mul(p0,d1)),sc(sub(mul(p2,d0),mul(p0,d2)),2),sub(mul(p2,d1),mul(p1,d2)))
  t=add(mul(poly(p,ym),inv(Dm)),mul(mul(poly(der,y),inv(sq(D))),sub(y,ym)))
  return max(q[0],t[0]),min(q[1],t[1])
 A=ratio((A0,Z,A0));b=ratio((B0,sub(R0,O),neg(B0)))
 return (max(A[0],Q(F(1,3))[0]),min(A[1],Q(3)[1])),(max(b[0],Q(F(-4,3))[0]),min(b[1],Q(F(4,3))[1]))
def mprimitive(C,a,b,k):
 return mul(P(C,k+1),sub(Q((b**(k+1)-a**(k+1))/(2*(k+1))),sc(sq(C),(b**(k+3)-a**(k+3))/(2*(k+3)))))
def region(mode,ch,x0,x1,y0,y1,nx,ny,nv,s0=F(0),s1=F(1),ori=1,sgn=1):
 out=Z
 for jy in range(ny):
  yl=add(y0,sc(sub(y1,y0),F(jy,ny)));yh=add(y0,sc(sub(y1,y0),F(jy+1,ny)));y=(yl[0],yh[1]);ystep=sc(sub(y1,y0),F(1,ny))
  AA,BB=zip(*(cayley(i,y,ori) for i in range(3)))
  ynorm=mul(inv(mul(sq(pi),add(O,sq(y)))),ystep)
  for jx in range(nx):
   xa=add(x0,sc(sub(x1,x0),F(jx,nx)));xb=add(x0,sc(sub(x1,x0),F(jx+1,nx)));xx=(xa[0],xb[1]);dx=sc(sub(x1,x0),F(1,nx))
   if mode.endswith('u'):
    t=inv(xx);C=sc(xx,F(1,4)); jac=sq(t)
   elif mode in ('a','p'):
    t=xx; jac=O
    C=I(min(F(1),F(B,4*max(1,t[1]))),min(F(1),F(B,4*max(1,t[0]))))
   else:C=O;jac=O
   if mode!='o':t=sc(t,sgn)
   if mode!='o':q=[add(sq(a),sq(sub(t,b))) for a,b in zip(AA,BB)]
   for jz in range(nv):
    za=s0+(s1-s0)*F(jz,nv);zb=s0+(s1-s0)*F(jz+1,nv);z=I(za,zb);v=mul(C,z)
    r=xx if mode=='o' else (sc(z,F(sgn,4)) if mode.endswith('u') else mul(v,t))
    if mode!='o':r=(max(Q(F(-1,4))[0],r[0]),min(Q(F(1,4))[1],r[1]))
    Ds=[]
    for anchor in [2,0,1]:
     hot=mode!='o' and anchor==ch
     if hot:Ds.append(q);continue
     k=(ch-anchor)%8;ca=CV[k];sa=SV[k];cs=sub(ca,mul(r,sa));sn=add(sa,mul(r,ca))
     vals=[sc(add(sq(mul(v,mul(a,cs))),sq(sub(mul(v,mul(b,cs)),sn))),4) for a,b in zip(AA,BB)]
     ds0=Q(F(36,425) if mode=='o' else F(81,200))[0]
     Ds.append([(max(d[0],ds0),d[1]) for d in vals])
    RR=[mul(Ds[0][i],inv(Ds[1][i])) for i in range(3)]
    g=Z
    dw=[];sv=[];Lc=O
    for i in range(3):Lc=mul(Lc,mul(rootpower(AA[i],14),inv(mul(rootpower(mul(Ds[0][i],Ds[1][i]),5),Ds[2][i]))))
    for m in range(3):
     j,k=[l for l in range(3) if l!=m]
     U=fourth(mul(sq(RR[m]),inv(mul(RR[j],RR[k]))));S=fourth(mul(RR[j],inv(RR[k])))
     ss=sq(S);cY=sc(add(ss,inv(ss)),F(1,2));pp=Z
     for n in range(5):pp=add(pp,P(S,n))
     score=sc(sub(mul(mul(sq(sub(U,O)),inv(U)),cY),mul(mul(sq(sub(S,O)),pp),inv(P(S,3)))),F(1,2))
     L=O
     for i in range(3):
      d=4 if i==m else 5
      L=mul(L,mul(rootpower(AA[i],2*d+4),inv(mul(rootpower(mul(Ds[0][i],Ds[1][i]),d),Ds[2][i]))))
     g=add(g,mul(L,score))
     dw.append(mul(fourth(mul(Ds[0][m],Ds[1][m])),inv(sqrt(AA[m]))));sv.append(score)
    wlo=min(w[0] for w in dw);whi=max(w[1] for w in dw)
    m=(wlo,wlo);centered=Z
    for V0,W0 in zip(sv,dw):centered=add(centered,mul(sub(W0,m),V0))
    coeff=[[0,0,8,16,18,10,2],[0,8,44,84,88,46,9],[8,44,130,210,205,104,20],[16,84,210,320,300,148,28],[18,88,205,300,270,129,24],[10,46,104,148,129,60,11],[2,9,20,28,24,11,2]]
    best=None
    from itertools import permutations
    for i,j,k in permutations(range(3)):
     if RR[i][0]>RR[j][1] or RR[j][0]>RR[k][1] or RR[i][0]>RR[k][1]:continue
     A=fourth(mul(RR[j],inv(RR[i]))); B0=fourth(mul(RR[k],inv(RR[j])))
     if A[1]<B or B0[1]<B:continue
     A=(max(B,A[0]),A[1]);B0=(max(B,B0[0]),B0[1])
     x=sub(A,O);y0s=sub(B0,O)
     poly=0
     # For the signed upper, only use lower endpoint of positive numerator.
     xp=[P(x,k)[0] for k in range(7)];yp=[P(y0s,k)[0] for k in range(7)]
     for p0 in range(7):
      for p1 in range(7):poly+=coeff[p0][p1]*xp[p0]*yp[p1]//B
     ub=neg(mul((poly,poly),inv(sc(mul(P(A,3),P(B0,3)),4))))[1]
     best=ub if best is None else max(best,ub)
    assert best is not None
    upper0=mul(Lc,add(mul(m,(best,best)),centered))[1]
    g=(g[0],min(g[1],upper0));assert g[0]<=g[1]
    if v[0]>=Q(F(2,5))[1] or whi<=2*wlo:
     ratio=F(1954,1000) if v[0]>=Q(F(2,5))[1] else F(2)
     ratio=min(ratio,F(whi,wlo))
     rlo=F(max(q[0] for q in RR),min(q[1] for q in RR));spread=max(F(0),(1-1/rlo)/2)
     sharper=mul(Lc,sc(m,-(1-ratio/2)*spread**2/2))[1]
     g=(g[0],min(g[1],sharper));assert g[0]<=g[1]
    k=8 if mode=='o' else (2 if mode.startswith('a') else 3)
    pre=1024 if mode=='o' else (8 if mode.startswith('a') else 16)
    out=add(out,sc(mul(mul(mul(mul(mul(g,P(add(O,sq(r)),9)),ynorm),jac),dx),mprimitive(C,za,zb,k)),pre))
 print(mode,ch,ori,sgn,y0,y1,'EX',out,'/',B,[float(F(x,B)) for x in out],flush=True)
 return out
Y=inv(sqrt(Q(3))); ed=sub(sqrt(Q(2)),O); qtr=Q(F(1,4))
Ax=[region('a',0,Z,O,neg(Y),Y,34,44,36,A,C,1,sn) for sn in (1,-1) for A,C in [(F(0),F(2,5)),(F(2,5),F(1))]]
AxR=[region('au',0,Q(U),Q(V),neg(Y),Y,22,28,20,F(0),F(1),1,sn) for sn in (1,-1) for U,V in [(F(1,2),F(10,11)),(F(10,11),F(1))]]
Ps=[]
for sn in (1,-1):
 Ps.append(region('p',1,Z,O,neg(Y),Y,28,48,32,F(0),F(1),1,sn))
 for j in range(5):
  Ps.append(region('pu',1,Q(F(1,2**(j+1))),Q(F(1,2**j)),neg(Y),Y,10,24,12,F(0),F(1),1,sn))
Off=[region('o',ch,lo,hi,neg(Y),Y,32,48,32) for ch,lo,hi in [(0,neg(ed),neg(qtr)),(2,neg(ed),neg(qtr)),(1,qtr,ed)]]
assert 6*sum(x[1] for x in Ax)==-380182374215702101595808
assert 6*sum(x[1] for x in AxR)==-1491543273535386915744
assert 3*sum(x[1] for x in Ps)==491212752064123116801504
assert [x[1] for x in Off]==[-3751172440571632926720,-16324925851198528567296,-15205081318283516077056]
```

### `far.py`

```python
from fractions import Fraction as F
from math import isqrt
from itertools import product
import sys
B=1<<96
def up(n,d):return -((-n)//d)
def Q(q):
 q=F(q);return q.numerator*B//q.denominator,up(q.numerator*B,q.denominator)
def I(a,b):return Q(a)[0],Q(b)[1]
Z=Q(0);O=Q(1)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[1],-a[0]
def sub(a,b):return add(a,neg(b))
def mul(a,b):
 z=[i*j for i in a for j in b];return min(z)//B,up(max(z),B)
def sq(a):
 q=[x*x for x in a];return (0 if a[0]<=0<=a[1] else min(q)//B),up(max(q),B)
def inv(a):
 assert a[0]>0
 return B*B//a[1],up(B*B,a[0])
def sqrt(a):
 assert a[0]>=0
 p=isqrt(a[1]*B);return isqrt(a[0]*B),p+(p*p<a[1]*B)
def sc(a,q):return mul(a,Q(q))
def P(a,n):
 if n==0:return O
 if n==1:return a
 b=P(sq(a),n//2);return b if n%2==0 else mul(b,a)
def fourth(a):return sqrt(sqrt(a))
def rootpower(a,n):return mul(P(a,n//4),P(fourth(a),n%4))
def cmul(a,b):return sub(mul(a[0],b[0]),mul(a[1],b[1])),add(mul(a[0],b[1]),mul(a[1],b[0]))
def at(x):
 p=sum(F((-1)**j)*x**(2*j+1)/(2*j+1) for j in range(50));q=p+x**101/101;return I(p,q)
pi=sub(sc(at(F(1,5)),16),sc(at(F(1,239)),4))
r3=sc(sqrt(Q(3)),F(1,4));src=[(Q(F(-1,2)),Z),(Q(F(1,4)),r3),(Q(F(1,4)),neg(r3))]
c45=sqrt(Q(F(1,2)));CV=[O,c45,Z,neg(c45),neg(O),neg(c45),Z,c45];SV=[Z,c45,O,c45,Z,neg(c45),neg(O),neg(c45)]
def old_cayley(i,y,ori):
 A0,B0=src[i]
 co=mul(sub(O,sq(y)),inv(add(O,sq(y))));si=mul(sc(y,2),inv(add(O,sq(y))))
 ar,ai=cmul((A0,B0),(sc(si,-ori),sc(co,ori)))
 D=add(sq(add(O,ar)),sq(ai));D=(max(D[0],Q(F(1,4))[0]),min(D[1],Q(F(9,4))[1]))
 A=mul(Q(F(3,4)),inv(D)); b=sc(mul(ai,inv(D)),-2)
 # exact radial disc bounds
 b=(max(b[0],Q(F(-4,3))[0]),min(b[1],Q(F(4,3))[1]))
 return A,b
def cayley(i,y,ori):
 A0,B0=old_cayley(i,Z,ori);R0=add(sq(A0),sq(B0))
 d0,d1,d2=O,sc(B0,2),R0
 def poly(p,y):
  p0,p1,p2=p
  return add(p0,add(mul(p1,y),mul(p2,sq(y))))
 D0=poly((d0,d1,d2),y);D=(max(D0[0],Q(F(1,9))[0]),D0[1])
 mid=(y[0]+y[1])//2; ym=(mid,mid);Dm=poly((d0,d1,d2),ym)
 def ratio(p):
  p0,p1,p2=p
  N=poly(p,y); q=mul(N,inv(D))
  der=(sub(mul(p1,d0),mul(p0,d1)),sc(sub(mul(p2,d0),mul(p0,d2)),2),sub(mul(p2,d1),mul(p1,d2)))
  t=add(mul(poly(p,ym),inv(Dm)),mul(mul(poly(der,y),inv(sq(D))),sub(y,ym)))
  return max(q[0],t[0]),min(q[1],t[1])
 A=ratio((A0,Z,A0));b=ratio((B0,sub(R0,O),neg(B0)))
 return (max(A[0],Q(F(1,3))[0]),min(A[1],Q(3)[1])),(max(b[0],Q(F(-4,3))[0]),min(b[1],Q(F(4,3))[1]))
def mprimitive(C,a,b,k):
 return mul(P(C,k+1),sub(Q((b**(k+1)-a**(k+1))/(2*(k+1))),sc(sq(C),(b**(k+3)-a**(k+3))/(2*(k+3)))))
def region(mode,ch,x0,x1,y0,y1,nx,ny,nv,s0=F(0),s1=F(1),ori=1,sgn=1):
 out=Z
 for jy in range(ny):
  yl=y0+(y1-y0)*F(jy,ny);yh=y0+(y1-y0)*F(jy+1,ny);y=I(yl,yh)
  AA,BB=zip(*(cayley(i,y,ori) for i in range(3)))
  ynorm=mul(inv(mul(sq(pi),add(O,sq(y)))),Q(yh-yl))
  for jx in range(nx):
   xa=add(x0,sc(sub(x1,x0),F(jx,nx)));xb=add(x0,sc(sub(x1,x0),F(jx+1,nx)));xx=(xa[0],xb[1]);dx=sc(sub(x1,x0),F(1,nx))
   if mode.endswith('u'):
    t=inv(xx);C=sc(xx,F(1,4)); jac=sq(t)
   elif mode in ('a','p'):
    t=xx; jac=O
    C=I(min(F(1),F(B,4*max(1,t[1]))),min(F(1),F(B,4*max(1,t[0]))))
   else:C=O;jac=O
   if mode!='o':t=sc(t,sgn)
   if mode!='o':q=[add(sq(a),sq(sub(t,b))) for a,b in zip(AA,BB)]
   for jz in range(nv):
    za=s0+(s1-s0)*F(jz,nv);zb=s0+(s1-s0)*F(jz+1,nv);z=I(za,zb);v=mul(C,z)
    r=xx if mode=='o' else (sc(z,F(sgn,4)) if mode.endswith('u') else mul(v,t))
    if mode!='o':r=(max(Q(F(-1,4))[0],r[0]),min(Q(F(1,4))[1],r[1]))
    Ds=[]
    for anchor in [2,0,1]:
     hot=mode!='o' and anchor==ch
     if hot:Ds.append(q);continue
     k=(ch-anchor)%8;ca=CV[k];sa=SV[k];cs=sub(ca,mul(r,sa));sn=add(sa,mul(r,ca))
     vals=[sc(add(sq(mul(v,mul(a,cs))),sq(sub(mul(v,mul(b,cs)),sn))),4) for a,b in zip(AA,BB)]
     ds0=Q(F(36,425) if mode=='o' else F(81,200))[0]
     Ds.append([(max(d[0],ds0),d[1]) for d in vals])
    RR=[mul(Ds[0][i],inv(Ds[1][i])) for i in range(3)]
    g=Z
    dw=[]
    for m in range(3):
     j,k=[l for l in range(3) if l!=m]
     U=fourth(mul(sq(RR[m]),inv(mul(RR[j],RR[k]))));S=fourth(mul(RR[j],inv(RR[k])))
     ss=sq(S);cY=sc(add(ss,inv(ss)),F(1,2));pp=Z
     for n in range(5):pp=add(pp,P(S,n))
     score=sc(sub(mul(mul(sq(sub(U,O)),inv(U)),cY),mul(mul(sq(sub(S,O)),pp),inv(P(S,3)))),F(1,2))
     L=O
     for i in range(3):
      d=4 if i==m else 5
      L=mul(L,mul(rootpower(AA[i],2*d+4),inv(mul(rootpower(mul(Ds[0][i],Ds[1][i]),d),Ds[2][i]))))
     g=add(g,mul(L,score))
     dw.append(mul(fourth(mul(Ds[0][m],Ds[1][m])),inv(sqrt(AA[m]))))
    if v[0]>=Q(F(2,5))[1] or max(w[1] for w in dw)<=2*min(w[0] for w in dw):g=(g[0],min(0,g[1]));assert g[0]<=g[1]
    k=8 if mode=='o' else (2 if mode.startswith('a') else 3)
    pre=1024 if mode=='o' else (8 if mode.startswith('a') else 16)
    out=add(out,sc(mul(mul(mul(mul(mul(g,P(add(O,sq(r)),9)),ynorm),jac),dx),mprimitive(C,za,zb,k)),pre))
 print(mode,ch,ori,sgn,y0,y1,'EX',out,'/',B,[float(F(x,B)) for x in out],flush=True)
 return out
out=[]
for ori in (1,-1):
 for sn in (1,-1):
  for j in range(1,5):
   out.append(region('au',0,Q(F(1,2**(j+1))),Q(F(1,2**j)),F(-1),F(1),10,24,12,F(0),F(1),ori,sn))
assert F(2*sum(x[1] for x in out),B)<F(2,10**9)
assert F(2*sum(x[0] for x in out),B)>F(-6,10**9)
```

### `off_half.py`

```python
from fractions import Fraction as F
from math import isqrt
from itertools import product
import sys
B=1<<96
def up(n,d):return -((-n)//d)
def Q(q):
 q=F(q);return q.numerator*B//q.denominator,up(q.numerator*B,q.denominator)
def I(a,b):return Q(a)[0],Q(b)[1]
Z=Q(0);O=Q(1)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[1],-a[0]
def sub(a,b):return add(a,neg(b))
def mul(a,b):
 z=[i*j for i in a for j in b];return min(z)//B,up(max(z),B)
def sq(a):
 q=[x*x for x in a];return (0 if a[0]<=0<=a[1] else min(q)//B),up(max(q),B)
def inv(a):
 assert a[0]>0
 return B*B//a[1],up(B*B,a[0])
def sqrt(a):
 assert a[0]>=0
 p=isqrt(a[1]*B);return isqrt(a[0]*B),p+(p*p<a[1]*B)
def sc(a,q):return mul(a,Q(q))
def P(a,n):
 if n==0:return O
 if n==1:return a
 b=P(sq(a),n//2);return b if n%2==0 else mul(b,a)
def fourth(a):return sqrt(sqrt(a))
def rootpower(a,n):return mul(P(a,n//4),P(fourth(a),n%4))
def cmul(a,b):return sub(mul(a[0],b[0]),mul(a[1],b[1])),add(mul(a[0],b[1]),mul(a[1],b[0]))
def at(x):
 p=sum(F((-1)**j)*x**(2*j+1)/(2*j+1) for j in range(50));q=p+x**101/101;return I(p,q)
pi=sub(sc(at(F(1,5)),16),sc(at(F(1,239)),4))
r3=sc(sqrt(Q(3)),F(1,4));src=[(Q(F(-1,2)),Z),(Q(F(1,4)),r3),(Q(F(1,4)),neg(r3))]
c45=sqrt(Q(F(1,2)));CV=[O,c45,Z,neg(c45),neg(O),neg(c45),Z,c45];SV=[Z,c45,O,c45,Z,neg(c45),neg(O),neg(c45)]
def old_cayley(i,y,ori):
 A0,B0=src[i]
 co=mul(sub(O,sq(y)),inv(add(O,sq(y))));si=mul(sc(y,2),inv(add(O,sq(y))))
 ar,ai=cmul((A0,B0),(sc(si,-ori),sc(co,ori)))
 D=add(sq(add(O,ar)),sq(ai));D=(max(D[0],Q(F(1,4))[0]),min(D[1],Q(F(9,4))[1]))
 A=mul(Q(F(3,4)),inv(D)); b=sc(mul(ai,inv(D)),-2)
 # exact radial disc bounds
 b=(max(b[0],Q(F(-4,3))[0]),min(b[1],Q(F(4,3))[1]))
 return A,b
def cayley(i,y,ori):
 A0,B0=old_cayley(i,Z,ori);R0=add(sq(A0),sq(B0))
 d0,d1,d2=O,sc(B0,2),R0
 def poly(p,y):
  p0,p1,p2=p
  return add(p0,add(mul(p1,y),mul(p2,sq(y))))
 D0=poly((d0,d1,d2),y);D=(max(D0[0],Q(F(1,9))[0]),D0[1])
 mid=(y[0]+y[1])//2; ym=(mid,mid);Dm=poly((d0,d1,d2),ym)
 def ratio(p):
  p0,p1,p2=p
  N=poly(p,y); q=mul(N,inv(D))
  der=(sub(mul(p1,d0),mul(p0,d1)),sc(sub(mul(p2,d0),mul(p0,d2)),2),sub(mul(p2,d1),mul(p1,d2)))
  t=add(mul(poly(p,ym),inv(Dm)),mul(mul(poly(der,y),inv(sq(D))),sub(y,ym)))
  return max(q[0],t[0]),min(q[1],t[1])
 A=ratio((A0,Z,A0));b=ratio((B0,sub(R0,O),neg(B0)))
 return (max(A[0],Q(F(1,3))[0]),min(A[1],Q(3)[1])),(max(b[0],Q(F(-4,3))[0]),min(b[1],Q(F(4,3))[1]))
def mprimitive(C,a,b,k):
 return mul(P(C,k+1),sub(Q((b**(k+1)-a**(k+1))/(2*(k+1))),sc(sq(C),(b**(k+3)-a**(k+3))/(2*(k+3)))))
def region(mode,ch,x0,x1,y0,y1,nx,ny,nv,s0=F(0),s1=F(1),ori=1,sgn=1):
 out=Z
 for jy in range(ny):
  yl=add(y0,sc(sub(y1,y0),F(jy,ny)));yh=add(y0,sc(sub(y1,y0),F(jy+1,ny)));y=(yl[0],yh[1]);ystep=sc(sub(y1,y0),F(1,ny))
  AA,BB=zip(*(cayley(i,y,ori) for i in range(3)))
  ynorm=mul(inv(mul(sq(pi),add(O,sq(y)))),ystep)
  for jx in range(nx):
   xa=add(x0,sc(sub(x1,x0),F(jx,nx)));xb=add(x0,sc(sub(x1,x0),F(jx+1,nx)));xx=(xa[0],xb[1]);dx=sc(sub(x1,x0),F(1,nx))
   if mode.endswith('u'):
    t=inv(xx);C=sc(xx,F(1,4)); jac=sq(t)
   elif mode in ('a','p'):
    t=xx; jac=O
    C=I(min(F(1),F(B,4*max(1,t[1]))),min(F(1),F(B,4*max(1,t[0]))))
   else:C=O;jac=O
   if mode!='o':t=sc(t,sgn)
   if mode!='o':q=[add(sq(a),sq(sub(t,b))) for a,b in zip(AA,BB)]
   for jz in range(nv):
    za=s0+(s1-s0)*F(jz,nv);zb=s0+(s1-s0)*F(jz+1,nv);z=I(za,zb);v=mul(C,z)
    r=xx if mode=='o' else (sc(z,F(sgn,4)) if mode.endswith('u') else mul(v,t))
    if mode!='o':r=(max(Q(F(-1,4))[0],r[0]),min(Q(F(1,4))[1],r[1]))
    Ds=[];de=[]
    for anchor in [2,0,1]:
     hot=mode!='o' and anchor==ch
     if hot:Ds.append(q);continue
     k=(ch-anchor)%8;ca=CV[k];sa=SV[k];cs=sub(ca,mul(r,sa));sn=add(sa,mul(r,ca))
     vals=[sc(add(sq(mul(v,mul(a,cs))),sq(sub(mul(v,mul(b,cs)),sn))),4) for a,b in zip(AA,BB)]
     ds0=Q(F(36,425) if mode=='o' else F(81,200))[0]
     Ds.append([(max(d[0],ds0),d[1]) for d in vals])
     de.append({(i,j):sc(add(sc(mul(sub(BB[i],BB[j]),mul(cs,sn)),-2),mul(mul(v,sub(add(sq(AA[i]),sq(BB[i])),add(sq(AA[j]),sq(BB[j])))),sq(cs))),4) for i,j in product(range(3),repeat=2) if i!=j})
    RR=[mul(Ds[0][i],inv(Ds[1][i])) for i in range(3)]
    dif={(i,j):mul(sub(mul(de[0][i,j],Ds[1][j]),mul(Ds[0][j],de[1][i,j])),inv(mul(Ds[1][i],Ds[1][j]))) for i,j in product(range(3),repeat=2) if i!=j}
    g=Z
    dw=[];sv=[];Lc=O
    for i in range(3):Lc=mul(Lc,mul(rootpower(AA[i],14),inv(mul(rootpower(mul(Ds[0][i],Ds[1][i]),5),Ds[2][i]))))
    for m in range(3):
     j,k=[l for l in range(3) if l!=m]
     U=fourth(mul(sq(RR[m]),inv(mul(RR[j],RR[k]))));S=fourth(mul(RR[j],inv(RR[k])))
     ss=sq(S);cY=sc(add(ss,inv(ss)),F(1,2));pp=Z
     for n in range(5):pp=add(pp,P(S,n))
     uu=mul(mul(add(mul(RR[m],dif[m,j]),mul(RR[j],dif[m,k])),inv(mul(RR[j],RR[k]))),inv(mul(add(O,U),add(O,sq(U)))))
     ss0=mul(mul(dif[j,k],inv(RR[k])),inv(mul(add(O,S),add(O,sq(S)))))
     score=sc(sub(mul(mul(sq(uu),inv(U)),cY),mul(mul(sq(ss0),pp),inv(P(S,3)))),F(1,2))
     L=O
     for i in range(3):
      d=4 if i==m else 5
      L=mul(L,mul(rootpower(AA[i],2*d+4),inv(mul(rootpower(mul(Ds[0][i],Ds[1][i]),d),Ds[2][i]))))
     g=add(g,mul(L,score))
     dw.append(mul(fourth(mul(Ds[0][m],Ds[1][m])),inv(sqrt(AA[m]))));sv.append(score)
    wlo=min(w[0] for w in dw);whi=max(w[1] for w in dw)
    m=(wlo,wlo);centered=Z
    for V0,W0 in zip(sv,dw):centered=add(centered,mul(sub(W0,m),V0))
    coeff=[[0,0,8,16,18,10,2],[0,8,44,84,88,46,9],[8,44,130,210,205,104,20],[16,84,210,320,300,148,28],[18,88,205,300,270,129,24],[10,46,104,148,129,60,11],[2,9,20,28,24,11,2]]
    best=None
    from itertools import permutations
    for i,j,k in permutations(range(3)):
     if RR[i][0]>RR[j][1] or RR[j][0]>RR[k][1] or RR[i][0]>RR[k][1]:continue
     A=fourth(mul(RR[j],inv(RR[i]))); B0=fourth(mul(RR[k],inv(RR[j])))
     if A[1]<B or B0[1]<B:continue
     A=(max(B,A[0]),A[1]);B0=(max(B,B0[0]),B0[1])
     xu=mul(dif[j,i],inv(mul(RR[i],mul(add(O,A),add(O,sq(A))))));yu=mul(dif[k,j],inv(mul(RR[j],mul(add(O,B0),add(O,sq(B0))))))
     if xu[1]<0 or yu[1]<0:continue
     xu=(max(0,xu[0]),xu[1]);yu=(max(0,yu[0]),yu[1]);poly=0
     xp=[P(xu,k)[0] for k in range(7)];yp=[P(yu,k)[0] for k in range(7)];vp=[P(v,k)[0] for k in range(11)]
     for p0 in range(7):
      for p1 in range(7):
       if coeff[p0][p1]:poly+=(coeff[p0][p1]*xp[p0]*yp[p1]*vp[p0+p1-2])//(B*B)
     ub=neg(mul((poly,poly),inv(sc(mul(P(A,3),P(B0,3)),4))))[1]
     best=ub if best is None else max(best,ub)
    assert best is not None
    upper0=mul(Lc,add(mul(m,(best,best)),centered))[1]
    g=(g[0],min(g[1],upper0));assert g[0]<=g[1]
    if v[0]>=Q(F(2,5))[1] or whi<=2*wlo:
     ratio=F(1954,1000) if v[0]>=Q(F(2,5))[1] else F(2)
     ratio=min(ratio,F(whi,wlo))
     spread=F(0)
     for i,j in dif:
      spread=max(spread,F(dif[i,j][0],2*RR[i][1]))
     sharper=mul(Lc,sc(m,-(1-ratio/2)*spread**2/2))[1]
     g=(g[0],min(g[1],sharper));assert g[0]<=g[1]
    k=10 if mode=='o' else 5
    pre=1024 if mode=='o' else (8 if mode.startswith('a') else 16)
    out=add(out,sc(mul(mul(mul(mul(mul(g,P(add(O,sq(r)),9)),ynorm),jac),dx),mprimitive(C,za,zb,k)),pre))
 print(mode,ch,ori,sgn,y0,y1,'EX',out,'/',B,[float(F(x,B)) for x in out],flush=True)
 return out
Y=inv(sqrt(Q(3)));ed=sub(sqrt(Q(2)),O)
x=region('o',3,Z,ed,neg(Y),Y,24,32,24,F(0),F(1),1)
assert x==(-1301757839232942027865088,6565855074562367430656)
```
