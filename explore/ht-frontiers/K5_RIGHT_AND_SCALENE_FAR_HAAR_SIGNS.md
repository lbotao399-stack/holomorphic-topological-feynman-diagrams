# Strictly negative K5 mode-one Haar mass beyond equilateral shapes

These results concern the same signed mode-one fixed-shape full radial Haar observable as the [equilateral atlas](K5_EQUILATERAL_ALL_RADII_HAAR_SIGN.md). They do not assert a pointwise sign or a sign for an unrestricted K5 amplitude.

- Right-isosceles templates are strictly negative for 0 < r ≤ 0.57. The low interval is analytic and the 27 closed intermediate slabs were independently replayed exactly.
- At the right-isosceles shape with leg length log 3, an independently certified signed-to-absolute row margin implies strict negativity in a genuine scalene neighborhood, with intrinsic side half-width 1/21000.
- At fixed nondegenerate opening, the two outer points can approach distinct ideal directions at arbitrarily different rates; the far asymptotic is strictly negative. No claim fills the intervening general compact geometries.

## Right-source family and fixed-point certificate

Observable as in previous certificates: signed normalized mode-one full radial Haar over placements, original positive markers beta retained, and only the fixed positive phase removed when saying “prephase.” No whole graph claim.

## Compact reduction for reflection-symmetric two-leg triangles

Take a=(0,r e^(iγ),r e^(−iγ)) and true opening 2γ∈(0,π). In ideal-angle coordinates of the equilateral bandlimit note, the shared measure is sin³α sin²b sin²(α−b)/(2^8π), with 0<b<α<π and source orientation averaged. Here b is the angle variable, not the physical beta marker. This geometry is valid before assuming equilateral. Reflection symmetry of the source (conjugate pair exchanges labels) allows extending (α,b) to half the square by (α,b,θ)→(π−α,π−b,−θ after a frame rotation). Thus the squared-sine b kernel selects only harmonics n=0,±1,±2 of the positive P5 product Q5(ψ)=|∏(1−a_j e^(iψ))|^-2.

Write c_0=1/2,c_±1=−1/4, choose axial anchor phases ±α after common rotation, source angle θ. The exact retained P5 factor is
    K(α,θ)=Σ_{s,t=-1}^1 c_s c_t F_{s−t} cos((s−t)θ+(s+t)α)
           =F0(2+cos2α)/8 − F1 cosθ cosα/2 + F2 cos2θ/8.
For conjugate a_± the Fourier coefficients F_n are real, symmetric. Positive integral definition is K=(1/π)∫_0^π sin²b sin²(α−b) Q5(θ+α−2b) db. They are explicitly F_n=Σ_{j,k=±} C_j bar C_k a_j^n/(1−a_j bar a_k), n≥0, C_j=a_j/(a_j−a_other), by power series on unit circle. For γ=π/4 these simplify to
    F0 = 1/(1−r²) + r²/(1+r⁴),
    F1 = (r/√2)[1/(1−r²)+(1+r²)/(1+r⁴)],
    F2 = r²/(1+r⁴).
At r=1/2 these are 80/51,32√2/51,4/17.

Write P columns' post-covariance axial denominators D_{i,±}=1−2 Re(a_i e^(i(θ±α)))+|a_i|². Retain original A−E row exponents and signs, with effective marked coefficient B_i=β(D_i)/(√(1−|a_i|²)), D_i true opposite side. The mark-dependent defect is because of d_i=1 vs unmarked 5/4. Factoring common (1−r²)^7, the exact prephase full Haar is
    (1−r²)^7/512 ∫_0^π sin³α < K(α,θ) · Σ_rows B_mark c_row ∏ D_{i,+}^(−p_i,+)D_{i,−}^(−p_i,−) >θ dα.
Thus this case does NOT discard actual unequal positive beta weights. For exact boxes on right triangle use θ conjugation and axial swap to choose θ∈[0,π], and α→π−α with θ+π to choose x=cos α∈[0,1]. Split θ near 0 or π into t∈[0,1] with cos sign ±, sin positive. Result after stripping positive (1−r²)^7/(128π) is sum of two directed x,t rectangles, weight (1−x²)/(1+t²) times K and signed axial rows. In absolute replay the same prefactors and K remain and only row signs become positive. Exact half-side weights via β(D)=e^(D/2)J_1(e^(−2D))/π and Catalan expansion (positive subtracted tail enclosed).

## Right-isosceles rigorous results

γ=π/4, r=1/2 is itself outside the tiny equilateral symmetry tube: legs ln3 and hypotenuse arcosh(25/9)>1.67. Author exact 56×56 intervals on each hemisphere:
    sign upper = −1228015023687751986561347572/2^96;
    absolute original row integral upper = 57419917473705419967465670297/2^96.
These are in stripped positive-prefactor normalization above. Their ratio gamma=111637729426159271505577052/5219992497609583633405970027>1/49. Independent hyperbolic movements ≤1/700 change each positive row relatively ≤e^(14/700)−1≤1/49, hence this genuine scalene source neighborhood is strictly negative too. Intrinsic side perturb ≤1/21000: canonicalize apex to origin and realize two leg changes radially and angle via cosine law. Under straight edge interpolation side speeds ≤η, legs sinh∈(1,2), cosh<2 and hyp sinh<3, giving numerator derivative≤11η and denominator≥1, derivative≤8η; the numerator starts zero and the apex angle derivative<14η. Along either leg path radial plus angular displacement ≤η+2·14η=29η. Valid strict triangle inequalities remain; side triple realizes desired geometry by cosine law.

For whole right family with 0<r≤.30 the earlier exact weight-ratio criterion applies. Write x=cosh R=(1+r²)/(1−r²)≤109/91, R=2atanh r true leg. Hypotenuse D satisfies cosh D=x²<29/20 hence e^D<5/2, and sinh D/sinh R=√(x²+1)<8/5. Therefore e^D sinh D/sinh R<4. Exact 27 adjacent whole-radius slabs in [.30,.57] also pass via 40×44 directed rectangles twice, no sign claim from later undecided coarse estimates. Hence right family negative throughout (0,.57], together with far regime below, but no bridge for all middle radii yet. Replay notes: `right_point.py` below and `right_family.py` below.

## Analytic far isosceles opening family

Fix any opening 2γ∈(0,π) and δ=1−r↓0. Apex remains at 0, base vertices approach two distinct ideal angles ±γ. True legs R satisfy e^R∼2/δ; true base D satisfies cosh D=1+2 sin²γ sinh²R, e^D∼4 sin²γ/δ². Therefore B_apex=β(D)∼sin γ/(8δ), and each other B_i=β(R)/√(1−r²)=O(δ^-1); J_1(0)=π/16. Common prefactor (1−r²)^7/512∼δ⁷/4.

Exterior angular hot zeros from D_{i,±}=δ²+2r(1−cos relative angle) for the two nonzero sites. Distinct double alignment only at (α,θ)=(γ,0),(π−γ,π) modulo orientations, interchanging the aligned labels. Same-site double-zero endpoints at α=0,π have hot degree≤5/2 and are lower order. In a distinct double neighborhood local hot angles u=Δθ+Δα, w=Δθ−Δα after choosing signs, abs Jac=1/2. At exact corner, the two P5 denominator phases have their simple zeros precisely at b=0,α modulo π. Thus as r→1 the positive b-integrand defining K approaches (sin² b sin²(α−b))/(16 sin² b sin²(α−b))=1/16 a.e.; dominated by 1/(16 r²) at exact corner. Near corner K=O(1+(u²+w²)/δ). To see this, split b circle into fixed disjoint neighborhoods of its two moving zeros and complement; the other P5 denominator stays bounded away from zero. Each corresponding numerator sine-squared is bounded by constant times [sine-squared at moved zero + (u²+w²)] since angle shifts ≤C(|u|+|w|). Integrals of sine-squared over its Poisson denominator are uniformly bounded, and of reciprocal denominator are O(δ^-1). Away both b zeros continuous bounded limit. Moreover for u=δ x,w=δ y with fixed x,y, K→1/16: the contribution near each moving root of angular width η is O(η+(u²+w²)/δ), then let δ→0 followed by η→0. Uniform γ constants on any compact subset (0,π/2) follow from fixed positive lower separation.

At each distinct event keep the unique apex E row with hot powers2+2. Other nonhot base denominators tend to 4 sin²γ with powers1/2+1/2 total, apex denominators exactly1. The hot rescaling yields ∫(1+x²)^−2 dx=π/2 twice, and K bounded by C(1+x²+y²) after rescaling, integrable against product hot powers2. θ norm 1/(2π), Jac1/2, sine α cubed sin³γ, K limit1/16, original E coefficient −1/2. Thus each event angular asymptotic, excluding B_apex, is −π sinγ δ^-6/2048, and both give −π sinγ δ^-6/1024.

All positive A hot totals ≤7/2 and other E at most that. For a single local hot power p, I_p=∫D^-p has O(δ^(1−2p)) if p>.5 and O(log(1/δ)) if p=.5; J_p=∫u²D^-p is O(δ^-1) for p=2, O(log) for 1.5, O(1) for p≤1. In distinct corner, K bound gives O(I_p I_q+δ^-1(J_p I_q+I_p J_q)); inspecting half-integer p,q≤2, p+q≤7/2 yields O(δ^-5(1+log²)). Multiplying by B=O(δ^-1) and common δ⁷ makes these positive/subleading terms O(δ(1+log²)). Same-label double corners total p+q≤5/2; with crude K=O(δ^-1), angular O(δ^-4(1+log²)), negligible. Single strips at most O(δ^-4) with K, also negligible. This proves prephase limit exactly
    −π sin²γ /32768.
Restoring e^(−2D−4R)∼δ⁸/(256 sin⁴γ) yields physical mass ∼−π δ⁸/(8388608 sin²γ). For right γ=π/4 these are −π/65536 and −π δ⁸/4194304. Far positivity is not inferred from placements.

In fact A/E=O(δ(1+log²δ)) with signed bins positive A and E magnitudes. For ANY fixed ε>0, every sufficiently-far such template's actual source moves within labelwise true distance ε remain strictly negative because A'/E'≤e^(28ε)A/E. This works even for ε=c log(1/δ), every fixed c<1/28, eventually (uniform in compact γ interval). Marker log derivative bound ≤2 and Poisson log Lipschitz hold along the actual physical path; integrability after perturbation follows from finite multiplicative row comparison at each fixed r. This is a large genuinely non-equilateral asymptotic region. No quantified r threshold or classification of all intermediate right shapes asserted here.


## Scalene far family: independently divergent rays

Shape a=(0,r_1 e^(iγ),r_2 e^(−iγ)) with fixed 0<γ<π/2, r_i→1 independently, δ_i=1−r_i. Constants uniform for γ in compact subintervals. No bounded aspect ratio δ1/δ2 needed. The observable is original mode-one full radial Haar with actual opposite-side beta, before stated phase unless specified. This is a genuinely non-equilateral/scalene family.

## Exact compact reduction for nonsymmetric sources

The projection of Haar to ideal-angle triangle has measure sin³α sin²b sin²(α−b)/(2^8π) dα db under the same coincidence-normalized factors. Under simultaneous conjugation of source points and inner angular multiplication, take z→−bar z in original KAK orientation to exchange axial anchors and leave P5 fixed; tilt-negation leaves signed rows, weights, and phase invariant. Therefore Haar mass of conjugate source equals original. In ideal-angle coordinates conjugating source at the same time as (α,b,θ)→(π−α,π−b,−θ) keeps every normalized denominator and marker coefficient exactly equal (all local anchor phases conjugate). Thus complementary ideal half-square integral of a equals original triangle integral of bar a = same mass. Half-square reduction is exact also without reflection-symmetric source.

With axial directions ±α, axial factors D_{j,±}=δ_j²+2r_j(1−cos(θ+φ_j±α)) for outer labels j=1,2 and equal 1 at origin apex. Here φ1=γ, φ2=−γ; common prephase prefactor is [(1−r_1²)(1−r_2²)]^(7/2)/512. Exact signed mark coefficient B_i=β(opposite side)/√(1−|a_i|²). The P5 factor is positive
    K=(1/π)∫_0^π sin²b sin²(α−b)/[D_1(θ+α+φ1−2b) D_2(θ+α+φ2−2b)] db,
with D_j(s)=δ_j²+4r_j sin²(s/2). Closed Fourier integration is optional here.

## Separate pole bounds in the P5 factor

For each j the b pole is b_j=(θ+α+φ_j)/2 modπ, and their separation modπ is γ fixed away from 0 and π. Split two disjoint small neighborhoods and complement, so in each neighborhood the other D is uniformly bounded below. Write s_j^±=sin²((θ+φ_j±α)/2). At b_j the two weighted sine-squares take values s_j^+,s_j^−, respectively. Product ≤ each factor and by sin triangle inequality is bounded by 2 sin²(b−b_j)+2 min(s_j^+,s_j^-). Thus
    K ≤ C[1 + min(s_1^+,s_1^-)/δ_1 + min(s_2^+,s_2^-)/δ_2].
Constants depend only on γ compact range. At simultaneous distinct axial alignments (γ,0) and (π−γ,π), the two P5 zeros lie exactly at the two numerator zeros b=0,α moduloπ and K→1/16. More generally within independent rescaling u_1=δ_1 x_1,u_2=δ_2 x_2 of the hot axial angles, K→1/16 pointwise: outside fixed small root neighborhoods apply ordinary convergence to constant 1/16 integrand; each small neighborhood of size η contributes ≤C(η+u_j²/δ_j), and then let η→0. DCT near the two-dimensional hot corner uses K≤C(1+δ_1 x_1²+δ_2 x_2²), integrable after multiplication by hot powers2.

## Leading term and absolute positive suppression with no aspect ratio bound

At each distinct double alignment the unique apex E row with coefficient −1/2 has hot powers2 at both sites, and its two nonhot outer axial factors tend to D=4sin²γ with powers 1/2 each. Apex factors are 1. Sine weight sin³α→sin³γ. Jacobian from independent hot angles is 1/2, θ norm 1/(2π), ∫(1+x²)^−2 dx=π/2. Thus each event's raw angular leading mass, excluding B_apex, is −π sinγ/2048 ·(δ_1δ_2)^−3; both events give −π sinγ/1024. At first event α=γ,θ=0; second α=π−γ,θ=π.

The true legs R_j satisfy e^(R_j)∼2/δ_j and hypotenuse D satisfies e^D∼4 sin²γ/(δ_1δ_2) (hyperbolic cosine law), hence B_apex∼sinγ/[8√(δ_1δ_2)]. The two other effective B_j are O((δ_1δ_2)^−1/2) as β(other leg)/√(1−r_j²). Common prefactor ∼(δ_1δ_2)^(7/2)/4. These constants cancel the individual scales independently. All positive A terms and other E terms are subleading:

- At a distinct double corner, other rows have at least one hot exponent<2, and each hot exponent belongs {1/2,1,3/2,2}. Relative to δ_j^-3, ordinary ∫D^-p is O(1) for p=2 and O(δ_j) for p<2 (log for p=1/2 easily absorbed). Kernel extra u_j²/δ_j has relative integrated O(δ_j) on that variable even for p=2, by ∫u²D^-2=O(δ_j^-1). Thus the preceding K bound gives positive A suppression O(max δ_j); DCT for the one leading negative row as above.
- In a single-hot chart, say site j, the K bound is C(1+u_j²/δ_j+δ_k^-1). Integrated row absolute ≤O(δ_j^-3(1+δ_k^-1)); relative to leading (δ_1δ_2)^-3 this tends0 as O(δ_k²), independently of δ_j. Outside all axial hot angles, K O(1+δ_1^-1+δ_2^-1) likewise negligible.
- Same-site double corners occur only α near 0 orπ and yield sin³α≤C(|u|³+|w|³) in its two hot angles. The cold site reciprocal scale in K is δ_k^-1, but the j pole term carries min(u²,w²)/δ_j. Hot total≤5/2. With the sine factor extract O(δ_j^-3) for ordinary part: worst pair (2,.5) has log in I_.5 but multiplying the .5 variable by |w|³ makes its integral bounded; multiplying the p2 variable by |u|³ gives at most log and paired total log², also <δ_j^-3. For j pole term choose min≤u² on the p2 variable; multiplied by |w|³ gives O(δ_j^-2), or by |u|³ gives O(δ_j^-1 log); pairs (1.5,1) are simpler using ∫u²D^-1.5=O(log). Thus absolute bound O(δ_j^-3(1+δ_k^-1)), with NO log factor multiplying δ_k² after normalizing, even extremely disparate δ_j/δ_k.

Therefore actual prephase full mass tends −π sin²γ/32768; restored physical phase e^(−2(D+R1+R2))∼(δ_1δ_2)^4/(256 sin⁴γ) yields physical
    M ∼ −π (δ_1δ_2)^4/(8388608 sin²γ).
Also positive A aggregate / negative E magnitude = O(max δ_j), with constants uniform in γ compact range. Any actual labelled independent true hyperbolic source moves by ≤c log(1/max δ_j) with fixed c<1/28 eventually preserve strict negative full sign by row ratio distortion e^(28ε). Fixed c is optional; every finite radius ε eventually works. This is a strong open non-equilateral family; no claim along paths with vanishing opening γ or in arbitrary compact intermediate geometries.


## Replays

The two programs use only the Python standard library. Extract each block with its terminal newline. Both were independently executed from the pinned inputs and returned exit code zero.

### `right_family.py`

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
from math import comb
def cat(j):return F(comb(2*j,j),j+1)
def beta(C):
 z=sub(Q(C),sqrt(Q(C*C-1))); m=sq(z);out=Q(F(1,16));cc=F(1,2);L=24
 for j in range(1,L+1):
  out=sub(out,sc(P(m,j),cc*cat(j+1)/4**(j+2)))
  cc*=F(2*j-1,2*j+2)
 tail=sc(P(m,L+1),cat(L+2)/4**(L+3));out=(out[0]-tail[1],out[1])
 return mul(out,inv(sqrt(z)))
c45=sqrt(Q(F(1,2)));DIR=[(O,Z),(c45,c45),(c45,neg(c45))]
def region(hem,nx,nt,lo,hi):
 r=I(lo,hi);r2=sq(r);d=sub(O,r2);q=add(O,sq(r2));f0=add(inv(d),mul(r2,inv(q)));f1=mul(mul(r,c45),add(inv(d),mul(add(O,r2),inv(q))));f2=mul(r2,inv(q))
 L=(1+lo*lo)/(1-lo*lo);H=(1+hi*hi)/(1-hi*hi)
 bl=(beta(L)[0],beta(H)[1]);bh=(beta(L*L)[0],beta(H*H)[1]);bp=mul(bl,inv(sqrt(d)));nF=[bh,bp,bp];R0=[Z,r,r]
 dlo=Q((1-hi)**2)[0];dhi=Q((1+hi)**2)[1]
 total=Z
 coeff=[[0,0,8,16,18,10,2],[0,8,44,84,88,46,9],[8,44,130,210,205,104,20],[16,84,210,320,300,148,28],[18,88,205,300,270,129,24],[10,46,104,148,129,60,11],[2,9,20,28,24,11,2]]
 for k in range(nt):
  t=I(F(k,nt),F(k+1,nt));E=inv(add(O,sq(t)));T=sc(mul(sub(O,sq(t)),E),hem),sc(mul(t,E),2)
  cs,ss=zip(*(cmul(T,z) for z in DIR))
  for j in range(nx):
   x=I(F(j,nx),F(j+1,nx));s0=sqrt(sub(O,sq(x)))
   X=[];Y=[]
   for R,c,s in zip(R0,cs,ss):
    D=sub(add(O,sq(R)),sc(mul(R,sub(mul(x,c),mul(s0,s))),2))
    H=sub(add(O,sq(R)),sc(mul(R,add(mul(x,c),mul(s0,s))),2))
    X.append((max(dlo,D[0]),min(dhi,D[1])));Y.append((max(dlo,H[0]),min(dhi,H[1])))
   R=[mul(X[i],inv(Y[i])) for i in range(3)];W=[mul(nF[i],fourth(mul(X[i],Y[i]))) for i in range(3)]
   common=O
   for i in range(3):common=mul(common,inv(mul(mul(X[i],Y[i]),fourth(mul(X[i],Y[i])))))
   S=[]; G=Z
   for m in range(3):
    j0,k0=[i for i in range(3) if i!=m]
    U=fourth(mul(sq(R[m]),inv(mul(R[j0],R[k0]))));V=fourth(mul(R[j0],inv(R[k0])))
    cY=sc(add(sq(V),inv(sq(V))),F(1,2));p0=Z
    for l in range(5):p0=add(p0,P(V,l))
    g=sc(sub(mul(mul(sq(sub(U,O)),inv(U)),cY),mul(mul(sq(sub(V,O)),p0),inv(P(V,3)))),F(1,2))
    S.append(g);G=add(G,mul(W[m],g))
   wlo=min(w[0] for w in W);whi=max(w[1] for w in W);cent=Z
   for w,z in zip(W,S):cent=add(cent,mul(sub(w,(wlo,wlo)),z))
   best=None
   for i,j1,k1 in __import__('itertools').permutations(range(3)):
    if R[i][0]>R[j1][1] or R[j1][0]>R[k1][1] or R[i][0]>R[k1][1]:continue
    U=fourth(mul(R[j1],inv(R[i])));V=fourth(mul(R[k1],inv(R[j1])))
    if U[1]<B or V[1]<B:continue
    U=(max(B,U[0]),U[1]);V=(max(B,V[0]),V[1])
    xx=sub(U,O);yy=sub(V,O);xp=[P(xx,i)[0] for i in range(7)];yp=[P(yy,i)[0] for i in range(7)]
    poly=sum(coeff[ii][jj]*xp[ii]*yp[jj]//B for ii,jj in product(range(7),repeat=2))
    ub=neg(mul((poly,poly),inv(sc(mul(P(U,3),P(V,3)),4))))[1]
    best=ub if best is None else max(best,ub)
   assert best is not None
   G=(G[0],min(G[1],add(mul((wlo,wlo),(best,best)),cent)[1]))
   ratio=F(whi,wlo)
   if ratio<=2:
    rl=F(max(q[0] for q in R),min(q[1] for q in R));zlo=max(F(0),(rl-1)/(rl+1));spread=sum(zlo**(2*z+1)/(2*z+1) for z in range(6))
    Neg=(spread+spread**3/6)*(spread/2+(spread/2)**3/6)
    G=(G[0],min(G[1],sc((wlo,wlo),-(1-ratio/2)*Neg)[1]))
   assert G[0]<=G[1]
   K=add(sub(sc(mul(f0,add(O,sc(sq(x),2))),F(1,8)),sc(mul(f1,mul(T[0],x)),F(1,2))),sc(mul(f2,sub(sc(sq(T[0]),2),O)),F(1,8)))
   K=(max(K[0],Q(F(1,8)/(1+hi)**4)[0]),K[1]);assert K[0]<=K[1]
   g=mul(mul(mul(mul(common,G),E),sub(O,sq(x))),K)
   total=add(total,sc(g,F(1,nx*nt)))
 print('RIGHT',lo,hi,hem,total,B,[float(F(z,B)) for z in total])
 return total
for j in range(30,57):
 lo,hi=F(j,100),F(j+1,100)
 z=[region(k,40,44,lo,hi) for k in (1,-1)]
 assert sum(q[1] for q in z)<0
print('RIGHT FAMILY ALL 27 PASS')
```

### `right_point.py`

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
from math import comb
def cat(j):return F(comb(2*j,j),j+1)
def beta(C):
 z=sub(Q(C),sqrt(Q(C*C-1))); m=sq(z);out=Q(F(1,16));cc=F(1,2);L=24
 for j in range(1,L+1):
  out=sub(out,sc(P(m,j),cc*cat(j+1)/4**(j+2)))
  cc*=F(2*j-1,2*j+2)
 tail=sc(P(m,L+1),cat(L+2)/4**(L+3));out=(out[0]-tail[1],out[1])
 return mul(out,inv(sqrt(z)))
R0=[Q(0),Q(F(1,2)),Q(F(1,2))]
nF=[beta(F(25,9)),mul(beta(F(5,3)),inv(sqrt(Q(F(3,4))))),mul(beta(F(5,3)),inv(sqrt(Q(F(3,4)))))]
c45=sqrt(Q(F(1,2)));DIR=[(O,Z),(c45,c45),(c45,neg(c45))]
F0=Q(F(80,51));F1=sc(sqrt(Q(2)),F(32,51));F2=Q(F(4,17))
def region(hem,nx,nt):
 total=Z;mass=Z
 coeff=[[0,0,8,16,18,10,2],[0,8,44,84,88,46,9],[8,44,130,210,205,104,20],[16,84,210,320,300,148,28],[18,88,205,300,270,129,24],[10,46,104,148,129,60,11],[2,9,20,28,24,11,2]]
 for k in range(nt):
  t=I(F(k,nt),F(k+1,nt));E=inv(add(O,sq(t)));T=sc(mul(sub(O,sq(t)),E),hem),sc(mul(t,E),2)
  cs,ss=zip(*(cmul(T,z) for z in DIR))
  for j in range(nx):
   x=I(F(j,nx),F(j+1,nx));s0=sqrt(sub(O,sq(x)))
   X=[];Y=[]
   for R,c,s in zip(R0,cs,ss):
    D=sub(add(O,sq(R)),sc(mul(R,sub(mul(x,c),mul(s0,s))),2))
    H=sub(add(O,sq(R)),sc(mul(R,add(mul(x,c),mul(s0,s))),2))
    X.append((max(Q(F(1,4))[0],D[0]),min(Q(F(9,4))[1],D[1])));Y.append((max(Q(F(1,4))[0],H[0]),min(Q(F(9,4))[1],H[1])))
   R=[mul(X[i],inv(Y[i])) for i in range(3)];W=[mul(nF[i],fourth(mul(X[i],Y[i]))) for i in range(3)]
   common=O
   for i in range(3):common=mul(common,inv(mul(mul(X[i],Y[i]),fourth(mul(X[i],Y[i])))))
   S=[]; G=Z;ab=Z
   for m in range(3):
    j0,k0=[i for i in range(3) if i!=m]
    U=fourth(mul(sq(R[m]),inv(mul(R[j0],R[k0]))));V=fourth(mul(R[j0],inv(R[k0])))
    cY=sc(add(sq(V),inv(sq(V))),F(1,2));p0=Z
    for l in range(5):p0=add(p0,P(V,l))
    g=sc(sub(mul(mul(sq(sub(U,O)),inv(U)),cY),mul(mul(sq(sub(V,O)),p0),inv(P(V,3)))),F(1,2))
    S.append(g);G=add(G,mul(W[m],g))
    ab=add(ab,mul(W[m],sc(add(mul(add(U,inv(U)),cY),add(P(V,3),inv(P(V,3)))),F(1,2))))
   wlo=min(w[0] for w in W);whi=max(w[1] for w in W);cent=Z
   for w,z in zip(W,S):cent=add(cent,mul(sub(w,(wlo,wlo)),z))
   best=None
   for i,j1,k1 in __import__('itertools').permutations(range(3)):
    if R[i][0]>R[j1][1] or R[j1][0]>R[k1][1] or R[i][0]>R[k1][1]:continue
    U=fourth(mul(R[j1],inv(R[i])));V=fourth(mul(R[k1],inv(R[j1])))
    if U[1]<B or V[1]<B:continue
    U=(max(B,U[0]),U[1]);V=(max(B,V[0]),V[1])
    xx=sub(U,O);yy=sub(V,O);xp=[P(xx,i)[0] for i in range(7)];yp=[P(yy,i)[0] for i in range(7)]
    poly=sum(coeff[ii][jj]*xp[ii]*yp[jj]//B for ii,jj in product(range(7),repeat=2))
    ub=neg(mul((poly,poly),inv(sc(mul(P(U,3),P(V,3)),4))))[1]
    best=ub if best is None else max(best,ub)
   assert best is not None
   G=(G[0],min(G[1],add(mul((wlo,wlo),(best,best)),cent)[1]))
   ratio=F(whi,wlo)
   if ratio<=2:
    rl=F(max(q[0] for q in R),min(q[1] for q in R));zlo=max(F(0),(rl-1)/(rl+1));spread=sum(zlo**(2*z+1)/(2*z+1) for z in range(6))
    Neg=(spread+spread**3/6)*(spread/2+(spread/2)**3/6)
    G=(G[0],min(G[1],sc((wlo,wlo),-(1-ratio/2)*Neg)[1]))
   assert G[0]<=G[1]
   K=add(sub(sc(mul(F0,add(O,sc(sq(x),2))),F(1,8)),sc(mul(F1,mul(T[0],x)),F(1,2))),sc(mul(F2,sub(sc(sq(T[0]),2),O)),F(1,8)))
   K=(max(K[0],Q(F(2,81))[0]),K[1]);assert K[0]<=K[1]
   g=mul(mul(mul(mul(common,G),E),sub(O,sq(x))),K)
   total=add(total,sc(g,F(1,nx*nt)))
   mass=add(mass,sc(mul(mul(mul(mul(common,ab),E),sub(O,sq(x))),K),F(1,nx*nt)))
 print('RIGHT',hem,total,B,[float(F(z,B)) for z in total])
 print('RIGHT L1',hem,total[1],mass[1],flush=True);return total,mass
allq=[region(hem,56,56) for hem in (1,-1)]
u=sum(t[0][1] for t in allq);h=sum(t[1][1] for t in allq)
assert (u,h)==(-1228015023687751986561347572,57419917473705419967465670297)
assert F(-u,h)>F(1,49)
print('RIGHT L1 EXACT PASS',u,h)
```
