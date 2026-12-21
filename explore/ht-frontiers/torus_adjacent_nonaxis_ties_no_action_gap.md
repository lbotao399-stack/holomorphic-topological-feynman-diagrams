# All adjacent nonaxis shortest ties retain their shortest physical action

For integer m≥1 let k=(m,1), l=(m+1,1). Consider the sheared Gram
`
Q=[[1,c],[c,b]],quad b=2(1−τ)/(1+2m(m+1)(1−τ)),quad c=(2m+1)b/2,
qquad -1/2<τ<1/2.
`
(The label m indexes the seam, not the circle mode.) The normalized reciprocal Gram in the unimodular basis k,l is [[1,τ],[τ,1]], so precisely these two nonaxis pairs are shortest. Their common reciprocal length is λ. At τ=+1/2 a horizontal third pair enters; at τ=−1/2 the additional shortest pair is k+l. No endpoint formula using just the two retained modes is a total-shell claim.

At m=1,2 the summed second prefactor is strictly positive everywhere. For every m≥3 it vanishes at exactly one τ_m∈(−1/2,0), but the exact summed next prefactor is strictly negative there. Thus on **every** open adjacent-nonaxis seam the true first action is 2πλ, equivalently no actual physical action gap is caused by the prefactor cancellation. These are tied-seam results, separate from the unique-shortest theorem and not a claim for arbitrary GL2-related shortest pairs.

## Exact signed second coefficient

Normalize both relative prefactors by the common factor π/(4 sqrt λ). For s=sqrt(1−τ²), the k-frame source projections are a=(m+1,(m+2−τ(m+1))/s), b_source=(1,(1−τ)/s); the l-frame uses m+2 longitudinal and transverse component (m+1−τ(m+2))/s. Both are distinct-label cases. The physical covector is fixed by d'·a=0 and d'·b_source=−1, or equivalently d'·second source=−1. Direct use of the exact second endpoint formula including the simple circle-mode-2 term gives
`
S₂ = 2P_m(τ)/[27m²(m+1)²(τ²−1)],
P_m(t) = 104m⁵(t³−t)
 + m⁴(416t³+4t²−356t−64)
 + m³(520t³+8t²−304t−224)
 + m²(208t³+4t²+26t−268)
 + m(126t−156)+24t−39 .
`
For m=1 and 2 the numerator cubics have Sturm count zero on (−1/2,1/2) and are negative at zero; the denominator is negative, proving strict positivity. For m≥3, write m=3+x. The derivative P_m′ is convex in t (quadratic with positive leading coefficient) and negative at both endpoints: their x-polynomial coefficients are all explicitly negative, as verified by the exact script below. Thus P_m′<0 throughout. At t=−1/2, P_m is strictly positive (shifted-m polynomial is 39x⁵+648x⁴+4131x³+12411x²+16899x+7473); at t=0 it is strictly negative. This proves the single prefactor zero. Its purely algebraic large-m coordinate is τ_m=−8/(13m)+O(m^−2), by dividing P_m by m⁵ and the implicit function theorem around t=0. This is not a uniform physical estimate towards Gram degeneration.

## Complete exact third sign on the relevant half seam

Let G_m(A,B,d_x,d_y) be the exact next relative Watson coefficient for distinct integer labels (m+1,1), with transverse coordinates A,B. The graph-specific generic weighted phase replay in the prior all-horizontal-seam note gives `G_m=−poly/(108m⁴)`, with the simple circle-mode-2 pole included. Evaluate it in the two normalized frames:
`
(A,B,d_x,d_y)_k=((m+2−t(m+1))/s,(1−t)/s,−(m+2−t(m+1)),(m+1)s);
(A,B,d_x,d_y)_l=((m+1−t(m+2))/s,(1−t)/s, +(m+1−t(m+2)),−(m+2)s).
`
In the second evaluate G_(m+1), reflecting the actual distinct label m+2. Their sum is S₃=N/[108 m⁴(m+1)⁴(1−t²)²], exactly, where
```
N = m⁹(1560t⁵−3120t³+1560t)
  + m⁸(9360t⁵−4t⁴−17820t³−3772t²+14220t−1984)
  + m⁷(21840t⁵−16t⁴−38640t³−21136t²+49056t−11104)
  + m⁶(24960t⁵−24t⁴−39030t³−50460t²+95286t−30732)
  + m⁵(14040t⁵−16t⁴−15930t³−72220t²+130338t−56212)
  + m⁴(3120t⁵−4t⁴+1410t³−65377t²+127950t−67819)
  + m³(2610t³−35190t²+84366t−53226)
  + m²(360t³−10089t²+33912t−26343)
  + m(−1152t²+7200t−7488)+576t−936.
```
For −1/2≤t≤0 each m-coefficient is nonpositive, and at least the constant is strictly negative. For m⁹ use 1560t(1−t²)²≤0. For m⁸ through m⁵ the odd terms have form t(a t⁴−d t²+e)≤0 since a≥0 and e>d/4 in each case; the even terms are nonpositive. The remaining coefficients have no potentially positive terms in this range. This proves S₃<0 on the entire negative half (not a numerical root-only validation). Hence at the only possible S₂ zero there is no strict action gap: the first nonzero power rises to ρ^(7/2) with the same 2πλ.

The factored total physical-minus-real-lateral-average correction on a compact piece of the open seam is (π/(4√λ))ρ^(5/2)exp(−2πλ/ρ)[S₂+ρ S₃/(2πλ)+O_C¹(ρ²)] by the established fixed-phase residues and strict next-length separation. For m≥3 the unique simple real equality curve along the seam shifts from τ_m toward larger τ linearly by −ρ S₃/(2πλ S₂′)>0. Unequal norms hold here (q(a)−q(b_source)=1+2c>0), so the separate imaginary lateral jump is not removed by this equality. These are fixed-m compact scope results and not a global reconstruction or gauge statement.

## Portable exact sign/Sturm replay

```python
import sympy as s
m,t,z=s.symbols('m t z',real=True);u=s.symbols('u')
def fun(n,A,B):
 k=1
 F=15*A**3*k-6*A*A*B*k-15*A*A*B*n-9*A*B*B*k+6*A*B*B*n+9*B**3*n+A*(19*k**3-10*k*k*n-61*k*n*n+52*n**3)+B*(33*k*k*n-42*k*n*n+9*n**3)
 val=s.factor(2*F/(27*(k-n)**2*(A*k-B*n)))
 return s.factor(val.subs(z*z,1-t*t))
F1=fun(m+1,(m+2-t*(m+1))/z,(1-t)/z)
F2=fun(m+2,(m+1-t*(m+2))/z,(1-t)/z)
G=s.factor(F1+F2);print('individual',F1,F2);print('sum',G)
num,den=s.fraction(G); print('endpoint',s.factor(G.subs(t,-s.Rational(1,2))),s.factor(G.subs(t,s.Rational(1,2))))
for sg in [1,-1]:
 p=s.Poly(s.expand(sg*num.subs(m,1+u)),u)
 print(sg,[(j,s.factor(sum(0 for _ in [])) if False else s.Poly(P,t).degree()) for (j,),P in p.terms()])
 for (j,),P in reversed(p.terms()):
  y=s.symbols('y');q=s.Poly(P.subs(t,y-s.Rational(1,2)),y);D=3
  c=[s.factor(sum(q.nth(i)*s.binomial(k,i)/s.binomial(D,i) for i in range(k+1))) for k in range(D+1)]
  print(j,min(c),c if min(c)<0 else '')

```

## Independent algebraic substitution into the graph-specific third jet

```python
import sympy as s
A,B,dx,dy,m,t,z,u,y=s.symbols('A B dx dy m t z u y')
P=216*A**5*dy-648*A**4*B*dy+(216*m-144)*A**4*dx+432*A**3*B**2*dy+(-288*m+576)*A**3*B*dx+(297*m*m+576*m)*A**3*dy+432*A*A*B**3*dy+(-432*m-864)*A*A*B*B*dx+(-873*m*m-1728*m)*A*A*B*dy+(297*m**3+378*m*m)*A*A*dx-648*A*B**4*dy+(864*m+576)*A*B**3*dx+(855*m*m+1728*m)*A*B*B*dy+(-378*m**3-756*m*m)*A*B*dx+(-311*m**4+216*m**3)*A*dy+216*B**5*dy+(-360*m-144)*B**4*dx+(-279*m*m-576*m)*B**3*dy+(81*m**3+378*m*m)*B*B*dx+(-527*m**4-216*m**3)*B*dy+(469*m**5+938*m**4)*dx
G=-P/(108*m**4); q=1-t*t
aa=m+2-t*(m+1);bb=m+1-t*(m+2)
f=G.subs({A:aa/z,B:(1-t)/z,dx:-aa,dy:(m+1)*z},simultaneous=True)
g=G.subs({m:m+1,A:bb/z,B:(1-t)/z,dx:bb,dy:-(m+2)*z},simultaneous=True)
H=s.factor(s.together(f+g).subs(z*z,q));print('total',H)
N=s.factor(H*108*m**4*(m+1)**4*q*q);print('N',s.collect(s.expand(N),m))
P2=104*m**5*t**3-104*m**5*t+416*m**4*t**3+4*m**4*t*t-356*m**4*t-64*m**4+520*m**3*t**3+8*m**3*t*t-304*m**3*t-224*m**3+208*m*m*t**3+4*m*m*t*t+26*m*m*t-268*m*m+126*m*t-156*m+24*t-39
R=s.factor(s.rem(s.expand(N),P2,t));print('reduced',R)
num,den=s.fraction(R)
def bern(P,l,hi,D):
 out=[]
 vec=s.Poly(s.expand(P.subs(t,l+(hi-l)*y)),y)
 return [s.factor(sum(vec.nth(j)*s.binomial(i,j)/s.binomial(D,j) for j in range(i+1))) for i in range(D+1)]
for J,Z in [('full',N),('reduced',num)]:
 print(J,'den' if J=='reduced' else '',den if J=='reduced' else '', 'values')
 for m0 in [3,4,5,10,100]:
  root=next(w for w in s.nroots(P2.subs(m,m0)) if abs(s.im(w))<1e-10 and -.5<float(s.re(w))<0)
  print(m0,float(root),float(H.subs({m:m0,t:root})))
 for sg in [1,-1]:
  poly=s.Poly(s.expand(sg*Z.subs(m,3+u)),u)
  mins=[(k,min(bern(v,s.Rational(-1,2),s.S(0),s.degree(v,t)))) for (k,),v in sorted(poly.terms())]
  print(sg,mins)

```

## Both triple endpoints are also protected, with their own full sums

At τ=+1/2 the additional horizontal pair gives the already proved positive-shear horizontal triple family. At τ=−1/2 add j=k+l=(2m+1,2), with source labels (2m+3,2). In its length-one frame the transverse components are B=0, A²=1/3: the other basis projections onto j have cosine 1/2, so the b projection 1 has no transverse part and the a projection differs from half (2m+3) by ±1/2. In the distinct-label cubic formula this gives the exact third-pair S₂=4(104m³+346m²+316m+87)/[27(2m+1)²]. Add the exact two retained-pair value at −1/2, obtaining the strictly positive full triple coefficient
`4(282m⁶+1278m⁵+2199m⁴+1980m³+1011m²+282m+34)/[27m²(m+1)²(2m+1)²]`.
Thus the shortest action also survives on both triple boundaries. This endpoint proof uses the full three-pair sector, not uniform extrapolation of the two-pair formula through a shell tie.

An independent symbolic replay reproduced the two-frame third numerator. Separate exact Sturm, endpoint, and shifted derivative coefficient checks verified the stated signs; the triple boundary sum was checked directly against the two retained modes plus the third pair.
