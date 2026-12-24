# Every uniquely shortest reciprocal pair keeps its geometric first physical action

This theorem closes the fully distinct-label unique-shortest sector for the fixed-source torus amplitude. The [resonant unique proofs](torus_resonant_unique_dependency_proofs.md) and [vertical proof](torus_vertical_shortest_shells_no_action_gap.md) cover all zero/repeated absolute labels separately. It follows that **every uniquely shortest reciprocal pair** keeps the action 2πλ. A pair with distinct nonzero absolute source labels that is shortest but tied also has at least one individually nonzero relative coefficient S₂ or S₃; this last observation does not protect its signed sum with another pair. This theorem does not close all two-pair ties and does not imply general perturbative reconstruction.

## Exact geometric constraint on a shortest single direction

Orient the primitive reciprocal vector so its nonzero a-label n>0; the b-label is j, with gcd(n,j)=1, n j≠0 and n≠±j. Normalize λ=1. In an orthonormal frame along it, the source components are a=(n,A), b_source=(j,B), and d=(A,−n)/(nB−jA). Choose any unimodular complementary reciprocal vector. Because the two source directions themselves form an integer basis, the transverse component of this complementary vector has absolute value 1/|nB−jA|: take the determinant of the 2-by-2 matrix of the two integer source-projection pairs, whose absolute value is 1. Add an integer multiple of the shortest vector to place the complementary longitudinal coordinate in [−1/2,1/2]. If the shortest member is unique this complementary vector has squared length strictly above 1. Consequently
`T=(nB−jA)²` satisfies 0<T<4/3. When the member is non-uniquely shortest instead, one still has 0<T≤4/3. This necessity applies to the entire Gram chamber, without a compact-shape hypothesis. No claim of sufficiency from T alone is needed.

## Exact reduction at a simultaneous second/third zero

When B≠0 set r=A/B and v=B². The cleared S₂ equation is C(r)v+L(r)=0, where
```
C=3(r−1)(5r+3)(jr−n),
L=(19j³−10j²n−61jn²+52n³)r+33j²n−42jn²+9n³ .
```
For C≠0 substitute v=−L/C into the exact homogeneous S₃ numerator. After multiplying by C² the result factors as
`−288 (j−n)³ (r−1)² (5r+3)(jr−n) H(r)`,
where H is the remaining cubic printed by, or recovered from, the replay. All these elementary factors outside H are nonzero on this branch. Simultaneous vanishing therefore gives H(r)=0 and C(r)T+L(r)(n−jr)²=0. Cancel the factor jr−n before taking the resultant. The resultant is a cubic (a_0+a_1T+a_2T²+a_3T³) with
```
Δ=19j²−46jn−37n²,
A₃=1623j³+5459j²n+5205jn²+5185n³,
A₅=111747j⁵+516441j⁴n+1074558j³n²+1431506j²n³+34799jn⁴−54043n⁵,
a₀=1370928 n⁴(j−n)⁷(j+n)⁴(23j+49n)Δ,
a₁=12168 n²(j−n)⁵(j+n)²Δ A₃,
a₂=27 (j−n)³Δ A₅,
a₃=31104(j−n)²(7j+3n)(10j+29n)Δ.
```
The quadratic Δ is never zero for admissible rational j/n (discriminant 64·77). This elimination is only used in the safe direction: if there were a physical concurrent zero it would force a resultant zero. We independently rule out all such resultant zeros in the admissible T range, so neither complex nor extraneous elimination branches hurt.

## Uniform exact exclusion for all large label pairs

Set R=max(n,|j|), D=|j²−n²|, W=|23j+49n|. Assume W≠0. In (a_i/a_0), bound (|A_3|≤17472R³), (|A_5|≤3223094R⁵) by sums of coefficient magnitudes (the replay uses their literal sums), and (|(7j+3n)(10j+29n)|≤390R²). The resulting absolute ratios satisfy
```
|a₁/a₀|≤(2016/13) R³/(n² D² W),
|a₂/a₀|≤(14503923/228488) R⁵/(n⁴ D⁴ W),
|a₃/a₀|≤(19440/2197) R²/(n⁴ D⁴ W).
```
For the third bound the extra factor |j−n| in the denominator is at least 1. Partition into three elementary ranges:
1. |j|≤3n/2: n≥2R/3, D≥R from distinct integer magnitudes, W≥29R/3.
2. 3n/2<|j|<3n: n≥R/3, D≥5R²/9, W≥1.
3. |j|≥3n: n≥1, D≥8R²/9, W≥20R/3.

In each range all three resulting ratio bounds decrease as R increases. At R=24 and T=4/3 the exact rational upper bounds on `sum i=1..3 |a_i/a₀|T^i` are, in the same order,
`1136280265/13570359296, 4082102288793/9358868480000, 163472064921/2395870330880`,
all strictly less than 1. This excludes every resultant zero for R≥24 on [0,4/3], except W=0. At W=0 primitivity and the orientation n>0 give (n,j)=(23,−49). Removing the inadmissible T=0 factor leaves a quadratic with three strictly negative coefficients, so it also has no positive solution. For R<24, exact rational Sturm counts give zero roots on [0,4/3] for each of the 684 primitive admissible pairs; executable loop below.

## Exceptional or axis divisions

If B=0 then A≠0 and S₂=0 requires (A²=−L'(r)/(15j)). On it the exact third coefficient becomes
`−8(33j³+215j²n−52jn²−676n³)/(135j²(j−n))`.
The coefficient numerator polynomial in n/j has no rational root by exact factor calculation. If B≠0 but C=0, the formal root r=n/j violates physical nondegeneracy; r=−3/5 has L≠0 because it would require Δ=0; r=1 can have L=0 only at the primitive oriented pair (19,−61). Its exact third coefficient is 59/135 for every admissible A=B. These checks cover all divisions in the elimination. Thus a distinct-label shortest vector never has both of its two relative coefficients vanish. With a uniquely shortest shell there is nothing else at this action scale to cancel it, completing the theorem.

## Standalone exact replay

```python
import sympy as s
from math import gcd
n,j,r,v,A,B,dx,dy,m=s.symbols('n j r v A B dx dy m')
P=216*A**5*dy-648*A**4*B*dy+(216*m-144)*A**4*dx+432*A**3*B**2*dy+(-288*m+576)*A**3*B*dx+(297*m*m+576*m)*A**3*dy+432*A*A*B**3*dy+(-432*m-864)*A*A*B*B*dx+(-873*m*m-1728*m)*A*A*B*dy+(297*m**3+378*m*m)*A*A*dx-648*A*B**4*dy+(864*m+576)*A*B**3*dx+(855*m*m+1728*m)*A*B*B*dy+(-378*m**3-756*m*m)*A*B*dx+(-311*m**4+216*m**3)*A*dy+216*B**5*dy+(-360*m-144)*B**4*dx+(-279*m*m-576*m)*B**3*dy+(81*m**3+378*m*m)*B*B*dx+(-527*m**4-216*m**3)*B*dy+(469*m**5+938*m**4)*dx
terms=s.Poly(P,A,B,dx,dy,m).terms()
Eu=sum(c*r**(i+x)*(n-j)**e*j**(5-i-k-e)*v**((i+k-(1-x))//2)*(1 if x else -n) for (i,k,x,_,e),c in terms)
C=15*j*r**3-(6*j+15*n)*r*r+(-9*j+6*n)*r+9*n
L=(19*j**3-10*j*j*n-61*j*n*n+52*n**3)*r+(33*j*j*n-42*j*n*n+9*n**3)
E=s.Poly(Eu,v)
K=s.cancel(sum(E.nth(i)*(-L)**i*C**(2-i) for i in range(3)))

Delta=19*j*j-46*j*n-37*n*n
H=s.cancel(K/(-288*(j-n)**3*(r-1)**2*(5*r+3)*(j*r-n)))
assert s.Poly(H,r).degree()==3
assert s.factor(C-3*(r-1)*(5*r+3)*(j*r-n))==0
assert s.factor(L.subs(r,1)-(j-n)**2*(19*j+61*n))==0
assert s.factor(L.subs(r,-s.Rational(3,5))+s.Rational(3,5)*(j-n)*Delta)==0
assert s.factor((-Eu/(108*(n-j)**4*(n-j*r))).subs({n:19,j:-61,r:1}))==s.Rational(59,135)
T=s.symbols('T')
Q=s.cancel((C*T+L*(n-j*r)**2)/(j*r-n))
Y=s.Poly(s.resultant(H,Q,r),T)
A3=1623*j**3+5459*j*j*n+5205*j*n*n+5185*n**3
A5=111747*j**5+516441*j**4*n+1074558*j**3*n*n+1431506*j*j*n**3+34799*j*n**4-54043*n**5
a0=1370928*n**4*(j-n)**7*(j+n)**4*(23*j+49*n)*Delta
a1=12168*n*n*(j-n)**5*(j+n)**2*Delta*A3
a2=27*(j-n)**3*Delta*A5
a3=31104*(j-n)**2*(7*j+3*n)*(10*j+29*n)*Delta
assert all(s.factor(Y.nth(i)-a)==0 for i,a in enumerate([a0,a1,a2,a3]))
S3b=s.cancel(-sum(c*A**i*(n-j)**e*j**(5-i-k-e)*(-1/j if x else n/(j*A)) for (i,k,x,_,e),c in terms if k==0)/(108*(n-j)**4))
aSquare=-s.diff(L,r)/(15*j)
S3root=s.factor(S3b.subs(A**4,aSquare**2).subs(A**2,aSquare))
assert s.cancel(S3root+8*(33*j**3+215*j*j*n-52*j*n*n-676*n**3)/(135*j*j*(j-n)))==0
assert not s.Poly(33+215*r-52*r*r-676*r**3,r).ground_roots()
C3=1623+5459+5205+5185
C5=111747+516441+1074558+1431506+34799+54043
K1=s.Rational(12168,1370928)*C3
K2=s.Rational(27,1370928)*C5
K3=s.Rational(31104,1370928)*390
R=s.Integer(24); bound=[]
for n2,D,W in [((s.Rational(2,3)*R)**2,R,s.Rational(29,3)*R),(R**2/9,5*R**2/9,s.S.One),(s.S.One,8*R**2/9,20*R/3)]:
 compare=[K1*R**3/(n2*D**2*W),K2*R**5/(n2**2*D**4*W),K3*R**2/(n2**2*D**4*W)]
 bound.append(sum(a*s.Rational(4,3)**i for i,a in enumerate(compare,1)))
assert bound==[s.Rational(1136280265,13570359296),s.Rational(4082102288793,9358868480000),s.Rational(163472064921,2395870330880)]
assert max(bound)<1
Z=s.cancel(sum(a*T**i for i,a in enumerate([a0,a1,a2,a3]))/(3*(j-n)**2*Delta))
pairs=0
for a in range(1,24):
 for b in range(-23,24):
  if b==0 or abs(b)==a or gcd(a,b)!=1:continue
  pairs+=1
  assert s.Poly(Z.subs({n:a,j:b}),T).count_roots(0,s.Rational(4,3))==0
assert pairs==684
wzero=s.Poly(s.cancel(Z.subs({n:23,j:-49})/T),T)
assert wzero.all_coeffs()==[-502827264,-7145080933957632,-20943137881364748042240]
print('unique shortest: exact polynomial elimination and all label branches passed')
```

## Quantitative strengthening: resultant exclusion already holds through T=3

The same three estimates at T=3, R=24 give the exact fractions
`328118989725/1737005989888, 1175715951318189/1197935165440000, 47150446843053/306671402352640`, all below 1. The same 684 rational Sturm checks also give zero roots through T=3, confirmed independently. The C=0, B=0 and W=0 exclusions do not change. Thus every physically admissible simultaneous single-mode coefficient zero, if any exists at larger transverse determinant, must lie at T>3, distinctly outside the shortest chamber. In direct geometric terms the Gauss-reduced complement would then have squared length at most 1/4+1/T<7/12, far shorter than the normalized tested mode. This margin is single-mode only and does not bound signed tied sums.

To replay the strengthened threshold in the above code, replace both bound and Sturm endpoints 4/3 by 3 and the listed rational bound vector by the three fractions in this appendix.

Independent exact replay verified the elimination identity, axis cases, large-label dominance and 684 rational Sturm checks. No conclusion for signed two-pair sums follows.
