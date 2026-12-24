# Positive shear: two horizontal components and two nonaxial median crossings

Let Q(c,b)=[[1,c],[c,b]]. Consider positive shears 0<c<1/2. The formal zero of the corrected horizontal second coefficient admits the rational parametrization
`
c=c(x)=x(61x+52)/[24x²+76x+52],   b=b(x)=x c(x),
0<x<xmax=(3 sqrt(3)−1)/7.
`
The parameter is x=b/c, not a Fourier coordinate. c(x) is strictly increasing: its derivative is (847x²+1586x+676)/[4(x+1)²(6x+13)²]>0. These Grams are strictly SPD, since 1−c/x=3x(8x+5)/[4(x+1)(6x+13)]>0. Along this path the horizontal pair is uniquely shortest on **two disjoint intervals**, and there is one genuine nonaxial real-median crossing in each intervening/outer non-horizontal interval. All stated signs concern the actual directed amplitude minus its stipulated real lateral average. No claim of gauge equivalence or anomaly is involved.

## Sharp horizontal obstruction on the leading-zero path

Let x31<x32 be the two positive roots of P3(x)=244x³+37x²−118x+26 and let x21 be the smaller positive root of P2(x)=183x³−64x²−132x+52. They are respectively in rational brackets (.321,.322), (.386,.387), (.407,.408). The unique shortest reciprocal pair along the path is
`
(1,0)   on (0,x31) and (x32,x21),
(3,1)   on (x31,x32),
(2,1)   on (x21,xmax).
`
Pairs mean both orientations ±. At the three endpoints the indicated adjacent types tie.

Proof: for reciprocal coordinates (u,v), the norm numerator is bu²+v²−2cuv. Minimize at v=1 by u=m, the nearest integer to 1/x=c/b, and call this numerator q2. In the unimodular basis (1,0),(m,1), the cross magnitude is ≤b/2. Thus when q2>b, every v≠0 is strictly longer than horizontal (for |v|≥2 complete the square). When q2<b and 3q2>b, every |v|≥2 is longer than (m,1), since its numerator is at least 4(q2−b/4)>q2. On this path q2/b≥(1−c²/b)/b=3(8x+5)/[x(61x+52)]>1/3 for x<xmax<.6. The stronger continuous bound q2>b holds for x<(sqrt(1111)−14)/61∈(.316,.318), by the positive numerator x(15−28x−61x²) of 1−c/x−cx. Between this bound and x=.4 the nearest integer is 3, and from .4 to xmax it is 2 (at .4 either). Then q2−b is respectively P3/[2(x+1)(6x+13)] or P2/[4(x+1)(6x+13)]. The rational bracket signs and derivatives prove the classification: P3 has one positive critical point, a minimum, in (.33,.39); P2 is strictly decreasing on [.4,.6]. At .4 both polynomials give positive q2−b. No unchecked lattice vector is left.

## Crossing curves in the two horizontal windows

On either horizontal interval above, the exact next relative coefficient on the zero path simplifies to
`g=−8(464x³+1761x²+1976x+676)/[27x²(8x+5)]<0.`
This follows by substituting the rational parametrization into the independently replayed complete third horizontal jet (with m2), and requires no repeated-label extension. The corrected horizontal second numerator N=(24c−61)b²+(76c²−52c)b+52c³ has a strictly negative b derivative at its larger root, the one parameterized above (N(c²)>0, and concavity). On each compact subinterval of either horizontal window, there is a unique simple locally real-analytic physical–median equality curve for sufficiently small fixed positive ρ:
`
bcrit(c,ρ)=b(c)−ρ T g/(2π ∂_b S_h)+O(ρ²) < b(c),
T=sqrt(b−c²)/sqrt(b),
`
evaluated on the horizontal zero path; signs are positive below and negative above locally. At fixed shape on the nominal path the next coefficient is strictly negative. In the excluded windows one may not use this horizontal expression as the leading full amplitude.

## Two additional nonaxial crossings in the excluded windows

Along the same rational Gram path, when k=(m,1), m=3 or 2, its two source labels are m+1 and 1: distinct nonzero absolute values. The **independent distinct-label** three-node endpoint formula, with the m2 simple residue added, gives
`
S_2(x)=−8 P̃2(x)/[27x³(61x+52)(61x³−3x²−33x+13)],
P̃2=48373x⁷+170800x⁶+144351x⁵−44673x⁴−73497x³+3159x²+7943x−2197;
S_3(x)=−8 P̃3(x)/[243x³(61x+52)(549x³+126x²−236x+52)],
P̃3=2612142x⁷+10040661x⁶+11125548x⁵+1712160x⁴−2712136x³−428064x²+267696x−35152.
`
The cubic denominator factors are strictly positive, since they are proportional by positive rational factors to the corresponding squared reciprocal lengths (see replay). For each numerator polynomial, exact Sturm variations at 0 and +∞ are 2 and 1, proving exactly one positive real root. Root brackets are (.56,.59) for m=2 and (.36,.37) for m=3, wholly inside their proven uniquely shortest intervals. Simplicity follows either from the squarefree Sturm chain or from a direct positive derivative Bernstein bound on each bracket: >48816 for m=2 and >562948 for m=3. In particular S_m has opposite signs (positive then negative) about its root. Therefore for every sufficiently small positive ρ the **full** physical-minus-real-average correction along the rational Gram path has a unique simple equality curve locally at each of these two x_*(ρ)=x_*+O(ρ). More generally each point lies on a real-analytic equality locus in the two Gram shape variables: the derivative along the path was shown nonzero, so the real-analytic implicit theorem applies in adapted shape coordinates. This uses the established analytic massless matching and compact strict action gap; no unknown next coefficient is needed to prove existence of the nonaxial curves.

All these equalities have q(a)−q(b_source)=1+2c>0. The fixed-height lateral jump therefore remains strictly nonzero and imaginary at order exp(−π/[sqrt(det Q)ρ²]) despite exact real-median equality. At the three lattice geometry tie points neither single-mode description is uniform across the endpoint; the two retained-mode amplitudes must be considered. No global classification of equalities off the studied neighborhoods is implied.

## Independent distinct-label replay
```python
import sympy as s
x=s.symbols('x',positive=True)
c=x*(61*x+52)/(24*x*x+76*x+52); b=c*x; D=s.sqrt(s.factor(b-c*c))
def det(u,v):return u[0]*v[1]-u[1]*v[0]
for m in [2,3]:
 k=s.Matrix([m,(1-c*m)/D]); ll=s.factor(k.dot(k)); L=s.sqrt(ll)
 e=k/L; f=s.Matrix([-e[1],e[0]])
 proj=lambda y:s.Matrix([s.factor(y.dot(e)),s.factor(y.dot(f))])
 a=proj(s.Matrix([1+c,D])); B=proj(s.Matrix([c,D])); d=proj(s.Matrix([1,(-1-c)/D]))
 out=[]
 for ar,I,labels in [([a,B,-B],B,[m+1,1,-1]),([B,a,-a],a,[1,m+1,-m-1])]:
  dx,dy=d;u,v=I;h=-s.Rational(2,3)*dx*u
  g=s.Matrix([-s.Rational(4,9)*dx*u,-s.Rational(2,3)*(dx*v+dy*u)])
  H=s.Matrix([[s.Rational(28,27)*dx*u,-s.Rational(2,9)*(dx*v+dy*u)],[-s.Rational(2,9)*(dx*v+dy*u),s.Rational(4,3)*dy*v-s.Rational(8,9)*dx*u]])
  val=0
  for j,z in enumerate(ar):
   ids=[l for l in range(3) if l!=j]
   ds=s.prod(labels[j]-labels[l] for l in ids)
   Bv=sum((z-ar[l]).dot(z-ar[l])/(labels[j]-labels[l]) for l in ids)
   Cv=sum((z-ar[l]).dot(z-ar[l])**2/(labels[j]-labels[l])**2 for l in ids)
   val+=s.factor((-ll*z.dot(H*z)-L**3*g.dot(z)*Bv+ll**2*h*(Bv**2+Cv)/4)/ds)
  out.append(s.factor(val))
 result=s.factor(sum(out)+s.Rational(8,27)*d[0]*(a[0]+B[0]))
 print(m,result,flush=True)


```
