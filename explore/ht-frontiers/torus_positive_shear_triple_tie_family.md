# An infinite family of three-way shortest ties: exact signs and two-variable crossover

For every fixed integer m≥1, put Qn=m²+m+1 and pin the positive-shear Gram
`
Q_m=[[1,c_m],[c_m,b_m]],  b_m=1/Qn,  c_m=(2m+1)/(2 Qn).
`
Its three shortest reciprocal pairs are exactly h=(1,0), p=(m,1), q=(m+1,1), with common length λ0=2 sqrt(Qn)/sqrt(3). The complete first physical-minus-real-lateral-average coefficient on that shell is **positive and nonzero at every triple point**. In a moving O(ρ) shape displacement, the three signed terms do compete; there is an explicit smooth leading zero locus in the two action-detuning coordinates, and the actual correction has a nearby simple zero curve. This treats the full shortest sector rather than selecting a single winning mode at the tie.

## Geometry and common relative coefficients

The two basis vectors h,p are unimodular. Their squared-length numerators are b_m and their bilinear numerator is m b_m−c_m=−b_m/2. Thus the reciprocal form in this basis is b_m/Δ² times u²+v²−uv, where Δ²=3/(4Qn²). It has precisely the three shortest pairs h,p,h+p and next length sqrt(3)λ0. On a fixed sufficiently small neighborhood of Q_m all other vectors remain at a strict action gap. The only possible order-ρ^(3/2) coefficient would be vertical; none of the three is vertical. In particular all three first possible contributions have power ρ^(5/2).

In common relative units, so the physical prefactor per term at the tie is π/(4√λ0), the corrected horizontal and distinct-label (respectively (m+1,1), (m+2,1)) coefficients are
`
S_h = 4(10m²−33)/27,
S_p = 4(13m⁴+65m³+76m²+26m+18)/(27m²),
S_q = −4(13m⁴+65m³+93m²+37m−6)/(27(m+1)²).
`
The last two are the exact generic signed endpoint coefficient with its simple m2 pole included, not a matched fit from neighboring tie slices. Their sum with the corrected horizontal coefficient is
`
4(10m⁶+46m⁵+103m⁴+140m³+119m²+62m+18)/(27m²(m+1)²)>0.
`
Thus there is no first-action gap or even prefactor cancellation at any member of this triple family. The signs individually are S_p>0 and S_q<0 for all m≥1, while S_h<0 at m=1 and S_h>0 for m≥2. At m=1 the exact triple is (−92/27,88/3,−202/27), with its third pair entering at the same algebraic power as the other two. At m=2 the exact triple is (28/27,1102/27,−4672/243).

## Moving winner: two independent action coordinates

For Q=[[1,c],[c,b]] near Q_m write λ_h,λ_p,λ_q for the three reciprocal lengths, and use
`s=(2π/ρ)(λ_p−λ_h),quad t=(2π/ρ)(λ_q−λ_h).`
These are valid independent local shape coordinates after multiplying by ρ. Indeed for j equal to m or m+1,
`λ_(j,1)^2−λ_h²=[(j²−1)b+1−2jc]/Δ²,`
and the unscaled derivative matrix of their numerators in (b,c) has determinant 2Qn>0. At the triple, dividing each row by 2λ0Δ² gives the derivative of length differences, still invertible. Thus bounded s,t describe actual O(ρ) simultaneous shape detuning in a fixed two-dimensional neighborhood, rather than treating rates as free.

Normalize the actual-minus-real-average correction by (π/(4√λ0))ρ^(5/2)e^(−2πλ_h/ρ). For bounded s,t the full normalized expression is
`
S_h + S_p e^(−s) + S_q e^(−t) + O_C¹(s,t)(ρ),
`
with S_i evaluated at Q_m. The fixed-shell coefficient remainder is C¹ by the cut-off residue proof, signed phases are exact integer projections as the shape moves, and all remaining vectors/circle modes and the unmatched massless tails have strict action separation with derivative losses absorbed. Because all three leading algebraic powers coincide, no log detuning is needed here. This differs from the earlier near-square vertical/horizontal tie with unequal powers.

At m=1 the leading zero curve is
`s=log[S_p/(|S_h|+|S_q| e^(−t))]`
for every bounded t; the correction is positive on the lower-s side, negative on the higher. At m≥2 it is
`t=log[|S_q|/(S_h+S_p e^(−s))]`
for every bounded s; the correction is negative below it in t, positive above. On each compact segment, a strictly nonzero appropriate transverse derivative gives a unique nearby actual zero graph with O(ρ) error in these scaled coordinates (that is, O(ρ²) in a transverse ordinary shape displacement from the leading curve). Crossing belongs to the signed sum, not to vanishing of a single retained coefficient. For m≥2 and fixed s=0 the zero has t<0: the negative q contribution must be slightly shorter in action than both positive terms to compensate, since the exact sum at the triple point is positive. For m=1 and fixed t=0, the zero has s=log(132/49)>0 instead: the positive p contribution must be slightly longer, and the two negative-action competitors are tied in that s-section.

These are local moving-shape statements for each fixed m (uniform also over finite m sets), not uniform m→∞ towards Gram degeneracy. They concern real equality to the stipulated real lateral average. In the whole positive-shear neighborhood q(a)−q(b_source)=1+2c>0, so at that real equality each individual lateral still differs by the established nonzero imaginary Stokes scale exp(−π/(Δρ²)). No equality of actual amplitude to a lateral reconstruction or general summability assertion follows.

## Independent exact symbolic endpoint replay

```python
import sympy as s
M=s.symbols('M',positive=True); Qn=M*M+M+1;b=1/Qn;c=(2*M+1)/(2*Qn)
q=b-c*c; D=s.sqrt(q)
def v(t,z):return s.Matrix([t,z])
def project(a,m):u,w=a;return v(m*u+w,(m*q*w-(1-m*c)*(u+c*w))/D)
Sall=[]
for m in [M,M+1]:
 L2=(m*m*b+1-2*m*c)/q
 a=project((1,1),m); B=project((0,1),m)
 d=v(m-(1-m*c)*(1+c)/q,(-m-1)/D)
 out=[]
 for ar,I,labels in [([a,B,-B],B,[m+1,1,-1]),([B,a,-a],a,[1,m+1,-m-1])]:
  dx,dy=d;u,w=I;h=-s.Rational(2,3)*dx*u
  g=s.Matrix([-s.Rational(4,9)*dx*u,-s.Rational(2,3)*(dx*w+dy*u)])
  H=s.Matrix([[s.Rational(28,27)*dx*u,-s.Rational(2,9)*(dx*w+dy*u)],[-s.Rational(2,9)*(dx*w+dy*u),s.Rational(4,3)*dy*w-s.Rational(8,9)*dx*u]])
  val=0
  for j,z in enumerate(ar):
   ids=[l for l in range(3) if l!=j]
   ds=s.prod(labels[j]-labels[l] for l in ids)
   Bv=sum((z-ar[l]).dot(z-ar[l])/(labels[j]-labels[l]) for l in ids)
   Cv=sum((z-ar[l]).dot(z-ar[l])**2/(labels[j]-labels[l])**2 for l in ids)
   val+=s.factor((-z.dot(H*z)-g.dot(z)*Bv+h*(Bv**2+Cv)/4)/ds)
  out.append(s.factor(val))
 S=s.factor((sum(out)+s.Rational(8,27)*d[0]*(a[0]+B[0]))/L2)
 print('m',m,'S=',S,flush=True)

 Sall.append(S)
Sh=s.factor(-104*(b+c)/(27*b)+4*c*(7*b+4*c)/(9*(b-c*c))-2*(1+2*c)*b/(3*(b-c*c)))
print('horizontal',Sh,flush=True); print('sum',s.factor(Sh+sum(Sall)),flush=True)

```

An independent exact symbolic run reproduced all three signed coefficients and their positive sum.
