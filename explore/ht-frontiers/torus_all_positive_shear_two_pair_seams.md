# Every positive-shear horizontal two-pair seam has one second-prefactor zero

For integer m≥1, take the horizontal plus (m,1) shortest seam, parameterized by
`
b=1/(m²+1−2mτ),  c=(m−τ)b,  −1/2<τ<1/2.
`
In the unimodular reciprocal basis h=(1,0), k=(m,1), the normalized dual Gram is [[1,τ],[τ,1]], so there are exactly two shortest pairs on the open seam. At τ=−1/2 the third pair is (m+1,1); at τ=+1/2 it is (m−1,1). This includes m=1, the c=+1/2 two-pair line, whose upper endpoint has a vertical pair and hence a different leading power; only the open seam is considered here.

## Complete exact second relative coefficient

The two shortest pairs have the same candidate algebraic power ρ^(5/2). In relative units π/(4 sqrt(λ)) the summed coefficient is exactly
`
S₂(τ)=2 P_m(τ)/[27m²(1−τ²)],
P_m(τ)=a τ³−4m²τ²−l τ+k,
a=52m⁴+156m³+52m²,
l=52m⁴+186m³+76m²+30m+24,
k=15m⁴+24m³+34m²+24m+15.
`
No repeated-label continuation is used: the nonaxis primitive has distinct labels m+1 and 1, and its general rational S₂ cubic formula applies including m2. In its orthonormal reciprocal-length-one frame the transverse coordinates are [(m+1)τ−1]/sqrt(1−τ²) and τ/sqrt(1−τ²), because the projection of h into that frame is (τ,−sqrt(1−τ²)). In the horizontal frame the coordinates are (m+1−τ)/sqrt(1−τ²) and 1/sqrt(1−τ²); direct substitution in the corrected horizontal coefficient gives the stated polynomial.

The numerator derivative is strictly negative on the whole closed parameter interval:
`
P_m′≤(3/4)a+4m²−l=−13m⁴−69m³−33m²−30m−24<0.
`
The left endpoint summed value is 4(23m⁴+65m³+43m²+26m+18)/(27m²)>0 and the right endpoint is −4(3m⁴+33m³−m²−6m−2)/(27m²)<0. Thus there is one and only one simple leading-prefactor cancellation τ_m∈(0,1/2) on every such open seam. The complete first physical action equals the shared shortest action at every other point; at τ_m its first displayed power rises or the whole sector would have to cancel. Independent exact third-order replays already rule out a gap at τ_m for m=2,3, but the general m third sign is not asserted here. At either endpoint the third pair must instead be kept; the three-way family has independently been checked.

The purely algebraic zero locations also obey, as m→∞,
`τ_m=τ∞ + (30τ∞+21)/(m (156τ∞²−52)) + O(m^−2),`
where τ∞∈(0,1/2) is the unique root of 52τ³−52τ+15 and the displayed first displacement is negative. This follows by dividing P_m by m⁴ and applying the analytic implicit-function theorem at 1/m=0, where the coefficient of 1/m reduces to −30τ∞−21. It is not a statement of uniform physical small-ρ estimates as the Grams approach degeneracy.

## Exact normalized source-frame replay

```python
import sympy as s
m,t,z=s.symbols('m t z',real=True);n=m+1;l=1
a=(t*n-1)/z;b=t/z
F=15*a**3*l-6*a*a*b*l-15*a*a*b*n-9*a*b*b*l+6*a*b*b*n+9*b**3*n+a*(19*l**3-10*l*l*n-61*l*n*n+52*n**3)+b*(33*l*l*n-42*l*n*n+9*n**3)
S=s.factor((2*F/(27*(l-n)**2*(a*l-b*n))).subs(z*z,1-t*t))
alpha=(m+1-t)/z;beta=1/z
Sh=s.factor(((16*alpha*alpha-12*beta*beta-4*alpha*beta)/9-2*(1+alpha*alpha-beta*beta)/3-104*alpha/(27*beta)).subs(z*z,1-t*t))
S=s.factor(S.subs(z**2,1-t*t));H=s.factor(S+Sh)
print('S',S); print('H',Sh);print('sum',H); print('left,right',s.factor(H.subs(t,-s.Rational(1,2))),s.factor(H.subs(t,s.Rational(1,2))))
U,D=s.fraction(H)
print('numerator tcoeff',s.Poly(U,t)); 
print('derivative factor',s.factor(s.diff(H,t)))

```

An independent symbolic replay reproduced both endpoint values, the full summed cubic, and the derivative bound inputs.
