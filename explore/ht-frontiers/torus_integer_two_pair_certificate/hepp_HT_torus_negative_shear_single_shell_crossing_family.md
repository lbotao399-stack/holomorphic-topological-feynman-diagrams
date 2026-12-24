# A complete negative-shear family of single-shell median crossings

Take Q(c,b)=[[1,c],[c,b]] with −1/2<c<0. Let
`
N(b,c)=(24c−61)b²+(76c²−52c)b+52c³,
b0(c)=[76c²−52c+4|c| sqrt(49c²+299c+169)]/[2(61−24c)].
`
At the exact coefficient zero b0(c), the horizontal reciprocal pair is strictly uniquely shortest, the next physical flat coefficient is strictly negative, and the full physical equals the specified real median along a simple curve bcrit(c,ρ)<b0(c) for all sufficiently small positive ρ. On every compact shear subinterval of (−1/2,0), these statements and the expansion below are uniform. At any fixed sufficiently small ρ the crossing is a real-analytic Gram shape curve; analyticity in ρ at zero is not asserted. No gauge inference is made.

## Geometry valid over the entire negative-shear strip

The corrected horizontal coefficient is S=2N/[27 b(b−c²)]. At b=c², N=3c⁴(8c+5)>0; at b=4c²/3 it equals 4c³(96c²−16c−39)/9>0 on the specified open negative interval. At b=1, N=52c³+76c²−28c−61<0 (the compact tie bound gives this even at endpoints). N is a concave quadratic in b, so its larger simple root b0 is in (4c²/3,1) and ∂_b S(b0,c)<0. For u=±1,v≠0 the reciprocal squared-length numerator bu²+v²−2cuv exceeds b since |c|<1/2. For u=0 it is at least 1>b. For |u|≥2 it is at least 4(b−c²)>b by completing the square. Thus the nearest horizontal pair is isolated by a strict gap on an open tube about this root graph, with a common gap on compact subintervals.

## Exact sign of the next coefficient over the entire curve

In the phase-normalized horizontal jet write
`
g(b,c)=−[216b³c+1307b³+360b²c³−2119b²c²+780b²c+1172bc⁴−1560bc³+780c⁵]/[108 b(b−c²)²].
`
This is the exact third relative coefficient including m2, from the independently replayed arbitrary-shear residue. To prove its sign put w=−c∈(0,1/2), x=b0(c)/w. Evaluating N at b=3w/4 gives w²(75−136w)/16>0, hence x>3/4. Reduce the numerator of g modulo the quadratic N(b,c); at this root it is
`−32 w³ F(w,x)/(24w+61)²`,
where
`
F(w,x)=(576w⁴−82224w³−37755w²+2951w+33124)x
       +73632w³+6604w²−33124w.
`
The x coefficient is positive for 0≤w≤1/2 (even omitting positive powers it is at least 33124−10278−9438.75>0). Hence F(w,x)>F(w,3/4). For z=2w∈[0,1], the degree-four Bernstein coefficients of F(z/2,3/4), in ascending order, are
`24843, 671333/32, 1556221/96, 174581/16, 87713/16`,
all strictly positive. Thus g(b0,c)<0 over the whole negative-shear strip. These are exact polynomial reductions, not a fit or inverse problem.

## Analytic crossing and lateral distinction

Let T(b,c)=sqrt(b−c²)/sqrt(b). The retained-pair exact asymptotic after full Abel and massless matching is
`C/[(π sqrt(T)/4)ρ^(5/2) exp(−2π/(Tρ))]
 = S(b,c)+ρ T g(b,c)/(2π)+O_C¹(ρ²),`
uniform on compact tubes; the farther shells and higher masses have strict gaps. The derivative of the normalized correction in b is negative near the root curve for small ρ, so a unique simple zero exists for each shear. Analyticity of the physical-minus-median in the Gram for fixed ρ (exact safely deformed massless mode integrals and local normal convergence) and the analytic implicit-function theorem give a Gram-real-analytic curve with
`
bcrit(c,ρ)=b0(c)−ρ T(b0,c) g(b0,c)/(2π ∂_b S(b0,c))+O(ρ²).
`
The first displacement is negative since both g and ∂_b S are negative. The correction is positive below the running zero and negative above within the tube; at b=b0 it is strictly negative at ρ^(7/2) times the first physical exponential. Finally q(a)−q(b_source)=1+2c is strictly positive everywhere on this shear interval. Hence the exact lateral jump remains nonzero and purely imaginary even at the real-median equality curve, at action π/(sqrt(det Q) ρ²). Thus all these real crossings have the same genuine separation of the real physical comparison from one-sided summation. At c→0 the tube approaches degeneracy, and at c→−1/2 the alternative reciprocal pair approaches a tie; no endpoint uniformity is claimed.
