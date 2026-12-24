# Exact de Rham test for the A=2, E=1 contact integrand

This gives the exact de Rham reduction used in the accompanying certificate. It concerns the actual signed one-edge vertical contact differential at A=2,E=1 on each of the two longitudinal contour sides. Use the exact packet conventions for N6, N7, N8 and rational/master angular channels, but recompile at a=2i, b=(-6-3i)/5, T=-i, y0=1/3, C=3. The full signed-row TSV and angular channel recurrence are the same as in the anchor compiler. The longitudinal normal residue is W=V_1, now with a nonconstant imaginary affine term in s; use the exact star formula rather than copying the anchor W=(-s/2)+i(3h/2-1/2).

Let t be the rationalization variable s=(t-t^-1)/2. For e=sgn(X)=+ or - use
```
P=(2i-1)t²+(2+4i)t+1-2i,
Q_e=((-4+3i)/5+e 3/sqrt(2))t²-2i t+(4-3i)/5+e 3/sqrt(2),
D=P Q_e,  y²=D.
```
Both quadratic factors are squarefree and disjoint. The first star is U_1=(y0 b/4)P/t and the enclosed V value is W_res=Q_e/(2t). Compile the exact F polynomial in s,W for each rational/master channel as at the anchor, with degree bounds n+k<=12 and k<=5. In the final integral each monomial contributes the constant times
```
s^n U_1^(-7) W_res^(k-6) ds/[sqrt(U_1) sqrt(W_res)],
```
where the constant includes 1/(k-13/2), dq=ds/2, the orientation sign and fixed nonzero scale. Remove one common nonzero algebraic branch factor for the channel comparison. The remaining sum is an explicit anti-invariant rational form
```
omega = H(t)/[P^7 Q_e^6] * dt/y
```
over Q(i,sqrt(2)). The bound n+k<=12 ensures no surviving negative powers of t in H and regularity at t=0 and the two infinities in the unreduced form: the original dt density is O(t^(n+k-14)) at infinity and O(t^(12-n-k)) at zero. The two interval endpoints lie away from all branch roots.

At any simple branch root of P or Q_e the local normal coordinate y is odd under the sheet involution, while t is an even analytic function of y and dt/y is an even coefficient times dy. A rational function of t has even Laurent powers in y and hence no residue there. Therefore the actual differential is of the second kind, regardless of signed cancellation. This differs from the specialized genus-zero anchor, where the collapsed root produced unramified logarithmic poles.

## Rational de Rham reduction

For rational R(t),
```
d(R(t)y) = [D R' + (D'/2)R] dt/y.
```
To reduce finite poles at a simple branch root alpha, if R has a pole of order m>=1, the leading term in D R'+(D'/2)R at that pole has coefficient (1/2-m)D'(alpha) times the leading coefficient of R. It is invertible, so the principal parts of H/(P^7 Q_e^6) can be removed recursively using exact rational functions with the same poles. Implement either in a splitting field and recombine conjugates, or perform modular inversion modulo P and Q_e over the coefficient field, descending the pole orders. The residual polynomial can then be reduced using the same operator on monomials: a polynomial R=t^j gives leading output (j+2)d4 t^(j+3), where d4 is the quartic leading coefficient. This leaves a polynomial of degree at most two.

The reduced second-kind polynomial is necessarily
```
c0 + c2 (t² + [d3/(2 d4)] t).
```
Indeed dt/y at either infinity has expansion proportional to t^-2(1-(d3/(2d4))t^-1+...) dt, so the no-residue condition gives c1=(d3/(2d4))c2. A nonzero reduced vector (c0,c2) proves the differential is not exact. If it were the derivative of a function on the double cover, its anti-invariant component would have the form R(t)y. With no finite poles the reduced polynomial forces R to be polynomial, and any nonzero polynomial R gives output degree at least three, contradiction.

This test also detects failure of an elementary primitive for this second-kind algebraic differential in the usual rational-plus-logarithms sense. Trace an algebraic extension back to the curve if needed. In a representation by an exact differential plus constant multiples of dlog meromorphic functions, zero residues force those logarithmic terms to sum to zero: decompose their constant coefficients in a basis over the rationals and clear denominators to obtain divisors of meromorphic products equal to zero, so those products are constant on the compact curve. Thus a genuine nonzero de Rham vector cannot be removed by logarithms. This is about an antiderivative of the branch differential, not transcendence or nonvanishing of a particular definite contact value or period.

The rational and master channel vectors are algebraic. At T=-i the compatible M=sqrt(T) asinh(1/sqrt(T)) is transcendental by the same nonzero-log Hermite–Lindemann argument as at the anchor. Therefore, after using a common nonzero branch factor, a nonzero vector in either channel makes the corresponding combined vector c_rational+M c_master nonzero. This does not exclude cancellation between the final definite integrals on the two halves, which use separate curves. Both independent compilations and reductions passed at these parameters and reproduced the exact output byte for byte.
