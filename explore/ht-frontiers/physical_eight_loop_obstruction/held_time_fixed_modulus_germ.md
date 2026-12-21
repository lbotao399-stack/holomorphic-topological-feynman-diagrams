# Explicit fixed-modulus algebraic shape germ and two period channels

Use the physical signed eight-loop graph source, the same monodromy extraction, and the two held times a=t89, b=t19. The previous projective transversality proof supplies nonzero covariant wedge mod two primes. This note makes the fixed-j family itself explicit, by an algebraic equation and a local uniformizer. It neither evaluates any definite integral nor asserts independence of fixed numerical period constants.

Exact determinant interpolation gives q = K f1 f2 f3 with K a nonzero fixed rational constant and
```
f1 = 503004000000000*a*b*w - 502000000*a*b + 1507007000000*a*w - 1003000*a + 1006509000000*b*w + 2007507000*w - 501
f2 = 126127500750000000*a*b*w + 126127500500000*a*b + 502879751250000*a*w + 503004750750*a + 629132002000000*b*w + 503506001000*b + 1005383002000*w + 879631501
f3 = 502504001000000000*a*b*w - 500500000000*a*b + 1004506001000000*a*w - 502001500000*a + 1005507501000000*b*w + 2009011503000*w + 1004505501
```
Here g=16000000000000000 f1 f2 and L1=2000000 f3. The exact held interpolation uses the four unit-cube vertices because each selected rank-one perturbation is affine separately, including for cofactors. In each specialization the same exact marked z,w cube supplies the coefficients.

Write f_i=A_i w+B_i, D_ij=A_i B_j−A_j B_i, N=D13 A2 and M=D12 A3. Then lambda=N/M in the displayed branch ordering and
```
lambda0 = -63947449091064562272038575765480 / 64591157302362207912532008448602527.
```
The equation N−lambda0 M=0 is a single irreducible bidegree-(3,3) polynomial over Q (exact SymPy factor check). At (a,b)=(1,1), its b derivative is nonzero, as independently certified by j_b and nonzero derivative of the usual j(lambda) map at this point. Therefore a−1 is a local uniformizer of its unique analytic germ through the physical fixture, with b=B(a) uniquely determined and algebraic. Exact implicit derivative formulas give slope and second derivative modulo (1000003,1000033) respectively (442315,784482) and (358424,595100). The script computes these with rational integer derivative data, and checks the slope directly from the lambda equation. Fixed lambda and fixed j specify the same local germ: lambda is a labeled root cross-ratio and j has no ramification at this ordinary point (j is neither 0 nor 1728).

Set r_i=−B_i/A_i, d=r2−r1 and A=K A1A2A3. The map w=r1+d X, Y=sqrt(A d³) V gives the same fixed curve V²=X(X−1)(X−lambda0) along the germ. Choosing the square root locally or adjoining it algebraically makes this an explicit family isomorphism. Its de Rham transport is precisely Gauss–Manin transport, and the two coefficient functions of the transported physical differential in the fixed basis are algebraic on this local finite base cover. Therefore any fixed elliptic cycle period here is a complex constant linear combination of algebraic shape functions. This does not conflict with the one-time nonisotrivial Picard–Fuchs order.

There are exactly two linearly independent period channels as functions over the constants C: if a constant combination of fixed cycles had identically zero graph period on the fixed-modulus germ, the cycle would pair to zero both with v and with its covariant derivative along the germ at (1,1). The verified nonzero determinant makes these two classes a basis of de Rham, so perfect period pairing forces that cycle to vanish. Equivalently the two coefficient functions in the fixed de Rham basis are linearly independent over constants (not over the full field of algebraic shape functions). This statement gives a local isotrivial benchmark and distinguishes variation of the operator from variation of the elliptic curve; it does not compare the arithmetic of period values at an endpoint.

## Exact replay

With the repository `code/` directory on `PYTHONPATH`, run `python held_time_fixed_modulus_germ.py`. This replay uses SymPy and matches the exact graph determinants; the companion [transversality certificate](held_time_fixed_modulus_transversality.md) supplies the two good-prime wedges.
