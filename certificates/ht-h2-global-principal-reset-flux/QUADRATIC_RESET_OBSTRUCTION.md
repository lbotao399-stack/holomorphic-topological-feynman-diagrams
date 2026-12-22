# Quadratic obstruction for fresh principal resets

Write w=x+iy and let A=(-1+i)/2. In the reference convention of [the cut cocycle](RELATIVE_CUT_COCYCLE.md), the real cut label of a fresh target is
    g(w)=−x−y+(x²+y²)/2+2xy+O(|w|³)
        =A w+conj(A) conj(w)+(1/2)w conj(w)+(w²−conj(w)^2)/(2i)+O(|w|³).
This uses f'(0)=−1−i, f''(0)=1+i and Im a=1+y. Divide the ordinary-minus-fixed-reference correction by 8J00. Its Taylor jet is c00 g+c10 g²+c01 gw+O(|w|³). Since Re c00>0 (the independently signed center flux), the coefficient of conj(w) is nonzero. Consequently no holomorphic correction, affine or otherwise, makes fresh principal evaluation holomorphic even through the linear term.

Even if the entire nonholomorphic real-linear jet is separately subtracted, genuinely nonholomorphic quadratic information remains. The coefficients B11 of w conj(w) and B02 of conj(w)^2 are
    B11=c00/2+c10+conj(A)c01,     B02=(i/2)(c00+c10).
Their combination B11+2i B02=conj(A)c01−c00/2 eliminates c10. The [complete directed mixed jet](MIXED_RESET_JET.md) and [center absolute norm](FINITE_RESET_DISPLACEMENT.md) imply
    Im(B11+2i B02) ≥ (0.669684580013+3.199639136120−0.209373309784)/2
                    =1.8299752031745>0.
At least one quadratic antiholomorphic coefficient therefore survives, regardless of any added holomorphic quadratic term. This is a reference-transport jet statement on the fixed split cube, not an assertion about counterterms in another field theory or physical contour matching.