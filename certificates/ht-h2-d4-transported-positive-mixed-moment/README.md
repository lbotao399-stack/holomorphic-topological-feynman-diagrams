# Independent ordered Gaussian and split-cube moment on the positive domain

For the actual H2 signed effective numerator and all eight transported D4 sectors, at the normalized equal totals C1=C2=C3=1 the ordered cofactor construction agrees with the canonical split cube in all 24 angular channels for the even mixed observable

    phi = U^(11/2) V^(11/2) (1-2*x1) (1-2*x3).

The comparison is before angular projection or any cancellation between channels. For instance (k,l)=(4,0) gives the exact coefficient 55624021/419545526400 by both routes. This is a positive-domain fixed-total moment of the orbit-summed signed expression, not the individual unsymmetrized diagram and not an identification of continuations or of regulated face-supported contact terms.

The direct route starts with ordered edges (12,23,34,01,02,03,04,14), the chosen BV wedge ordering, the difference of the two Wick orders, and the exact cofactor division. It forms the eight signed orbit transports and builds a three-variable polynomial directly after substituting the complementary fractions. Its moment is the exact power-basis stencil. This route does not read the split TSV. The split route reads the signed TSV and keeps x and 1-x exponents separate, expands the U and V terms multinomially, and uses independent exact factorial Beta factors, including the factors (L-I)/(I+L+2) at coordinates one and three.

For orientation, eliminate star centers 2 and 4 with terminal order (3,1,0). For each star the opposite triangle conductance is u_i=w_j*w_k/sum(w); inverse w_i=U/u_i with U=sum_{i<j}u_i*u_j. The logarithmic inverse Jacobian has determinant +1 by homogeneity two, and ordinary positive Jacobian U^3/(u1*u2*u3)^2. The Schur factors are U^2/(u1*u2*u3) and the analogous V expression. In interleaved pairs, du_i wedge dv_i=-C_i dC_i wedge dx_i; regrouping totals first supplies a second factor (-1)^3. The observable and fixed-total disintegration are transported along with each Gaussian orbit term. The common determinant weight and measure produce the U^(m-21/2) V^(n-21/2) factor and integer width monomials; multiplication by phi leaves U^(m-5)V^(n-5). The orbit-summed groups have the necessary exact polynomial divisions on the cube, checked before moment evaluation. This argument does not assert that each unsummed group has the same closed-face regularity.

Run with Python 3 and SymPy, in this directory:

    python3 -u -IB direct.py > direct-replay.log
    python3 -u -IB split.py > split-replay.log
    grep '^moment ' direct-replay.log > replay.vector
    cmp replay.vector split-replay.log
    cmp replay.vector direct.vector

Both full executable paths were cold replayed with byte-identical logs. SHA-256 of the common exact vector: `ed884178eae605cbaebf848b58df8e08a172e99aa51695f21fbba0d65cf1a33d`. Matching this moment does not equate all smooth tests or prove the regulator-matched distributional identity needed at a nonpositive target slit.
