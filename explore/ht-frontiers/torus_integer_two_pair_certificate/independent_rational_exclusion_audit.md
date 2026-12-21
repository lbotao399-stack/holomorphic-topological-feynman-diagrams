# Cold audit of the rational two-pair torus exclusion

The proof takes the earlier amplitude identities F=R=0 and physical restriction 0<|t|<min(1,7/D) as input. It excludes rational roots, and does not by itself establish the separate rational-only reduction. I independently verified the endpoint and archimedean steps and supply a new finite replay requiring no archived scan.

- For p^n dividing v−εu, v is a p-unit. The integer cubic evaluated at t≡ε gives p^n | 3S Eε. At p≥5 dividing S, primitivity gives p-unit P, B4≡−2P², and C(ε)≡−2Pε; the quartic instead gives p^(2n)|vU(t), implying p^n|Eε. At p=3, S is a unit by the two possible square residues and primitivity.
- Mixed parity makes the constant coefficient of F odd and others even, forcing v even and v−εu odd. With x,X odd, y,Y have opposite parity; A odd, S/2 odd, and U1/2 odd. Thus coefficients f3 and f2 have 2-valuation 2 and f1 has valuation at least 3. F′(ε)=3f3+2εf2+f1 has valuation exactly 2. The other Taylor coefficients have valuation at least 2, so F(ε) has valuation n+2 if n≥1 and Eε has valuation n+1. This proves v−εu | 3Eε.
- Since 2P W0−S W1=δD, c′=δD/C² and direct subtraction gives E+=(8c+5)(X−x)²+8δD(1−t)/C. If E+=0, the difference basis vector is primitive by its determinant with the first, and hence it equals (8,−5). For x≥1000, P/S≥2/5, D/S≤8/x, C≤2S and |t|<1/2 imply |8c+5|≥2/625 via the quartic, but subtraction gives |8c+5|≤3/x<2/625. If E+≠0, the first term divided by D is at most r[(1−r²)/(1+r²)]⁴/[9(1−7/D)²], r=(X−x)/(X+x). The maximum of r exp(−8r²) is 1/(4√e)<1/6. The endpoint difference is therefore bounded by 6|E+|<9D/80+49<D/7−1 for D≥2000, using 1/[9(1−7/2000)²]<9/80 and 48(1+7/2000)/(1−7/2000)<49. This contradicts v−u>D/7−1.

## Independent finite scan

The only remaining rows have D<2000 (then X≤1000) or x<1000 and (X−x,Y−y)=(8,−5) (then X≤1007). The R equation forces −49/72≤c(t)≤−5/8: indeed C≥2P(1−t), h/C≤1/P and B4≥2P², so |8c+5|≤4/9. For each determinant sign all Bezout lifts are (y,Y)=(y0+kx,Y0+kX). The Möbius curve c is monotone, k adds exactly k, and the endpoints before shear are (y0+Y0)/(x+X) and (Y0−y0)/(X−x). Thus a candidate k must lie from ceil(−49/72−cmax) to floor(−5/8−cmin), inclusive. We remove roots −1,0,1 only, excluded by physical t range. A shared finite admissible root would force the characteristic-zero resultant to vanish. A finite-field gcd of 1 with both degrees retained certifies a nonzero resultant.

Replay in Node (the return wrapper prints stats). It checks 3141 coprime horizontal pairs and 543 signed/sheared polynomial pairs, respectively 519, 23 and 1 successes at p=101,103,107, with no failures. Polynomial coefficients use BigInt; bounded-field arithmetic and all loops over horizontal small integers are exact as Number.

Standalone [exact Node.js replay](verify_endpoint_small_coordinate_cases.cjs).
