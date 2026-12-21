# No finite real discriminant intersects the phase origin anywhere on the physical pin surface

For the corrected actual physical separated four-terminal source, put z=1/b and q=(1+z)t/(1+t). Along every physical fixed-q line the already classified origin-valued pin zeros are o_-(q) (only for q<q_O) and o_+(q). At o_- the actual phase derivative F_ξ(0) is strictly **negative**. At o_+ it is strictly **positive**. This holds throughout the full physical range, including arbitrarily close to the excluded q=0 and q=1 limits and the excluded early-origin collision terminal. Consequently all actual phase-origin roots are simple (not just simple in the pin coordinate), and no multiple real-root component can pass through ξ=0 anywhere on the domain.

By the independent origin pin sign census, F_z(0) is positive at o_- and negative at o_+. Thus the actual simple phase root has strictly positive `dξ/dz=−F_z/F_ξ` at either origin crossing, for every physical fixed q. This proves only the orientation at the origin, not monotonic phase trajectory everywhere away from it or global discriminant component count outside the origin.

## Exact normalized source derivative and compact certificates

Multiply physical F_s by the positive S=(1+z)^5 and divide by K(q)>0. Its origin row is proportional to P_O from the independent census. Its first phase derivative is exactly the positive tilt integral of the finite row `(x S U_0+S U_1)/2` (the word “positive” refers to the measure only). The regular fixed-q angular formula gives the factor 1/2 from the v moment. The checker reconstructs U_0 and U_1 from physical source jets, integrates the row into K,E, and obtains the exact polynomial R after multiplication by `q²/[(1+z)²(1+z−q)²]` and replacement E/K=1−qm. All factors applied away from excluded boundaries are positive, so sign R is the actual phase derivative sign.

For 0≤q≤1/2 remove the analytic apparent q poles using
`m=1/2+q/16+q²V(q).`
The two relevant sign polynomials are P_O/q and R/q² after this substitution. The scalar V is increasing. Indeed if the positive-series coefficient ratio for `U=(m−1/2)/q` is β_j=(2j+1)²/[8(j+1)(j+2)], then the coefficient ratio for V=(U−β_0)/q is `(a_(j+1)/a_j)(β_(j+1)−β_0)`, with a_j the coefficients of K. Both factors increase, so the ordinary positive-series covariance argument gives monotonicity. V(0)=1/32. Rational endpoint intervals for m, hence V, come from the same positive complete elliptic series and rigorous absolute tail.

For q≥1/2 use the physical affine interval z=2q−1+2(1−q)y. The polynomials `P_h=P_O/[4(1−q)²]` and `J=R/(1−q)²` are exact after cancellation. The compact checker uses finite exact Bernstein boxes in (q,z,V) or (q,y,m): opposite strict origin-row signs at its horizontal bracket faces and the strict derivative sign on the entire bracket give the sign at the actual unique origin. Floating-point centers only propose candidate brackets; every acceptance and all coverage bounds are exact rational inequalities. The checker closes 5 low-q boxes, 13 double-origin boxes through q=.9, and 7 late-origin boxes between .9 and .98. The early origin for .9≤q<q_O is trapped in y∈(0,.05) by the known endpoint sign and exact opposite sign at .05; J is strictly negative on this whole strip through q=.908. No inferred sign at a sample is used.

## Analytic/rational closure of the q→1 endpoint

At q=1 the exact algebra gives
`J(1,y,m)−(2/3)P_h(1,y,m)=(8/5)(1−m)(4y−1).`
On .98≤q≤1 and .7≤m≤1, direct Bernstein checks show P_h(q,1/4,m)>0 for physical q<1, and P_h(q,2/5,m)<0: at the lower y boundary write P_h(q,1/4,m)=(9/2)(1−m)+(1−q)T with exact T>0. The published unique late origin consequently lies inside 1/4<y<2/5. The divided difference
`[J−(2/3)P_h−(8/5)(1−m)(4y−1)]/(1−q)`
is a polynomial, strictly positive by Bernstein on the full three-variable box. Since m(.98)>.7 and m increases, this covers every actual late origin on .98≤q<1, and at the root P_h=0 gives J>0 directly. No cutoff based on an unquantified asymptotic was used.

Both scripts reproduce the source derivative exactly and author exact EXIT0. They use the separate global origin pin census for existence/uniqueness of those root branches. This is a global no-multiple-phase-zero assertion **at ξ=0 only**.
