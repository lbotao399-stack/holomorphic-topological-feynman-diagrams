# Actual ten-loop held-time elliptic periods: exact order two

This concerns the elliptic de Rham section recovered from the finite positive single-return ten-loop graph by its two physical w monodromies. It does not classify the full partially integrated graph, a held-time primitive, or a fixed definite graph period. The two-prime checker uses one beta exponent ν=(n+3)/2=13/2 and verifies the *corrected* finite base anchors.

## No nonzero pure-dlog component in the recovered differential

The physical double variation recovers R(w)dw/Y on a smooth cubic Y²=q(w). Its poles lie at the involution-fixed branch points or infinity and it is odd, hence every residue is zero. Algebraic Hermite reduction gives, in the odd part, the exact decomposition
```
R dw/Y = d(SY) + (A+B w) dw/Y ,
```
with meromorphic S rational in w; the two affine modes form a basis of the second-kind quotient. This argument works for all three corrected finite higher-loop witnesses, not just n10. In particular, no extra nonzero combination of dlog of algebraic functions can cancel the nonzero affine class, even over a finite cover: those dlogs would have total residue zero (the other terms are second kind), and a finite constant-linear combination of algebraic dlogs with zero residue vector is identically zero, by the integer divisor relation argument. The two nonzero modular pairs certify some recovered elliptic cohomology, not that every constituent term of the unvaried graph lacks ordinary logarithms or that an arbitrary chosen analytic representation has no cancelling syntactic logs.

## Exact held-time transport

Vary only the old internal held edge (8,9) in a neighborhood of its normalized value τ=1, leaving both new paths and the old crossing-source data fixed. The rank-one potential source is unchanged because the moved edge is internal, and all prescribed contour inequalities and branch separations persist locally. The actual meromorphic representative is analytic in τ along fixed local continuation contours. Let e_i=w^i dw/Y for i=0,1 and q=Y². With a prime denoting w derivative and a dot the held-time derivative put P_i=[w^i dot(q)/q′] mod q. The rational Gauss–Manin columns are the constant and linear coefficients of
```
(P_i q′ − w^i dot(q) − 2 q P_i′)/(2q).
```
This follows by subtracting d_w(P_i Y/q) and cancels all finite branch poles by construction. For a coefficient vector v write Dv=dot(v)+Gamma v. At τ=1 the physical jets v0,v1=Dv0,v2=D²v0 satisfy:

| prime | v0 | v1 | det(v0,v1) | v2 | PF a,b | j,j′ |
|---|---|---|---|---|---|---|
| 1000003 | (606410,458907) | (897736,153546) | 451903 | (188521,508978) | (938638,628128) | (98750,874325) |
| 1000033 | (725755,610294) | (38546,207515) | 462793 | (744670,559239) | (246979,595397) | (600851,397007) |

The reduce ranks of the three jets are 37,40,43. Indeed the residue denominator at jet order k≤2 divides L1^(9+k) g^(13+k); each held derivative adds at most one to each finite denominator power. After clearing denominators the odd exact ansatz has full rank with the two affine modes. The zeroth numerator degree bound from the actual graph is ≤34. At derivative orders one and two the order at generic w infinity is unchanged, so these numerator bounds increase by 3 each. The extraction code uses one fixed ν=13/2 throughout and a three-term truncated rational Taylor ring before reduction. The Gaussian shape matrices' held coefficients are affine by rank-one perturbation. The modular nonzero determinants and j derivative certify the exact nonzero statements over Q, not values reconstructed numerically.

Consequently over Q(τ) the exact any-cycle equation is
```
p″ − b p′ − a p = 0,
a=det(v2,v1)/det(v0,v1), b=det(v0,v2)/det(v0,v1).
```
Every nonzero flat-cycle period individually has order exactly two, even after any finite algebraic base change. Nonconstant j gives a nonconstant Legendre parameter on a finite labeling/scale cover. The base monodromy image then has finite index in the Legendre image after omitting branch values, and contains nonzero powers of the two Picard–Lefschetz transvections on intersecting elliptic cycles. Their invariant lines differ; thus no invariant line survives finite covers. The map from cycles to analytic period germs is injective because v0,v1 span the elliptic de Rham fiber. A first-order scalar equation would generate a monodromy-invariant line, contradiction.

The same two unipotent one-parameter subgroups give Zariski-dense SL2. The Wronskian in the physical cyclic basis is rational up to a nonzero constant: the de Rham symplectic pairing of e0,e1 is a nonzero constant divided by the cubic leading coefficient A, so det(v0,v1)/A is its Wronskian. No determinant character remains from the Legendre square-root scale. Thus the extracted n10 system has differential Galois group SL2, and its nonzero cycle periods (and their moving primitives by differentiation) are not Liouvillian; the sharper order-three or same-family rational exactness question for the n10 primitive is not decided here.

## Portable replay

Run both primes with SymPy and the pinned graph incidence/cycle module on PYTHONPATH.

With the repository `code/` directory on `PYTHONPATH`, run `python verify_held_time_picard_fuchs.py 1000003`, with either supported prime.
