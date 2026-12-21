# Whole actual k1 by sharper placement Hölder and true-side cubature

This encloses the signed original mode-1 regular contribution (2^5/120)(A1−E1), not a regular coefficient for just one orbit. The method works on all physical placements and all relative shapes. Mode 1 still has undetermined sign.

## Improved exact uniform placement mass

As in the earlier Haar proof, the orientation-and-placement carrier at arbitrary fixed triangle shape is at most p^(1/3)q^(2/3), where p=∫W_x³=3/(512π) and q=∫W_y³=∫W_u³. At the SAME point, W_y³/W_x³=(P0P3)^(3/4)=2^(-3/2) (sech² t)^(3/4). The exact normalized p-star expectation of sech² t is 2/3. To check, shift the powers a=b=3 to a=b=4 with c=3 unchanged in the exact ideal three-star formula. The ratio is 2^(-2)·4·(3/2)/9=1/6, and sech²t=4P0P3 gives 2/3. Concavity therefore gives q/p≤2^(-3/2)(2/3)^(3/4), and p^(1/3)q^(2/3)≤(p/2) sqrt(2/3) < .817(p/2). This uniformly improves the previous p/2 supplier in all positive shape envelopes. Only finite modes are scaled on the recomposition, leaving the old k≥7 bound unchanged.

## Direct k1 cubature

Use the exact true-side chart of the prior k2 result: r=(P+Q+D)/2, α=r−P, β=r−Q, ζ=r−D, α=r t², β=r(1−t²)sin²ω, ζ=r(1−t²)cos²ω, s=tan(ω/2). Previously verified relative density is
 16π sinh P sinh Q sinh D / sqrt(sinhc r sinhc α sinhc β sinhc ζ) dr dt dω .
Retain a genuine directed lower for the denominator on each cell (sech factors concern placement only, not this shape Jacobian). For the upper A−E side let B=cosh((P+Q)/2) and C=cosh(D/2); maximize the score envelope
 B(2c²−1)−(4c³−3c), 1≤c≤C.
Use B−1 for B≤9/4, otherwise clip c*=(B+sqrt(B²+9))/6 to [1,C]. Replacing B,C by their directed highs is monotone for this maximum; bound all square roots and the cubic evaluation outwards. For the lower A−E side retain the established positive E−A envelope cosh(3D/2)−cosh D. Use the minimum of the two independent one-mode beta bounds
 J1≤2/15+(1−e^(−2D))/10,
 J1≤J1(0)−(e^(−2D)/2)J2(0)=π(1/16−e^(−2D)/64).
Both right sides increase in D. The first follows from the tangent square-root inequality about m=1, the second from tangent about m=0.

Sum 168 directed radial slabs (steps 1/20 on [0,6], 1/4 on [6,12], 1/2 on [12,24]) and 18² angular boxes. All exponentials use 24-digit positive integer bounds at lattice spacing 1/512 and Taylor-controlled base, all operators use exact rational outward direction. No floating quadrature error is used. The proof/normalization of the owner remains the same as k2.

## Analytic rim r>24, and recomposition

Use sinhc z≥e^z/(1+2z), which follows from e^(2z)≥1+2z. Thus the inverse shape denominator is at most e^(−r)(1+2r)² because α+β+ζ=r and each deficit is ≤r. The exterior multiplied by the three sinh numerators is at most e^(−2r+D/2)/8. Upper A−E is (L²/8)exp((P+Q)/2+D) and upper E−A is 5/4 times this envelope. Since D≤r, the product of these bounds, ignoring the 5/4 on the second side, is at most (1/16)r²(1+2r)²e^(−r). Integrate the full angular area t∈[0,1], ω∈[0,π/2], use J1≤π/16, and sum the three polynomial Gamma tails exactly. This covers all actual relative shapes beyond the mesh without an ideal-placement restriction.

To recompose whole R_E−R_A, use this direct finite k1, scale the preceding certified k2 shape bound and k3..6 one-sided Haar bounds by the same independent .817, and retain the proven k≥7 remainder unchanged. Assign the k0 A upper from the actual total positive A mass after reserving only known A1..6 lowers, not their prior upper ceilings. Use the strongest directed lower where the earlier independent whole mode remains better. No claim of a definite mode1 or total sign.

The exact replay (approximately 24 seconds at nice +17) displays signed k1 diagnostic endpoints −.017759255455727416 and .004916603747216195. Recomposition gives the whole actual strict interval (−.194192,.013849), with diagnostics −.19419182774487517 and .01384891283078121. The global sign remains unresolved.
