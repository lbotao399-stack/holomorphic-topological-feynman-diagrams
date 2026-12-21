# Square sixth continuum: exact even-zeta scalar expansion and positive individual links

The square continuum coefficient divided by π is exactly
133/972+(65/729)log4 + Σ_{j≥0} c_j(ζ(8+2j)−1),
c_j=∫₀¹ (1−z)z^(4+j)(5−36z+42z²) U_j(2z−1) dz.
All c_j are rational and readily computed by the Chebyshev recurrence. The first three are c₀=5/84, c₁=11/105, c₂=505/5544. This is a geometrically convergent exact all-link sum, not a finite elementary reduction. Moreover **every individual circle link is strictly positive**, a strengthening of the prior total sign proof that had allowed signed higher links.

Derivation. With z=1−x the m≥2 radial formula from the earlier square sixth note is m⁻⁸∫(1−z)z⁴(5−36z+42z²) / P(z,m⁻²) dz, where P(z,u)=1−2z(2z−1)u+z²u². Use P⁻¹=Σ z^j U_j(2z−1)u^j and the separate elementary m=1 expression. The j coefficients follow by integrating powers, using ∫(1−z)z^k dz=1/[(k+1)(k+2)]. For a sharp bound, |5−36z+42z²|≤11 and |U_j(2z−1)|≤j+1 imply
|c_j|≤11(j+1)/[(j+5)(j+6)]≤11/16
(the last follows from j²−5j+14>0). Thus the total even-zeta tail is strictly geometric with explicit bound obtained from ζ(s)−1≤(1+2/(s−1))2^−s.

For each m≥2 put u=m⁻²≤1/4. Keeping the three positive coefficient terms and summing the absolute tail gives
m⁸(link) ≥ c₀+c₁u+c₂u²−(11/16)u³/(1−u) ≥ 5/84−11/768 >0.
At m=1 positivity is elementary. In particular the complete square ρ⁶ coefficient, including lattice +1, is strictly greater than 1+π[133/972+(65/729)log4] (all other links add positive corrections). The even-zeta series also gives the exact per-mode large m asymptotic m⁻⁸[c₀+c₁m⁻²+c₂m⁻⁴+O(m⁻⁶)] with an immediately explicit remainder constant.
