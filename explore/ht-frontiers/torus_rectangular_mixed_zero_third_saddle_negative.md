# Rectangular first-mixed algebraic zero: negative third saddle and linear displacement

Let b_*=(55+2√985)/61 and λ(b)=√(1+1/b). After exact removal of the shorter reciprocal shells, the first mixed shell at fixed Q=diag(1,b_*) satisfies
D−ρ²F_avg−(exact shorter-shell corrections) ∼ T(b_*)/[8λ(b_*)^(3/2)] ·ρ^(7/2)e^(−2πλ(b_*)/ρ) <0,
where the exact third relative saddle coefficient is
T(b)=−[360+855b−538b²+1307b³]/[54b²(b+1)].
This includes the first m2 correction for both unoriented pairs. It is negative for every b>0, since 1307b²−538b+855 has positive leading coefficient and negative discriminant. The result at b_* is a fixed-shape exact algebraic sign witness, not an estimate from sampling values of b.

## Exact calculation and cold checks
The two mixed pairs have distinct (2,1) and repeated-zero (0,1) phase labels, but both have E phase=E[V phase]=E[center phase]=0, as already proved. Thus the third universal saddle formula of the nonaxis (1,3) coefficient-zero result applies to both, together with its simple-pole m2 correction. In that formula use τ=1/ξ and κ=2πλ(b); equivalently scale each center by λ and each variance by λ², and then use κ=2π. In the first pair orthonormal frame a=(2√b,b−1)/√(b+1), b_source=(√b,b)/√(b+1), d=((b−1)/√b,−2)/√(b+1). In the opposite pair choose active source b=(√b,b)/√(b+1), passive a=(0,√(b+1)), d=(−√(b+1)/√b,0).

Replay `torus_rectangular_mixed_third_saddle_replay.cjs` evaluates exact rational phase polynomials after eliminating radicals by transverse parity. Details for audit: orthonormal x components are √b times integer label divided by √(b+1), y components are affine in b divided by √(b+1), and the reduced d components are divided by √(b(b+1)) and √(b+1), respectively. The scaled center λ c has coordinates (integer label, transverse numerator/√b), and scaled variance λ²V=V_x+V_y/b. For a multiplier jet with odd y total degree only the mixed numerator d_x I_y+d_y I_x survives, so its extra 1/√b combines with the odd number of transverse centers to give rational powers. Even y degrees use the other two quadratic numerator pieces. Thus all coefficients have denominator dividing b³(b+1), and polynomial numerator degree ≤7 by the cubic-variance and at-most-cubic center Taylor terms. Eight exact interpolation nodes suffice. The replay returns numerator −20b/3−95b²/6+269b³/27−1307b⁴/54, all powers of 2π cancel. Cold lower-order check replacing the third operator by its second counterpart recovers exactly the previous S_mix numerator b²·20/9+b³·440/27−b⁴·244/27 in the same denominator b³(b+1), including m2. This checks orientation, radical factors and Poisson normalization independently.

## Uniform detuning near the zero
Near fixed b_*≈1.93 no axial multiple ties this first mixed action; the two unit axes are strictly shorter and are removed in full, and all other reciprocal shells remain at a strict gap. Uniform differentiated saddle expansion at the two retained mixed pairs therefore gives
[after subtraction]/[(π/(4√λ(b)))ρ^(5/2)e^(−2πλ(b)/ρ)]
= S_mix(b)+ρ T(b)/(2πλ(b))+O_C¹(ρ²).
The uniform justification is the same compact-simplex analytic residue proof as before, one more term, with exact integer phases and the already controlled Abel center and perpendicular massless-lateral detour. Since S_mix′(b_*)<0 and T(b_*)<0, there is exactly one simple correction zero near b_* for small ρ, displaced toward smaller aspect:
b_crit=b_*−[T(b_*)/(2π λ(b_*) S_mix′(b_*))]ρ+O(ρ²).
The correction is positive below and negative above this shifted zero in a sufficiently small fixed shape interval. This is a same-shell prefactor-zero detuning, not a logarithmic competing-shell crossover or a zero of D itself.
