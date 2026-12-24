# Rational half-moment cuts through degrees seven and eight need at least d+3 switches

Let t₁<⋯<t_n be switches in (0,1) of a binary sign function, oriented to end positive. Zero moments through degree d are equivalent to
  Σ_j (−1)^(n−j) t_j^k=1/2,  k=1,…,d+1,
by integration by parts. For n=d+2 put A(z)=∏_(positive jump sign)(1−t_j z), and B over negative jump signs. Formal logarithms give A/B=√(1−z)+O(z^n). Thus A²−(1−z)B² is divisible by z^n. Reverse to the monic polynomials a(t),b(t) with their respective switch roots.

For n=9 the reversed identity reads a²−t(t−1)b²=L(t) with L affine and degrees (5,4). Let t=(w+2+w⁻¹)/4 and F=a(t)+(w−w⁻¹)b(t)/4. Then F(w)F(1/w)=L(t). If the highest and lowest Laurent exponents of F are M and m, the coefficient at exponent M−m in that norm is the product of two nonzero extremal coefficients and cannot cancel. As L(t) has order at most 1 in w, M−m≤1. The monic factors give a nonzero top coefficient at w⁵; hence F=α(w⁵+ρw⁴) for rational ρ. Adding its reciprocal forces the rational splitting of C₅(u)+ρC₄(u) if all a roots are rational: u=w+w⁻¹=4t−2, C₅=u⁵−5u³+5u, C₄=u⁴−4u²+2.

For n=10 the reversed identity is t a²−(t−1)b²=L(t), degrees (5,5). Put t=(z+z⁻¹)²/4 and F=(z+z⁻¹)a(t)/2+(z−z⁻¹)b(t)/2. Its reciprocal norm has order at most 2. F is odd in z with nonzero top coefficient at z¹¹. Thus F=α(z¹¹+ρz⁹), and adding reciprocals and dividing by z+z⁻¹ gives rational splitting of F₅(u)+ρF₄(u), u=z²+z⁻²=4t−2. Here F_j is the quotient (z^(2j+1)+z^−(2j+1))/(z+z⁻¹), satisfying F₀=1,F₁=u−1 and F_j=u F_(j−1)−F_(j−2).

We now prove impossibility by exact local splitting identities at 3. A primitive polynomial over Z₃ that splits into rational linear factors reduces to the product of their individually primitive factors, up to a unit (Gauss content). Integral roots give their finite reductions; roots of negative valuation give constant units in the affine polynomial, equivalently infinity in the homogeneous reduction. If k factors have roots all congruent to r, evaluation at r is divisible by 3^k, and derivative evaluation by 3^(k−1), even in the presence of other primitive factors.

For n=9, if ord₃ρ<0, multiplication by 1/ρ yields primitive reduction C₄, which is degree four with no F₃ zeros (its value is always 2). Otherwise the monic polynomial takes the values u−ρ in F₃, so all five rational roots must reduce to a common r=ρ. Comparing the cubic coefficient with (u−r)^5 forces r=±1. At that integer r the polynomial is r−ρ, so ρ≡r mod 3⁵. Its derivative is −5−4rρ≡−9 mod 3⁵, contrary to necessary divisibility by 3⁴.

For n=10 the F₄ and F₅ values at u=0,1,−1 mod 3 are respectively (1,0,1) and (2,1,1). For integral ρ: residue zero gives no root; residue one allows only root zero but the cubic coefficient is −5 mod 3; residue −1 allows only root −1 but the quartic coefficient −2 disagrees with quartic coefficient 5 of (u+1)^5. For ord₃ρ<0, set σ=1/ρ. The primitive reduction of F₄+σF₅ is (u−1)^4. Four rational roots therefore reduce to 1 and one to infinity. The value at 1 is σ, so ord₃σ≥4. The derivative at 1 is −3−2σ, of valuation one, contrary to necessary divisibility by 3³.

Thus neither case admits rational switches at n=d+2. The d+1 switch uniqueness/no-go is independent, so lower bounds are 10 switches at d=7 and 11 at d=8. No attainable rational optimum is claimed. The proof is a forced local splitting contradiction after the exact moment-to-Laurent reduction, not a modulus scan or a test of isolated parameter candidates.

Run `python check_rational_cut_local_obstruction.py` for the exact companion-polynomial and forced local identities. See [the physical moment criterion](SOURCE_MOMENT_CUTS.md) for the normalization and what these switch bounds imply.
