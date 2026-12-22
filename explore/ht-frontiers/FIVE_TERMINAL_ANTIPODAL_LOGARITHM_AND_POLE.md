# Odd antipodal integer-beta cancellation: the next row and an actual N5 logarithm

Use the boundary-origin antipodal geometry of [the antipodal boundary calculation](HEIGHT_TREE_ANTIPODAL_BOUNDARY_DIVERGENCE.md), with antipodal endpoints +i and −i and all inactive unmoved pins strictly in the right semicircle. Let z_i=c_i+i s_i with c_i>0 for inactive pins, x_i their shares, X=Σx_i, S=Σs_i x_i, and y=Im Z. Write the Dirichlet parameters at the antipodal endpoints as α_+,α_−, and at inactive pins as α_i. Then
t_±=(1−X ±(y−S))/2,
T=1−q=y²+r², r=Σ c_i x_i.
Let d∈{0,1,2} count direct pins among the antipodal endpoints, A=Σ_inactive α_i, β=(1+A)/2. The radial W-density is
f(T)=B T^(β−1)[1+κ √T+O(T)],
with B>0 from the leading formula in the preceding note and
κ = Beta((A+1)/2,1/2)/Beta(A/2,1/2)
× Σ_{i inactive} α_i[(1−d)+(α_−−α_+)s_i]/(A c_i).
Indeed the linear term of the two active powers, relative to their values at the midpoint, is (1−d)X+(α_+−α_−)y+(α_−−α_+)S. The odd y term cancels when the two signs of y are added. Conditional on r, the vector c_i x_i/r is exactly Dirichlet at the leading angular weight, with means α_i/A. Conditional on T, the leading angular moment of r is √T times the beta ratio shown. The quadratic remainder is O(T) uniformly on the compact angular shares. The same chart gives analytic expansion in √T to all orders, so substitution and a finite number of differentiated primitive estimates are valid.

## How the next row enters the actual odd Wick sum

For N=2k+1 the normalized √σ C_N is assembled from ε^p ∂_σ^p of the signed Wick terms G_p, with ε=1+σ and the six-term/four-term pattern replaced by the general exact formula of [the odd-terminal Wick formula](HEIGHT_TREE_ALL_ODD_INTERIOR_CANCELLATION.md). For a radial density component a T^(b−1) with b<k+1/2, its earliest normalized half/pole coefficient, in the sheet √σ continued from positive σ, is
a c_k Beta(b,k+1/2−b) (b−k)_k/(1/2)_k
at ε^(b−k−1/2).
This is the derivative/Vandermonde formula of the previous boundary note; it applies to each density monomial separately even when another leading density term is also present. The Taylor corrections of a single such component advance by integer powers in ε, since the angular multiplier is analytic in (T,ε) after extracting T^(b−1). Thus for integer β the earliest row from B T^(β−1) cancels by (β−k)_k=0; its next term is one full power later, so the first possible intermediate half-step is wholly supplied by b=β+1/2 with a=Bκ. Whenever b<k+1/2 and κ≠0 this term is nonzero (b is half-integral) and has integer leading exponent. The physical ℓ=−σ and auxiliary √σ are analytic nonzero locally, so they do not remove it.

The unique allowed integer-β resonance with b=k+1/2 is N5,k=2,d=0. Then the b-component in each undifferentiated Wick term has a logarithm, by scaling ∫ T^(k−1/2)[ε+(1−ε)T]^−(k+1/2)dT or simply subtracting its large-argument 1/t tail. The coefficient, after removing the common √σ phase, is −c_j Bκ. For p≥1 multiplication by ε^p after p ε-derivatives makes this leading logarithm bounded (the log times analytic coefficient not constant differs by O(ε log ε) after the Euler-type differentiations). The p=0 term retains −c_k Bκ log ε. The canceled β=2 component can only contribute a bounded analytic piece or O(√ε) next fractional term, and the density remainder has b≥3 and remains bounded after the same operations. These assertions can equivalently be checked by termwise analytic expansion of the numerator in (T,ε), using the integer resonance for its b-term and the half-integer expansions for neighboring b values. Outer integration away from T=0 is analytic. Therefore a nonzero κ gives a genuine leading logarithmic branch of the actual signed cut, not a claim inferred from a formal vanishing denominator.

## Two exact N5 shapes

Take the remaining two unmoved pins at e^(±iφ), 0<φ<π/2, so all four unmoved pins are distinct. When d=0 or d=2, α_+=α_− and both inactive real parts equal c=cosφ; hence
κ=(1−d) Beta((A+1)/2,1/2)/[c Beta(A/2,1/2)].

* Both antipodal pins subdivided (d=0): A=3, β=2, κ=8/(3π c)>0. The actual normalized √σ C₅ has leading **−(3/4)Bκ log ε+O(1)** after the divergent ε^−1/2 cancellation. The two direct pins e^(±iφ) are distinct, and the original physical prefactor proportional to ℓ is nonzero at σ=−1. Thus the unstripped height-cut coefficient retains a nonzero leading logarithm.
* Both antipodal pins direct (d=2): A=1, β=1, κ=−2/(π c)<0. The canceled leading ε^−3/2 row is followed by b=3/2, giving √σ C₅ ∼ −(Bκ/6) ε^−1. This leading physical pole does not imply the absence of subordinate logarithms or half-powers. Again the physical prefactor is nonzero.

No claim is made for κ=0, for an antipodal pair when zero is interior to a larger convex hull, or about differential rank.
