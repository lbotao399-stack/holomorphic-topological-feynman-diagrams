# First exact off-parallel H2 angular gluing and finite beta closure

Use H=2,T=1 and the fixed ordered exterior convention. A scalar piece P is the calibrated one-then-two short-path piece: one two-edge path on 0→x through a, and two paths on x→y through increments b,c, with internal blocks (x,a,b,c) and edges [a,x−a,b,y−x−b,c,y−x−c]. For a balanced centered source A_i B_1 C_2 z_(x,e), its transfer is −(32π^11/15)κ_i M_(3−i,e)(y), where κ_1=−1, κ_2=+1 and M_(m,e)(p)=[u_p² δ_(m,e)+2 bar z_(p,m)z_(p,e)]/|p|². This is the nonconstant angular scalar previously distinguished from a holomorphic transfer.

## Exact off-parallel four-loop graph

Take a direct edge 0→y, then a base P between 0,y, then a second copy P' **between 0 and the base midpoint x**, not between 0,y. All interior vertices of the pieces are distinct, except the expressly shared terminal x. In the ordered product, put the direct edge first, all six base-piece edges next, and the six attached-piece edges last. Relative blocks y, base internals, attached internals fix the phase. The attached piece has scalar residual and an even 12-dimensional internal anti/top block, so there is no new extraction sign. The graph is simple and critical with 10 vertices in total (N=9 relative to the origin), E=13 and L=4. It is inequivalent to two parallel pieces on 0,y: its only edge directly connecting two non-bivalent vertices joins degrees (3,3), whereas the parallel graph's unique such edge joins degrees (3,5). Thus this is a genuinely different terminal difference even though the degree multisets agree.

Choose base source A₁B₁C₂ z_(x,1), and attached source A'_2 B'_1 C'_2 z_(w,2) where w is its own midpoint. Each isolated bare-edge closure would be zero (respective off-diagonal scalar responses), but the oriented **nested** whole graph has exact value

    +16384 π^(49/2)/1575.

To compute it, the attached source transfers at its actual terminal x to −(64π^11/15)bar z_(x,1) z_(x,2)/|x|². For the base transfer let U=u_y,u=u_x, Z=z_y and Δ₂=(U bar z_(x,2)−u bar Z₂)/2. With the inserted x-dependent angular factor and base centered source, its final y scalar is −1024π^20/15 times

    J(y)= ∫_(R^5)
          (U−u) Δ₂(x,y) |z_(x,1)|² z_(x,2)
                 / [|x|^5 |y−x|^6] dx .

The base substep before insertion is the already normalized +16π^9 × the corresponding radial determinant integral (first color index i=1). The new factor follows by the actual attachment transfer, not by separately averaging a local diagonal or off-diagonal source.

Let τ=B/(A+B) for the two rates and C=A+B. Conditional on y, the x mean is τy, top variance 1/(2C) and complex covariance 1/C. The color-one expectation τ²|Z₁|²+1/C is independent of the determinant and color-two/top sector, whose expectation is [(1−τ)U²+τ|Z₂|²/2]/(2C). Rate indices are 5/2 and 3. The four terms are all independently convergent and give the exact conditional output

    J(y) = (π²/3)[
       (16/105) |Z₁|² U²/R²
      +(16/35)  |Z₁|² |Z₂|²/R²
      +(4/35)   U²/R
      +(8/105)  |Z₂|²/R ],             R=|y|².

The beta factors are B(3,3/2), B(4,1/2)/2, B(2,5/2), and B(3,3/2)/2, respectively. In particular this is a real nonnegative pointwise master, nonconstant, not a square of a same-terminal moment. Uniform S⁴ averages are E[|Z₁|²U²/R²]=2/35, E[|Z₁|²|Z₂|²/R²]=4/35, E[U²/R]=1/5, E[|Z₂|²/R]=2/5, so E[J]=4π²/105. The direct projective hub factor −4π^(5/2) then gives the stated positive signed normalization. It is exactly 5/4 of the analogous same-terminal parallel value on the earlier balanced off-diagonal pair, an explicit distinction between terminal placements.

## Controlled conditional limiting argument

At finite heat widths the attached conditional scalar is uniformly bounded in x for its degree-four centered source, and converges pointwise off x=0 to the displayed off-diagonal. This uses its separately convergent midpoint beta channels, with restricted short-arm shapes bounded by the complete profiles. At fixed outer widths, eliminate the attached piece with a semidefinite cutoff on the other positions, using the general Laplacian-mass projective convergence. Next treat the resulting insertion on the **actual** x p-variable: its inverse |x|² is included in the positive rate count 5/2, not evaluated at y. At fixed y≠0 the scalar x integral above is absolutely convergent: bounded angular factors, inverse square behavior at x=0 and at q=y−x=0 after the determinant, and at infinity the determinant gives one extra inverse radius so shell powers are summable. Equivalently the four Gaussian Wick channels have the explicit finite beta integrals above. Their uniform scale bounds are degree zero in y, so the final hub Gaussian cutoff is legitimate at y=0. This comparison uses independent widths and the ordered unweighted exterior sum only.

## Finite closure for many distinct local terminal pairs

The same construction permits m balanced P channels attached between 0,x, n between x,y, and k between 0,y, before closing the base piece by its direct hub edge; all new interiors are disjoint. These are three actual terminal differences, not three symbols for one averaged direction. On the centered balanced source sector, every channel at x or q=y−x is a numerator quadratic M times |its difference|^−2. Let P_m(x) and Q_n(q) be the products of these numerator polynomials, and include the scalar signed prefactors separately. The base conditional integral is then, for its chosen midpoint index e and determinant color d,

    ∫ (U−u)Δ_d(x,y) z_(x,e) P_m(x) Q_n(y−x)
          /[ |x|^(3+2m) |y−x|^(6+2n) ] d^5x.

The k hub channels multiply its output at y before the sphere moment. This is a finite exact closure on any such list of angular channels: positive rate indices are a=m+3/2 and b=n+3. Given τ=B/(A+B), Gaussian x has mean τy, q mean (1−τ)y, and its centered q covariance uses the opposite x fluctuation. Conditional Wick terms group by ℓ pairs, and the overall scale integral has gamma index m+n+2−ℓ>0 since total polynomial degree in x and q is at most 2(m+n)+3. The raw shape exponents left after the scale integration are τ^(ℓ−m)(1−τ)^(ℓ−n−3/2). They are improved as follows: represent Δ in x to see at least 2m+2 original x slots, or Δ=−Δ_d(q,y) to see at least 2n+2 original q slots. At most 2ℓ of these slots can be contracted, so the fixed-ℓ polynomial carries at least τ^max(0,2m+2−2ℓ) and (1−τ)^max(0,2n+2−2ℓ). These factors hold simultaneously because the two algebraic determinant representations are equal and both statements are divisibility of that fixed-ℓ polynomial. Thus each grouped shape is a finite beta sum with exponents greater than −1 at both endpoints, and any remaining hub angular factor is evaluated exactly by normalized sphere Wick moments. This finite closure does not assume commutation or transfer trace independence between different differences; conditional x and q use the same fluctuation with opposite signs. It is an exact all-m,n,k rule on this balanced angular gluing sector, not a full unprojected high-degree source evaluation for unrestricted graphs.

The separate exact replay checks all fixed off-parallel Gaussian coefficients, beta factors, sphere moments, direct-edge phase, and the 5/4 ratio. No marked-graph weighting or physical-action coefficient is included.