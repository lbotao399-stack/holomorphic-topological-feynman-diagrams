# All-degree holomorphic transfer of the H2 serial gadget

Take H=2,T=1 and the calibrated serial branch 0→x→w→p, each of three successive segments replaced by two parallel two-edge short arms. Use the fixed all-forward primitive order, relative blocks and real orientation of the signed serial-triple packet. This branch has 8 internal vertices and 12 edges and is a scalar residual. The earlier constant singlet is one special case of an explicit **holomorphic** transfer of arbitrary internal holomorphic polynomials. In particular high-degree nonsinglets do not vanish; they obstruct the naive balanced singlet product for a nontrivial core.

For six centered **linear** arm factors, let ε_prod be the product of the three ordered pair alternations. For any polynomial F(z_x,z_w), let

    𝒯 = ∂_(x,1) ∂_(w,2) − ∂_(x,2) ∂_(w,1).

Then the normalized two-terminal transfer is exactly

    ℋ(F)(z_p) =
      4π^23 ε_prod ∫_(a,b,c>0,a+b+c=1) (abc)^(1/2)
                    (𝒯 F)(a z_p,(a+b) z_p) da db.

There is no dependence on u_p or bar z_p. Thus a homogeneous internal degree k transfers to a holomorphic degree k−8 polynomial, with zero below degree eight. The integral is just finite polynomial Dirichlet moments. For instance the ordered linear test x₁w₂ transfers to +8π^24/105; its SU(2)-singlet difference transfers to +16π^24/105. This reproduces the separately established constant projector and retains all higher nonsinglet sectors instead of projecting them away.

## Direct determinant Wick computation, absolute before the Dirichlet identity

After conditional centered short-arm extraction each doubled segment is the effective form −2π^6 u_e i_(v_e)ω /|p_e|^6, with its internal signs as previously audited. The three-segment pure internal wedge then gives +det(v₁,v₂,v_p) times the top factors at fixed real-conversion convention; in increment coordinates p₁=x,p₂=w−x,p₃=p−w, the three-edge exterior determinant has sign +. The physical prefactor after the two remaining volume blocks is −128π^18, before the radial denominators. The exact raw-orientation replay of the original twelve edges and independent one-long-arm wedge sign check fix both signs. Schwinger denominators Γ(3)^3=8 and 5D Gaussian mass π^5 give front factor −16π^23.

Use inverse effective rates s_i, write S=Σs_i and (a,b,c)=s_i/S. Conditional on p, the independent increment means are (a p,b p), and the two-increment complex covariance is C=S(diag(a,b)−(a,b)^T(a,b)). In particular det C=S²abc. The Gaussian mass determinant is π^5 S^5(abc)^(5/2), and reciprocal rate densities supply S^−12 (abc)^−4 with Jacobian S². In the determinant replace v₃ by v_p; the means of v₁ and v₂ are parallel to v_p and disappear. If their two centered factors pair with one another in Wick, that term is zero (same-helicity pairings vanish and a top-top pairing repeats the same exterior direction). Otherwise Gaussian integration by parts twice supplies the **exact factor det C**: the two determinant slots paired to the same increment give an alternating derivative of commuting directions and vanish; the two orderings of distinct increments give C₁₁C₂₂−C₁₂C₂₁. The associated top derivative factor is 1/4, since v_top=u/2 and the real top covariance is half the complex covariance.

Write Z=z_p, U=u_p, R=|p|², and `L_X=bar Z₁ ∂_(x,2)−bar Z₂ ∂_(x,1)`, likewise L_W. The remaining polynomial before the S-integral is the conditional expectation of the second derivative operator on u₁u₂u₃ F. Directly it is the sum

    (1/2)abc (U^4−3 S U²/2) (𝒯 F)(aZ,(a+b)Z)
      +(1/4)(U²−S/2)
          [a(c−b)L_X+c(a−b)L_W]F(aZ,(a+b)Z).

For clarity the first term comes from v_p's top component and the two antiholomorphic derivatives; E[u₁u₂u₃]=abc(U³−3SU/2). The second comes from v_p's barred components and one top derivative: E[u₁(u₃−u₂)]=a(c−b)(U²−S/2), and analogously in the other slot. All holo polynomials are replaced by their conditional means after the derivatives; same-helicity centered contractions are zero. This shows that only S^0 and S^1 can occur for **any** source degree, not merely for a low-degree perturbation.

After det C the positive scalar rate weight is `S^−3(abc)^−1/2 exp(−R/S)dS da db`. Its two S-moments are R^−2 and R^−1 respectively, and all remaining shape monomials are independently absolutely integrable. Define M_T and M_L by integrating the two polynomial brackets against (abc)^−1/2, so M_T uses abc𝒯F and M_L uses the bracket with L_X,L_W. The resulting transfer is −16π^23 times

    (1/2)(U^4/R²−3U²/(2R)) M_T
      +(1/4)(U²/R²−1/(2R)) M_L.

To simplify, use A=a and T=a+b as independent simplex coordinates. At evaluation on (A Z,T Z), |Z|²𝒯F=∂_A(L_W F)−∂_T(L_X F). The weight √(abc) vanishes on every boundary face. Its A derivative is (abc)^−1/2 c(b−a)/2 and T derivative is (abc)^−1/2 a(c−b)/2. Exact Dirichlet integration by parts therefore gives M_L=2|Z|² M_T. Substitution using R=U²+|Z|² cancels every endpoint angular factor; the bracket equals −M_T/4. This proves the boxed holomorphic operator, including its exact constant and sign.

## Arbitrary centered arm source factors and uniform transfer

Decompose the branch source into products of homogeneous polynomials P,Q on the two centered variables of each segment and a polynomial F on x,w. Choose paired short-arm heat widths equal (the joint global limit permits this): even degrees vanish identically by the midpoint symmetry, including degree zero. For odd degrees m,n on a pair, replace its product by the centered-linear operator with additional holomorphic polynomial

    [ (∂_1 P)(p_e)(∂_2 Q)(p_e)−(∂_2 P)(p_e)(∂_1 Q)(p_e) ]
       / [m n 2^(m+n−2)].

Multiply those three displacement polynomials into F before applying 𝒯 (use p_e=x,w−x,p−w with p held fixed). This follows from the same centered short-arm conditional covariance, with positive reciprocal shape moments ∫_0^1(α−1/2)^(m−1)dα=1/(m 2^(m−1)). It is an exact generating rule for all internal holomorphic polynomials, not just the cubic reduction. After reduction the remaining degree m_F is k−6, so the operator lowers total internal degree by exactly eight and has zero value for k<8.

This also proves the needed finite-width bound for gluing: each finite centered-arm shape weight is nonnegative and bounded by its uncut moment profile, because the rates only restrict the α interval and the effective rate λ, and odd-source moments use an even power of α−1/2. Each effective double-arm segment density is bounded by the uncut λ² density. Apply these bounds after doing the determinant-Wick antisymmetrization, which is an algebraic identity at each fixed rate. The two displayed S-integrands have polynomial degrees in p of m_F+2 and m_F respectively and their moments therefore bound the scalar by C|p|^(m_F−2)=C|p|^(k−8), uniformly in all positive widths of the chosen matched pairs and in p≠0. Dominated convergence follows directly from the positive shape and S majorant. The short-arm simplification here is a conditional Wick rate computation: after finite short rates the Gaussian expectation is performed first at fixed core coordinates; no exchange of an unregularized nonsinglet position tail is required.

## Entire unprojected graph gluing, and explicit failure of the naive projection

Use the same semidefinite Gaussian core-cutoff argument proved for the constant gadget (network covariance bounded by the min/max of tree rates), now with this complete branch transfer. For an arbitrary polynomial test of total global holomorphic degree, expand in the branch-coordinate product grading. If a branch degree k<8 is present, remove that branch first with other widths positive: its uniform |p|^(k−8) bound is at worst |p|^−2 for nonzero centered parity, locally integrable in R^5, and its conditional limit is zero. For all degrees ≥8, the width-uniform polynomial growth and boundedness near collapsed terminal differences permit simultaneous conditional integration at fixed remaining widths; the core Gaussian cutoff controls infinity. The exact limit is now a **holomorphic** polynomial of the core coordinates, of total degree HL_core, since each attached branch consumes eight degrees. The whole exterior contact is the core tensor applied to this polynomial. Primitive convention: core edges first, gadget edges grouped after; each gadget anti-top internal block degree 24 is even, so there is no extra relative sign. All overlapping pair placements of the earlier theorem are valid. This is full unprojected tensor gluing **via transfer operators**, not naive multiplication by just the degree-eight constant or independent singlet projection.

Explicit leading nonsinglet (six centered linears with all pair epsilons +): F=z_(x,1) z_(w,1) z_(w,2) gives 𝒯F=z_(w,1). The Dirichlet moment of a+b is 2/3 under density √abc, with total integral 2π/105. Thus it transfers to `+16π^24 z_(p,1)/315`. More generally the degree-nine internal branch tensor is exactly the displayed first transvectant followed by beta moments; all its outputs are rank-one holomorphic sources.

For a concrete nontrivial whole graph, start with theta223 in the calibrated orientation with core linear product z_(x,1) z_(w,2) z_(b,1) z_(c,2) and value +128π^(27/2)/15. Attach one serial gadget from 0 to the core vertex x. Use the above degree-nine branch test and the degree-three core product with z_(x,1) deleted. The full critical graph has L=6, and the gadget restores exactly that deleted core factor, giving

    Λ = +2048 π^(75/2)/4725.

Its independently projected gadget-singlet source is zero (odd degree nine), so naive extension of the earlier singlet-only product to arbitrary sources predicts zero and is explicitly wrong. The refined holomorphic transfer gives the nonzero ordered exterior value, with no supplied graph/color weight. The separate exact direct-Dirichlet replay checks the physical constant, all-degree operator on representative polynomials, and this rank-one counterexample.