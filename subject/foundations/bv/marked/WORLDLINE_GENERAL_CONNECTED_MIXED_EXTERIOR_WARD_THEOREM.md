# General mixed exterior Ward cutoff theorem, with proper-cluster induction

## Statement and scope

Fix H≥1, T=1, d=2H+1, and a finite connected graph G with v vertices, e labeled oriented edges, no self-loops, and cycle rank L=e−v+1. Parallel edges are permitted. Choose one vertex as origin, use the other v−1 vertex vectors in R^d, and let p_e be the corresponding oriented edge differences. In a fixed wedge order set
     
    B_t = wedge_e p_e^*(−Γ(d/2) R_(t_e)(|p|) i_(v(p)) ω),  
    ω = dbar z₁∧...∧dbar z_H∧du,  v(p)=(bar z₁,...,bar z_H,u/2),
    R_t(r)=γ(d/2,r²/(4t))/(Γ(d/2)r^d).
     
Here t_e>0, and d' is the anti-holomorphic/top differential. The assertion concerns exactly this ordered undecorated exterior current and its exterior Leibniz derivative: no extra propagator derivatives, vertices behaving as singular functions, gauge-theoretic graph weights, or arbitrary pre-ear regulator substitutions are included.

(1) For every such connected graph, B_t has a unique distributional limit B₀ as all t_e independently tend to zero, even when ratios diverge. There is a uniform finite-order bound on every compact support set for all positive widths. For v≥2, negative or zero margin (v−1)−HL forces the exterior product to vanish identically. The trivial one-vertex graph is the empty product.

(2) In the one-mark critical degree eH+1=(H+1)(v−1), equivalently v−1=HL+1, prepend Ω, the fixed ordered holomorphic tops in the v−1 independent vertex blocks. Then Ω∧d'B_t tends to a point-supported distribution at the full collision; exactly the holomorphic order-HL delta derivatives are allowed. For odd L the whole exterior sum is zero. For each smooth compact bump equal to one near the origin, the ordinary jointly dilated compact cutoff with fixed positive widths yields the same contact on degree-HL holomorphic tests; changing to an arbitrary varying cutoff geometry is not asserted. This gives existence, localization, and selection rules, not universal even-loop nonvanishing.

## Primitive facts and graph-slot margin

A coefficient of one pulled-back primitive is bounded by C|p_e|^(−2H). All its spatial derivatives on any edge-separated compact region are uniformly bounded for all t_e>0, and converge there in C^M for every fixed M as t_e→0. This follows by differentiating R_t, using the bounded incomplete gamma and bounded powers of s times exp(−s). Under scaling of vertex variables by λ>0, each coefficient is λ^(−2H) times the corresponding coefficient with t_e/λ² in rescaled variables. Under common holomorphic phase the contraction coefficients are bar z of charge −1 or the real u/2 of charge zero, holding the exterior differential basis fixed.

Put N=v−1 and q=N−HL. The total anti/top degree is eH=HN+HL. If q<0 this exceeds (H+1)N, so the wedge is zero. If q=0 it is anti/top degree (H+1)N and also annihilated by contraction with the common anti/top Euler vector
     
    Eul=Σ_j (Σ_k bar z_(j,k) ∂_(bar z_(j,k)) +(u_j/2) ∂_(u_j)).
     
The reason is that on every oriented edge Eul pushes to v(p_e), and contraction of i_vω twice by v is zero. Away from the origin Eul is nonzero, so it cannot annihilate a nonzero anti-top form; by smoothness at positive widths the form vanishes everywhere. These arguments apply individually to every connected cluster in relative cluster coordinates. The trivial one-vertex graph without edges is instead just the unit factor on a zero-dimensional coordinate space, taken as an induction base (its degree-zero wedge poses no contradiction).

If q>0, the coefficient expansion for the whole graph has charge −k with k≥HL: the e edge ω's supply eH anti-holomorphic slots initially, and at most HN survive in the relative anti-holomorphic differential basis. At least eH−HN=HL contractions were therefore bar-z. Each coefficient is a sum of finitely many such phase modes. With the appropriate internal vertex variables the identical statement applies separately to any connected cluster and its own HL-cluster.

## Induction supplying uniform unit-shell bounds across all proper clusters

Induct on the vertex count, using the trivial one-vertex factor as above. The inductive conclusion includes convergence, and on each compact coordinate set K a bound
     
    |⟨(any coefficient of B_t),φ⟩| ≤ C_K ||φ||_(C^M)
     
for every smooth test supported in K, uniformly in all positive widths. The integer M may depend on the finite graph and K; no optimized order is needed.

On a fixed annulus 1/2≤|coordinates|≤2, choose a configuration q₀ and take its graph of exactly vanishing edges. Every connected component of this vanishing-edge graph has all its vertices at the same position. Therefore each component is strictly smaller than G: if the zero-edge graph connected all vertices, every vertex vector would coincide with the root's, contradicting the annulus condition. Choose each component's own anchor and its internal vertex differences as independent coordinates, keeping the other component-anchor positions as additional independent coordinates (omit the global-root anchor). This is an invertible triangular relative-coordinate change of absolute determinant one in each scalar coordinate, after harmless reordering. The edges within each component use only that component's internal differences. The remaining edges are nonzero at q₀, hence uniformly separated from zero in a small product-coordinate neighborhood. Two vertices not linked by vanishing-edge paths may have equal positions; this is harmless because the graph only supplies a kernel for actual edges.

Regrouping the fixed exterior coefficient expansion in these coordinates gives a finite signed sum of products of coefficient currents of the pairwise disjoint internal connected cluster graphs, times a smooth multiplier from the nonzero edges and the coordinate-chart test. This is not a transverse-product assumption in a common set of variables: the cluster factors live in independent variable blocks and their product is an ordinary tensor product. The smooth multipliers have uniformly bounded derivatives of every prescribed finite order and converge in those derivatives as the external widths vanish. If one cluster wedge is identically zero by the slot/Euler margin, such a chart contribution is identically zero; one can regroup the full wedge before coefficient extraction.

The inductive bound controls each cluster tensor product by at most the sum of its distributional derivative orders: successively apply the bounds in independent blocks and commute differentiation with the earlier pairings, first at positive widths where these are ordinary smooth integrals. Integration in the compact anchor-position blocks preserves the estimate. Convergence jointly for all widths is also elementary from these bounds. Freeze the external smooth multiplier at its C^M limit (error bounded by uniform product order). Approximate the remaining fixed compact smooth coefficient test in C^M by finite sums of separated smooth tests over the internal cluster and anchor blocks. Such approximation may be obtained with Fourier polynomials on a product of boxes containing the support in its interior and then with separate smooth cutoffs supported in the chart boxes; smooth compact extension by zero and Fourier convergence in C^M supply it. Each finite separated pairing is a product of individually convergent pairings; the uniform order bound sends the approximation error to zero. Smaller product neighborhoods, a finite cover of the annulus, and a compact smooth partition of unity yield one uniform unit-shell bound and convergence. Different overlaps or nested cluster scales are not assumed disjoint: the chart partition handles overlaps, and the smaller-component hypotheses already include all nested collapses at arbitrary relative rates.

## Full collision: radial dyadic plus phase estimates

Use smooth radial dyadic shells, rescale each shell with original size ρ≤1 to the unit annulus, and apply the annular bound just proved. The bare coefficient integral contributes
     
    ρ^[dN−2He] = ρ^[N−2HL].
     
For a fixed coefficient mode, common phase on the full shell is measure-preserving and the shell cutoff is invariant. Thus its pairing with the global Taylor polynomial of the test through degree HL−1 is exactly zero at any widths. Subtract that polynomial before rescaling; the resulting test on the unit annulus has C^M norm at most Cρ^(HL) times a finite C^(M+HL) seminorm of the original test. This follows by Taylor remainder estimates for derivative order ≤HL and the additional powers ρ^j for higher derivatives; for L=0 no subtraction is necessary. The uniform rescaled-width estimate is consequently O(ρ^[N−HL])=O(ρ^q), summable when q>0. Terms farther from the origin are covered by the same local chart proof at fixed scales. For each individual dyadic shell convergence was proved above and the total summable majorant permits dominated summation uniformly over all shrinking ratios. This proves the claimed distributional limit and compact finite-order bounds for the graph; it closes the induction. No hidden requirement on the ratios or on overlapping forests was introduced.

## Tangential closure, contact order and top reflection

Now impose critical degree eH+1=(H+1)N. At positive widths i_Eul B_t=0, and it remains zero distributionally. The exact full-form pullbacks of B_t under common dilation and phase are λ^(−He) B_(t/λ²) and exp(−iHeθ)B_t respectively. The derivative in the dilation generator D and phase generator J thus gives L_D B₀=−He B₀, L_J B₀=−iHe B₀. Since Eul=(D+iJ)/2, Cartan in the anti/top variables gives i_Eul d'B₀=0. Though written for differential forms, this is an identity of first-order operators with smooth coefficients and therefore holds for distributional forms. Off the full collision Eul has a locally invertible component and d'B₀ is anti-top, so d'B₀=0 there including every proper cluster stratum. Hence Ω∧d'B₀ is supported at the origin.

The top density Ω∧d'B₀ has dilation pullback exponent HN−He=−HL and common holomorphic phase weight −HL. Point support gives a finite combination of delta derivatives; dilation picks order HL and phase restricts to pure holomorphic derivatives (each holomorphic derivative contributes weight −1, anti-holomorphic +1, and top 0, and the order is already HL). Simultaneous top reflection sends every primitive to its negative, and preserves Ω. A pure holomorphic derivative of δ as an oriented top density transforms under this reflection by (−1)^N from the real orientation. The actual top form transforms by (−1)^e, so for odd L=e−N these signs conflict and the distribution is zero. This argument concerns the oriented exterior sum including its Leibniz signs; it makes no statement about unsigned sums or individual marks.

Distributional convergence immediately shows that compact-bump pairings depend only on the local order-HL holomorphic Taylor term. Changing the bump away from the full collision has no effect. The critical holomorphic Taylor monomial times a jointly dilated compact bump with widths fixed is exactly the same integral after coordinate scaling as a fixed bump with widths t_e/λ², hence converges to the computed local contact. The earlier diamond and theta examples are independently evaluated nonzero even-loop instances.

The statement does not establish the value of general even-loop contact tensors, ratio independence of individual marked integrals, or regulator independence once the edge kernels, singular exterior multipliers, or graph weights are changed.
Concrete checks: [critical two-loop theta arm classification](WORLDLINE_GENERAL_CRITICAL_MIXED_THETA_CONTACT.md), [a proper bicyclic subface](WORLDLINE_MIXED_THETA333_H3_ORIENTATION_AUDIT.md), and [a nonzero full quartic contact tensor](WORLDLINE_MIXED_THETA223_COMPLETE_QUARTIC_TENSOR.md).
