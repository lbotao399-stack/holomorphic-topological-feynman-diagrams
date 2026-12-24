# Cross-cluster angular audit and a new four-loop doubled tip-bridge witness

## Audit at separate zero-edge components occupying one spatial cluster

A single angular attachment can join endpoints in distinct connected components of the primitive zero-edge graph even though the endpoints occupy the same position. The decorated-current proof must therefore use equal-position classes, not primitive zero-edge connectivity. Here is a nontrivial critical-core stress test where the distinction matters. Take two disjoint diamonds, each with hubs and two tips; omit one tip from each diamond's pair of hubs plus other tip triangle. Denote these omitted tips O₁,O₂ and the triangles C₁,C₂. Join the diamonds by three distinct edges O₁O₂, one from O₁ to a vertex of C₂, and one from O₂ to a vertex of C₁. This simple core has V=8,E=13,L=6, hence H=T=1 critical. At a configuration where all six triangle vertices coincide at z and the two omitted tips are at distinct other positions, the primitive zero-edge graph consists of two disjoint collapsed triangles. Add a short-arm angular factor connecting any chosen endpoint in C₁ to one in C₂. Near this configuration that factor is not an externally smooth multiplier on the two independent triangle clusters: its denominator vanishes at their shared location.

Choose instead the six coinciding vertices as one spatial cluster. It has N_c=5 relative vectors and E_c=6 primitive edges plus the bounded phase-neutral angular factor. Bare full-cluster shell exponent is 3N_c−2E_c=3 and forced common holomorphic charge is at least E_c−N_c=1, yielding O(ρ^4) after phase projection. On the rescaled unit annulus the equal-position proper subclusters are covered by induction. For example when each triangle collapses but their anchors are separated the angular edge is external and uniformly smooth; then each triangle has raw shell degree zero, gains one phase order, and the two distributions live in independent variable blocks. If instead the auxiliary endpoints remain coincident in a proper chart, keep their shared spatial class as an internal cluster; its size is strictly smaller than six on the annulus and the same margin applies. Finite chart partition covers overlaps and nested rates. Thus this actual angular attachment across **two primitive singular zero-edge components** is controlled, without treating its factor as an external smooth function or imposing a hierarchy of cutoff widths. The argument preserves the earlier C∞ symbol and phase-neutral bounds, and no bare product of two singular distributions in common variables is assumed.

## New simple four-loop graph and a definite quartic

Take the diamond core with hubs 0,y, tips x,w, a direct hub edge, and core arms 0→x→y and 0→w→y. Add two different 2-edge paths from x to w via a and b, with no direct tip edge. This simple graph has V=6,E=9,L=4, and is the prior rep 02 03 04 05 12 13 14 15 23 (degree sequence 2,2,3,3,4,4). Choose vertex blocks (y,x,w,a,b) and ordered edges
     
    [y,x,y−x,w,y−w,a−x,w−a,b−x,w−b].
     
Let q=x−w, A=z_a−(z_x+z_w)/2, B=z_b−(z_x+z_w)/2. On F=A B z_y² the oriented exterior contact has strictly negative imaginary phase and the exact positive-master representation
     
    Λ(F) = −i (4π^(17/2)/15) J,
     
    J=2π∫₀¹ dr/(1+r)² ∫₀¹ dz (1−z)^(3/2)
               [ (4/3)/(1+Br)^2 + (16/21) Br/(1+Br)^3 ],
    Br = z r²/(1−r²).
     
Br is a name for this dimensionless parameter, not the spectator B or the primitive product. This is an exact convergent expression and establishes nonzero without an unverified closed-period reduction.

The graph symmetries narrow the possible full tensor further, without claiming that every allowed component survives: the two independent bivalent reversals force oddness in A and B. Core-tip and core-hub exchanges have even edge characters (two tip paths now), with q changing sign under the former and y under the latter; the centered p=(x+w−y)/2 is fixed by both. Swapping the two added arms gives trivial character. The surviving quartic sector is therefore contained in span of AB z_y², AB z_q², AB z_p², AB(A²+B²), at most four dimensions. This argument does not treat derivative or matrix weights as scalar exterior symmetries.

## Exact sign and master derivation

The two centered short-arm contractions each insert the angular covariance of the generic contraction theorem; their product contributes (iπ²)² (u_q/|q|)². Use the hub-only Ward evaluation on the remaining diamond core. Justification of the cutoffs is particularly simple here: the angular factor is bounded, uniform in the arm symbols, and the established generic contraction proves removing both internal cuts. To remove the core-tip auxiliary cuts, in every internally differentiated x or w shell the raw two-edge core pair yields O(R^−1) before counting the cutoff derivative, as the test z_y² has no x,w factor; the opposite completed determinant arm is bounded by C|y|^−1, and the direct r_y^−2 times z_y² is harmless. On the hub-gradient term y stays separated, and both completed determinant arms are absolutely integrable with no internal powers. The core orientation has raw Ward phase +i from three real block conversions; after ∫χ'=-1 it is −i. Multiplying the arm phase (iπ²)² changes this to +i before the Gaussian integral's sign.

At fixed y set r_y=|y|=1 by homogeneity. Let ℓ(v)=(u_y bar z_v−bar z_y u_v)/2. The core pair numerators are ℓ(x)ℓ(w), the external test is z_y², and the angular weight u_q²/|q|². Use positive Schwinger mixtures on the four pair radials, then t≥0 for 1/|q|². Before the q tilt, the independent per-coordinate x,w Gaussian variances are α,β and their mean difference δy. Let D=1+2t(α+β), κ=δ/D, σ=(α+β)/D, c=2tαβ/D, A_q=α/D, B_q=−β/D. Gaussian Wick then gives
     
    E[ℓ(x)ℓ(w)u_q²] = bar z_y² [c(κ²u_y²+σ)+2A_q B_q]/4 .
     
The |z_y|⁴ sphere mean is 8/15 and its weighted u_y² ratio is 1/7. After extracting αβ/D² the real bracket is
     
    D−3+(2/7)t δ²/D.
     
The t integral includes D^−7/2 exp(−tδ²/D). Its sign becomes exact under the zero-boundary integration by parts
     
    d[t D^-5/2 exp(−tδ²/D)]/dt
       = D^-7/2 exp(−tδ²/D) [5/2−(3/2)D−tδ²/D].
     
Thus in the integrated bracket D can be replaced by 5/3−(2/3)tδ²/D, and the result is −4/3−(8/21)tδ²/D, strictly negative. The integration boundaries vanish at 0 and infinity since D is linear in t with positive slope. All Gaussian interchanges are justified by the earlier absolute core-tip estimates and the bounded original angular factor; after this identity the master is positive, so all further interchanges may also use Tonelli.

With the old inverse heat variables X=s v, Y=s(1−v), t=sτ and z=τK/(1+τK) (K=λ(1−λ)/v+μ(1−μ)/(1−v)), the common-scale integral now uses s ds, not s^(1/2) ds, since the Laplace power t is zero. Integrating it gives (4/3)/(1+Br)^2+(16/21)Br/(1+Br)^3 after taking the negative sign outside. The residual time measure is √[v(1−v)]/M · (1−z)^(3/2) dz dλ dμ dv, where M=(1−v)λ(1−λ)+v μ(1−μ). Introduce ν=(1−v)λ+vμ and r=|λ−μ|√[v(1−v)/(ν(1−ν))]; the Jacobian leaves dν dv dr/[√(ν(1−ν))(1−r²)], doubled for ordering λ≥μ. At fixed r,ν the allowable v interval has length 1−r²ν/(1−ν+r²ν)−r²(1−ν)/(ν+r²(1−ν)). Its ν arcsine integral is π(1−r)/(1+r), by the same elementary rational arcsine integral as before. This yields the displayed J immediately.

For normalization combine (iπ²)² from the two scalar arms, core 2³Γ(3/2)^5, 1/2 from the radial Ward derivative, π³/[4Γ(3/2)^4] from the two Gaussian pair masses and αβ, 1/4 from the displayed Wick contraction, and 32π/15 from sphere measure and mean. The magnitude is 4π^(17/2)/15 as stated. The negative Wick bracket gives the final −i sign. This proof is for the exterior Leibniz sum only and neither identifies entry 10 nor asserts that J requires a new primitive channel.