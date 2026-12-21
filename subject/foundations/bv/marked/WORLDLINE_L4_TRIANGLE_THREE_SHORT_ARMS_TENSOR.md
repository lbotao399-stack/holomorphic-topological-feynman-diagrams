# A third exact four-loop class: triangle core with three short added arms

Take the connected simple V=6,E=9 graph with triangle 0,y,x; two extra two-edge paths 0→a→y and 0→b→y, and one extra path 0→c→x. In the previous enumeration it is the rep 01 02 03 04 05 12 14 15 23, with degrees (2,2,2,3,4,5). It is neither the hub graph nor the crossed-arm graph. Set H=T=1, block order (y,x,a,b,c), edge order [y,x,y−x,a,y−a,b,y−b,c,x−c], and the same primitive, Ω and real volume conventions as before. Define A=z_a−z_y/2, B=z_b−z_y/2, C=z_c−z_x/2. The entire exterior quartic tensor is specified by the following two exact values:
     
    Λ(A B C z_y) = −2i π^(19/2)/15,
    Λ(A B C z_x) = +4i π^(19/2)/45 .
     
All remaining monomials in the independent centered coordinates (z_y,z_x,A,B,C) vanish unless they are these two. This establishes a genuinely different nonzero four-loop contact and its full tensor.

## Tensor restriction and convergence of arm reduction

Use matched widths and a compact bump invariant under the three bivalent increment interchanges. The existing graph theorem allows this choice without changing the contact. The interchange of either pair of oriented edge increments has primitive wedge sign − and holomorphic-top sign −, but real orientation sign −. It therefore forces each centered internal coordinate A,B,C to occur to odd degree. Total degree four then requires their product times one remaining core linear factor, so the two tests above determine everything. The two paths to y can additionally be exchanged without a sign constraint on this sector.

Integrate first the three short internal arms at a compact core cutoff. Each is the already established short-arm covariance with one centered holomorphic insertion: it gives −(4π/|p|) v_top(p) for its endpoint displacement p (y,y,x respectively). Centering has no effect on this result because the constant unmarked determinant integral is odd under the increment interchange. Each removed large internal cutoff differentiated by the compact Ward identity costs O(R^−1), using the raw two-edge shell bound with one linear insertion; the other fully extracted arm kernels are bounded O(1) by the determinant gain. Uniform core domination at this stage holds even for absolute raw coefficients: the compact core is a single triangle, whose bare full shell has degree zero, but the core factor z_y or z_x contributes positive degree one. Its proper shell clusters are forests. Thus the three inner cutoff removals are uniform in all widths. Then remove a large cutoff in x at bounded y. The marked x-cutoff contribution uses raw two-edge shell degree at most zero after the lone core linear test, and its cutoff derivative gives O(R^−1); the remaining direct edge r_y^−2 is locally integrable in y. All added scalar factors are bounded by their angular form uniformly. For the hub-differentiated term y stays away from zero; the extracted x-pair determinant gives a factor vanishing at x=0 and x=y, restoring integrability there, and at infinity bounds |ℓ(x)|≤C|y||x| give dyadic size O(R^−1) even with the z_x test. Thus the massless hub Ward integral is absolute and is the canonical critical contact by the general theorem.

## One exact Feynman parameter, both components

Write r=|y| and
     
    ℓ(x)=Δ(x,y)=(u_y bar z_x−bar z_y u_x)/2.
     
After removing the three added arms, their product without extraction signs is (4π)^3 u_y² u_x/(8r² |x|). The core pair x,y−x contributes the residual −ℓ(x) times its two radials; thus the two x radial powers after inserting the c-arm scalar are |x|^−4|y−x|^−3. The three added-arm minus extraction signs and the core pair minus give plus together. The direct edge leaves radial r^−3 and the one-form i_vω_y. At fixed y use
     
    1/(|x|⁴ |y−x|³)
      = Γ(7/2)/(Γ(2)Γ(3/2)) ∫₀¹ t(1−t)^(1/2)
            [|x−(1−t)y|²+t(1−t)r²]^(-7/2) dt.
     
The centered perpendicular second moment integral is π^(3/2)/(2Γ(7/2))·[t(1−t)r²]^−1. Consequently the full transverse moment is 2π/r², and its moment with an additional factor λ=1−t is one third of that, from the residual beta density (1−t)^−1/2. The shifted mean is λy and ℓ(y)=0. In the shifted integral ℓ pairs with u_x by coefficient −bar z_y/2 and with z_x by coefficient u_y. Direct expansion gives
     
    ∫ ℓ(x)u_x z_y/(|x|⁴|y−x|³) d³x = −π |z_y|²/r²,
    ∫ ℓ(x)u_x z_x/(|x|⁴|y−x|³) d³x
       = (2π/(3r²))(u_y²−|z_y|²/2).
     
Only centered second moments survive: the first expression pairs ℓ with u_x, and for the second the two terms pair ℓ with one factor while the other supplies λy. Each integral is absolute by the cutoff estimate above, so Feynman parameter interchange is legitimate. Multiplying u_y² from the two hub paths and averaging over hub directions turns the first into −2πr²/15 and the second into +4πr²/45, since E[u_y²|z_y|²]/r⁴=2/15 and E[u_y⁴]/r⁴=1/5.

## Full phase and coefficient

Immediately after d'χ the oriented anti wedge is positive at the formal top-direction check: d'χ∧i_vω_y contributes d'χ(v), each short path contributes one extraction minus, and there are four. The Ward sign is + for deg Ω=5; moving d'χ across Ω and the nine primitive minus signs cancel. Real block conversion is (−2i)^5=−32i and radial ∫χ'=-1 leaves +i. The remaining common factors are 32 Γ(3/2)^9, (4π)^3/8 from three short arms, 1/2 from d'χ(v)=rχ'/2, and 4π from hub sphere area. Their product times the respective angular constants produces the two displayed signed values. The radial powers cancel precisely at degree four. The separate audit ht-contact-L4-triangle-three-short-arms-exact-exterior-check-2026-12-21.js checks anti-wedge sign and rational factors with integer arithmetic.

This result involves the ordered exterior Leibniz sum only; it does not identify an external weighted gauge-theory graph or any entry-10 reduction.