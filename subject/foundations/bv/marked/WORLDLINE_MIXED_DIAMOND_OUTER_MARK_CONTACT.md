# Diamond with outer marked edge: a smooth nonzero critical contact beyond polygons

In the same dt-left convention as the polygon packet, take H=T=1 and the graph K4 minus edge CD, with hubs A,B and tips C,D. Mark the outer edge AC. In coordinates A=0, C=x, B=y, D=w, use the unmarked directed separations y, y−x, w, y−w, in that order. Thus y is the nonbridge shared edge AB. Take real relative block orientation (x,y,w), with block (Re z,Im z,u), and use all three holomorphic tops first, then the marked derivative, then the unmarked forms in that order. Set v(p)=(bar z_p,u_p/2), ω=dbar z∧du, Δ(p,q)=det(v(p),v(q)), R_t(r)=γ(3/2,r²/(4t))/(Γ(3/2)r³). As before P_t=−Γ(3/2)R_t i_vω and d'P_t=−π^(3/2)G_t^(3)ω.

## Exterior coefficient

After ω_x is filled, the first two unmarked forms use dy only and give +Δ(y,y−x)ω_y. The remaining two are reduced modulo dy, and the fourth uses −dw, giving −Δ(w,y−w)ω_w. Real-volume conversion for the three hol/anti-top blocks is (−2i)³=8i; the five propagator signs contribute minus. Thus the exact coefficient, before graph/vertex/color factors, is

    (iπ^(7/2)/2) G_a(x) R_b(|y|) R_c(|y−x|) R_d(|w|) R_e(|y−w|)
                  Δ(y,y−x) Δ(w,y−w).

The sign can be checked independently by taking formal vectors e1,e2,e1,e2 in the four unmarked slots: after the x and y blocks are filled their coefficient is dbar form order [dy_u,−dy_bar, dw_u,+dw_bar], giving +ω_y and −ω_w. The two determinant signs are also explicit in real components:
    Δ(y,y−x)=(u_y bar z_x−bar z_y u_x)/2,
    Δ(w,y−w)=(u_y bar z_w−bar z_y u_w)/2.
Changing edge orientations or exterior order is not suppressed.

## Smooth test can see a nonzero finite and ratio-dependent contact

Let χ be any smooth compact bump on (x,y,w) equal to 1 near their common origin. Test this physical kernel with the ordinary degree-two smooth polynomial germ χ z_x z_w. Let all five widths be ε times fixed positive numbers (a,b,c,d,e). The common rescaling (x,y,w)=√ε(X,Y,W) produces exactly exponent zero: the heat kernel and four radial factors cost ε^(-15/2), the two determinants supply ε², z_x z_w gives ε, and the measure supplies ε^(9/2). So the fixed-ratio contact is the full uncut integral at the fixed widths.

Passage to the limit is absolute for this test. The two determinants are bounded by C|y||x| and C|y||w|, respectively. Uniformly in y, the w integral with the additional |w| from the test, after extracting |y|, is bounded by the L⁴ norm of |w|²R_d(|w|) times the L^(4/3) norm of R_e; both are finite at positive fixed widths. In the region |y|>2(1+|x|), R_b(y) R_c(y−x) ≤C|y|^(−6), and the remaining y bound is C|y|^(−4), integrable in R³. On the complement all fixed-width R factors left in y are bounded with polynomially growing volume and powers in x, dominated by G_a(x). Thus dominated convergence also shows independence from the choice of χ.

For fixed y, the x and w integrals decouple; they nevertheless share their full upstream y dependence, and the y integration cannot be dropped. The two conditional positive scalar weights are
    f_y(x)=G_a(x)R_c(|y−x|),
    h_y(w)=R_d(|w|)R_e(|y−w|).
For such an axially symmetric weight q_y with a finite second moment, perpendicular second moments equal A_q(y)>0, and its unnormalized second moment matrix is A_q(y) I+B_q(y) y yᵀ. This follows from the actual SO(2) invariance fixing y (and full SO(3) at y=0); A is the integral of the square of any unit perpendicular component. In complex coordinates it gives integral of bar z_x z_x =2A+B|z_y|², and integral of u_x z_x=B u_y z_y. Therefore the two conditional determinant integrals on z_x or z_w are respectively u_y A_f(y) and u_y A_h(y). All B terms cancel on each integration separately. The finite exact coefficient is

    (iπ^(7/2)/2) ∫_{R³} R_b(|y|) u_y² A_f(y) A_h(y) d³y .

Dividing by the displayed fixed exterior phase, this is strictly positive. With a,c,d,e held fixed it strictly decreases with the lower width b on the nonbridge edge, because R_b is strictly decreasing off zero and A_f,A_h are strictly positive. A fully smooth, compactly supported spectator thus has an actual finite regulator-ratio-dependent contact, unlike the undecorated polygons of the same H. It is not an example manufactured from a non-Taylor germ.

## Mechanism and limits

Under common holomorphic rotation the new numerator carries weight −2, but it is even under common top reflection, being a product of two determinants. This allows holomorphic degree-two Taylor terms. It is not legitimate to impose the polygon's single-determinant parity selection rule here. More strongly, the explicit Gaussian and path second moments show that the allowed Taylor term really contributes, not merely that the selection rule permits it. For compact invariant tests of degree zero or one the common charge alone forces exact zero at every width; this does not extend to all smooth tests. The ratio dependence occurs on a shared nonbridge edge, not on a bridge spectator factor. This result is for one mark in one explicit graph. It does not claim noncancellation for an externally supplied sum of marks, or identify this diamond with any entry-10/contraction chart.