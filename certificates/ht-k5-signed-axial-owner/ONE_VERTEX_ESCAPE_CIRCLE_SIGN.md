# A strict negative fixed-mode circle limit at a one-vertex escape

Fix two labelled finite points x,y in the Poincare disk, and let the third point z approach one ideal boundary point along an origin ray with Poincare radius r -> 1. For each r, rotate the entire labelled triangle by a common angle about the origin and average on the full circle with the original weights. At every fixed finite integer mode k>=0, the folded regular A-E circular mean is strictly negative for r sufficiently close to one. This is a statement about this one-vertex family and its actual angular weights, not arbitrary interior shapes, multiple escapes, or the whole Haar integral.

We may choose the reference angle so that z lies on the positive axial ray at angle zero. Write epsilon=1-r, R=log[(1+r)/(1-r)]. The prephase folded integrand used below is

    F_r(phi)= product_j [(P0 P3)^(5/4) P5]_j
             * sum_i sqrt(cosh t_i) f_k(D_i) [A_i-E_i],
    f_k(D)=exp(D/2) J_k(exp(-2D)),

where D_i is the true side opposite i, and A_i=cosh X_i cosh(s_j-s_l), E_i=cosh(3(s_j-s_l)/2) with X_i=s_i-(s_j+s_l)/2. The original folded amplitude differs by common positive factors, including sqrt(2)/3 and the true phase exp[-(k+1)L_true]. The phase is constant along each common rotation and does not affect the sign. The stated formula retains the original mark: restoring (P0P3) power one at the mark instead of 5/4 multiplies by sqrt(2) sqrt(cosh t_i). Every P5 remains in the original physical weight.

## Uniformly discard the subleading angular poles

Expand the four A and two E terms at a fixed mark into positive Poisson monomials with their original signed coefficients. The centered powers at site j become d_j=1 at the mark and d_j=5/4 otherwise. As before, an axial tilt exp(ell_j s_j) gives powers (d_j-ell_j/2,d_j+ell_j/2,1) for (P0,P3,P5).

For an escaping unmarked site the total exponent is S=7/2 and every single exponent p is at most 2. The opposite true side of this mark contains the escaping site, so f_k(D_i)=O(e^(R/2))=O(epsilon^(-1/2)), by J_k(m)<=J_k(0) and the triangle inequality with the other endpoint finite. For an escaping marked site the total is S=3, the largest exponent is 3/2, and f_k uses the fixed side joining x,y and is bounded.

Take fixed small disjoint angular arcs around the three possible alignments of z with one ideal anchor. On an arc around one pole, the non-aligned Poisson factors of z are O(epsilon), while the one aligned factor is bounded by C epsilon/(epsilon^2+phi^2), in the local arc coordinate phi. This follows from |1-r exp(i phi)|^2=epsilon^2+4r sin^2(phi/2). Every fixed-site factor is uniformly bounded under rotation. Thus the angular mass of this profile monomial on the arc is O(epsilon^(S-2p+1)) for p>1/2, O(epsilon^S (1+|log epsilon|)) for p=1/2, and O(epsilon^S) for p<1/2. Away from the aligned arcs the whole product is O(epsilon^S). These estimates include the original fixed site normalization constants; signed sums are bounded by the sum of these positive majorants. After multiplying the appropriate f_k bound, the only terms not forced to zero are the escaping unmarked exponent p=2 at either axial anchor. The third anchor exponent is one, so it has no surviving peak.

## Exact rescaled axial-peak coefficient

At the positive axial peak put phi=epsilon u. For fixed u, direct disk Poisson formulas give
    P0(z) ~ epsilon/4,
    P3(z) ~ epsilon^(-1)/(1+u^2),
    P5(z) ~ epsilon/2.
The surviving escaping product from the symmetric profile and the positive axial tilt is therefore
    (P0P3)^(5/4) P5 exp(3s_z/2)
      = P0^(1/2) P3^2 P5
      ~ epsilon^(-1/2) (1+u^2)^(-2)/4.

Write a=s_x, b=s_y, t_x,t_y for the finite Fermi coordinates at the positive alignment, and W_x,W_y for their exact fixed symmetric profiles (P0P3)^(5/4)P5 at that angle. For mark x, the surviving A-E tilt coefficient, after removing exp(3s_z/2), is
    (1/4) exp(-a-b/2) - (1/2) exp(-3b/2).
It comes from the exponents -X_x+(s_z-s_y) and +(3/2)(s_z-s_y), respectively. For mark y it is the same expression with a,b exchanged. The remaining factors at the finite sites converge to W_x W_y and their own marked sqrt(cosh t_x) or sqrt(cosh t_y), exactly as in the common folded carrier.

The true side opposite x joins y to the escaping z, and is unchanged by rotation. At alignment,
    cosh D_x=cosh t_y cosh(R-b).
Hence exp(D_x/2)/exp(R/2) -> sqrt(cosh t_y) exp(-b/2), and the original J_k(exp(-2D_x)) -> J_k(0)>0 by the positive beta integral. The opposite side for mark y is analogous. In particular both marks share the positive finite factor W_x W_y sqrt(cosh t_x cosh t_y) J_k(0), with their own differing exp(-b/2) or exp(-a/2) retained. Using exp(R/2)~sqrt(2/epsilon), their sum has the exact local limit

    epsilon F_r(epsilon u) -> C_+/(1+u^2)^2,

where
    C_+ = (sqrt(2)/4) W_x W_y sqrt(cosh t_x cosh t_y) J_k(0)
          * (1/4) [2 exp(-a-b) - 2 exp(-2a) - 2 exp(-2b)] < 0.

The sign is strict since exp(-2a)+exp(-2b)>=2 exp(-a-b). The signed coefficient includes the actual distinct true side J factors and the actual finite point powers, not a uniform angular score approximation.

For uniformity on the rescaled arc, extend the rescaled integrand by zero beyond the fixed original arc. The p=2 terms are each dominated by C/(1+u^2)^2 on the entire growing domain using the same lower bound on the anchor denominator and the uniform O(epsilon^-1/2) true-side estimate. This integrable majorant gives the pointwise-limit integral. The subleading terms have already been shown to vanish in absolute integral. Because the normalized orientation measure is dphi/(2 pi) and the integral of (1+u^2)^(-2) is pi/2, the positive axial arc contributes C_+/4 to the limiting unphased mean.

Reflect axial coordinates in the opposite axial arc, exchanging P0 and P3. The identical computation there gives C_-/4 with a,b replaced by their sign-reversed coordinates at that alignment and with their own positive finite profiles; the same bracket is strictly negative. The two axial arc limits sum and all remaining angular contributions vanish. This gives a strictly negative finite limit for the unphased mean, and reinstating the common positive actual phase proves negativity for each sufficiently large r. The necessary r threshold may depend on x,y and the fixed mode; no uniform threshold in k or any simultaneous escape is inferred.
