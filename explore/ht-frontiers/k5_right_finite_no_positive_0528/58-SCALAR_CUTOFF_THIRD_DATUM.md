# Orientation-integrated third datum: exact jet reduction

Use the physical, phase-free normalized scalar cutoff F(a)=I_{+,a}/I_+, and fixed near-right shape with two distinct positive cutoff endpoints c_1<c_2. On c_1<a<c_2 the derivative is exactly -F'(a)=a²(c_2-a)^(3/2)G_2(a)/I_+, with G_2 positive analytic, since the other lobe is inactive on that interval. Thus the scalar-only endpoint log slope
    K_2=lim_{a↑c_2} ∂_a log[-F'(a)/(a²(c_2-a)^(3/2))]
       = ∂_tau log G_2(c_2)
is identifiable noiselessly from the scalar profile. It analytically extends as a labeled branch to the symmetric critical source, despite the two-active exclusive interval collapsing there. No orientation-resolved observable is used.

At the symmetric right point let T=∂_gamma+r_c'(pi/4)∂_r, the common tangent of the two analytic cutoff endpoints. In labeled coordinates the determinant for (mean cutoff, signed half cutoff split, K_2) has magnitude chi² kappa |T K_2|, with chi,kappa already strictly positive directed constants. [The directed jet replay](59-SCALAR_CUTOFF_SHAPE_INVERSE.md) proves that T K_2 is strictly positive.

The exact derivative target requires finite angular and boost jets. At fixed tau and fixed shape use the actual azimuth coordinate x centered at its local moving maximum, and write
    U=M-d x²+u3 x³+u4 x⁴+..., d>0,
    carrier A=A0+A1 x+A2 x²+...,
so A2 is the quadratic Taylor coefficient, not the second derivative itself. In the analytic angular Morse coordinate y satisfying U=M-y² and x'(0)>0, series reversion gives x=a1 y+a2 y²+a3 y³+... with
    a1=d^(-1/2),
    a2=u3/(2d²),
    a3=u4/(2d^(5/2))+5u3²/(8d^(7/2)).
Set B0=A0 a1 and B2=3A0 a3+3A1 a1 a2+A2 a1³, the even angular carrier coefficients of A(x(y))x'(y). Direct integration over |y|<sqrt(M) gives H=(4/3)B0+(4/15)B2 M+O(M²), with per-lobe radial measure tau² H M_+^(3/2)d tau. For M=(c-tau)D(tau), G=H D^(3/2), and at tau=c,
    ∂_tau log G = ∂_tau log B0 + M_tau B2/(5 B0) + 3 M_tautau/(4 M_tau).
All tau derivatives follow the moving maximizer. In particular M_tautau=U_tautau-U_tautheta²/U_thetatheta. The tangent T differentiates the full displayed formula at tau=c=0, where T c=0. This isolates the mixed jet and avoids numerical subtraction of nearly equal scalar masses.

Why simple scalar ratios lack a known third derivative: the leading one-lobe normalized retention is the universal Beta tail; the common G(0) cancels, so that leading law contains the two endpoints only. The raw normalized singular coefficients can be divided by c_j², but the ratio of these stripped residues is exactly G_2(c_2)/G_1(c_1), equal to one all along e=0 by tip exchange. Its tangent derivative at the reference therefore vanishes; a mixed e×opening derivative or nonleading scalar slope as above is needed. This does not affect the independently proved orientation-resolved inverse.

## Exact elementary carrier reduction and reflection audit
Equal legs suffice for the common tangent derivative T. For general equal-leg opening gamma the spectator coefficients, with its source numerator excluded as in the pinned carrier, are
    F_n=r^n/(1-r²)^2 [Σ_{k=0}^n cos((2k−n)gamma)+2 Re(e^(in gamma) a/(1-a))],
    a=r² exp(2i gamma), n=0,1,2.
Indeed expand the product of the two disk Poisson Fourier series; the convolution sum partitions into k<0, 0≤k≤n, k>n, with conjugate geometric tails. This recovers the frozen rational right coefficients at gamma=pi/4. In the standard folded Haar normalization the spectator is K=F0(2+cos2alpha)/8−F1 cos(theta) cos(alpha)/2+F2 cos2theta/8, alpha=2 atan(sqrt(tau)). Thus K_tau|0=−F0+F1 cos(theta). No angular quadrature is necessary for the targeted local carrier derivatives.

Let phi_M=theta−gamma, phi_F=theta+gamma, d_i=1+r²−2r cos(phi_i), and B_F=2r sin(phi_F)/d_F>0 in the pinned chart. At tau=0 the physical carrier A in dI_+=tau² A [U]_+ d tau dtheta, up to a source-only factor, obeys L=log A=log K0−(5/2)log(d_Md_F)+2log B_F, whence A1/A0=L_theta and A2/A0=(L_thetatheta+L_theta²)/2. At fixed theta its exact boost derivative is
    L_tau = -6 + (-F0+F1 cos(theta))/K0
       -(5/4)Σ_i [8r cos(phi_i)d_i−16r² sin²(phi_i)]/d_i²
       -8r cos(phi_F)/d_F+(8/3)B_F².
Derivation: sin³(alpha)dalpha/dtau=8tau/(1+tau)^4; the O(tau) derivative of each D_{i,+}D_{i,−} is 8r cos(phi_i)d_i−16r² sin²(phi_i); the physical far gap g=atanh(2 sqrt(tau) B_F(z)/(1+tau)), z=(1−tau)/(1+tau), contributes the remaining -2−8r cos(phi_F)/d_F+8B_F²/3. Along the moving maximizer add L_theta theta_tau. Source-only normalization is independent of theta and tau and does not affect these expressions.

No fourth angular derivative of the carrier is needed for K_2 itself; the fourth-order angular jet belongs to the SCORE, through u4. A theta-center derivative in T naturally requires its next angular jet. Reflection of the branch changes the signs of both A1 and a2 but not their product, and preserves both A2 and a3, so it doubles rather than cancels B2. Likewise the exact phase-free angle-integrated carrier on the partner chart gives the same ratio. The directed determinant check uses joint score jets, not a sharper cap threshold or a new full Haar run.
