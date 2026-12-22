# Non-elementarity of the actual transverse K5 differential

Consider the actual mixed spherical norm `J[2122212422]` in the [exact half-edge beta reduction](K5_MIXED_CYCLE_FULL_HALF_EDGE_BETA_ELLIPTIC_REDUCTION.md). With fixed planar sites, its cubic and differential are
\[
Y^2=B\lambda(1-\lambda/\lambda_*)(1-\lambda_*\lambda),
\qquad
\omega=\frac{Y\,d\lambda}{\lambda(1-L\lambda)}.
\]
Assume the nondegenerate physical regime \(B>0\), \(0<\lambda_*<1\), and \(L>0\). The oval lies over \([0,\lambda_*]\), traces the upper sheet forward, and returns on the lower sheet. Both traversals contribute the same sign, so the normalized angular factor is \(\sqrt{2}(\pi B)^{-1}\oint\omega\). We treat the differential itself, not a fixed numerical integral value.

At the unique elliptic infinity, choose \(z=\lambda^{-1/2}\). Then \(\omega=(2\sqrt B/L) z^{-2}(1+O(z^2))\,dz\) after the sign choice of \(z\). It has a genuine double pole with zero residue. At \(\lambda=0\), use \(\sqrt\lambda\) as a local parameter to see that \(\omega\) is regular. The only other possible poles are over \(\lambda=1/L\); they are simple, or regular if that coordinate is a branch root. For \(0<L\le 1\) they do not lie on the oval. At nonbranch preimages \(P_\pm\), the residues are \(-Y(P_\pm)\), with opposite signs.

Suppose a primitive of \(\omega\) were elementary, even after finite algebraic pullback. By Liouville's criterion for algebraic integrals over \(\mathbb C\), on a further finite algebraic extension the pullback is \(df+\sum_i a_i\,d\log g_i\), with \(a_i\in\mathbb C\). Field trace and norm, divided by the degree, give the same form on the elliptic base. Logarithmic differentials have only simple poles. Thus the rational exact part would be the derivative of a meromorphic function with exactly one simple pole, at infinity: any finite pole would create a pole of order at least two in its derivative and could not be canceled by log terms. But genus-one Riemann–Roch gives \(\ell(P)=1\) for a degree-one point \(P\). No such nonconstant function exists. This excludes an elementary primitive on every finite algebraic cover.

This does not address degenerate cubics, arithmetic of any specialized oval value, or a closed evaluation of the **six remaining planar coordinates** of the complete Euclidean graph integral. The complete \(K,E,\Pi\) expression of the conditional angular factor is compatible with this primitive obstruction.

## Regular limiting case \(L=0\)

Keep the cubic smooth and put \(k=\lambda_*+\lambda_*^{-1}>0\). Here \(Y^2=B(\lambda^3-k\lambda^2+\lambda)\) and \(\omega=Y\,d\lambda/\lambda\) has order four at infinity. Subtract its explicit exact leading part:
\[
\omega-\frac{2}{3}\,dY
=\frac{B(2-k\lambda)}{3}\,\frac{d\lambda}{Y}.
\]
The remainder is regular away from infinity and has a nonzero genuine double pole there. Apply the same trace/norm and Riemann–Roch obstruction. Hence also this smooth limiting fiber has no elementary primitive. In the open physical disk domain the other-edge \(B_e=R_iR_j/2\) is positive, so \(L=0\) occurs only on a boundary or degenerate stratum. The argument applies only to the limiting fibers on which the cubic remains smooth, for example when the moving site opposite the half edge goes to the rim and the two half-edge sites remain interior.
