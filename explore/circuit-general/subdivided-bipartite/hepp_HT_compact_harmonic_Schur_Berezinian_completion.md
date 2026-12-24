# Harmonic Schur data and a finite Berezinian completion on flat compact gauge orbits

Work on the same compact flat complex torus × S¹. Let H be the finite harmonic space with inclusion i and projection p, Π=ip, and let P be the cutoff-removed Green homotopy on nonzero modes. Thus QP+PQ=I−Π, P²=0, P i=p P=0. Interpret perturbation series coefficientwise (the earlier analytic bounds provide these coefficients in the tested smooth flat sector). This is a finite harmonic-space completion of the source Ward variation, not a physical zero-mode integration or anomaly assertion.

## Exact Schur/homological data, including curved sources

For D=Q+V and C=D², write R=(I+PV)^(-1), S=(I+VP)^(-1), L=RP=PS. Define
i_V=R i,  p_V=p S,  h_V=p V R i.
These are the Schur transfer maps using the contracting homotopy P, not an inverse of the nilpotent differential on its complement. Direct multiplication gives p_V i_V=I, L²=0, p_V L=L i_V=0, and
D i_V=i_V h_V+L C i_V,
p_V D=h_V p_V+p_V C L,
D L+L D=I−i_V p_V+L C L,
h_V²=p_V C i_V.
For example use i_V=i−P V i_V, insert QP=I−Π−PQ and QV=C−V²−VQ, then multiply by R. The right-map identity is analogous; composing the two identities across D² gives the h_V² formula because L² and the mixed side terms vanish. Thus for C=0 this is a complex on H and a genuine transferred differential. For generic C there is no nilpotent harmonic differential unless the projected curvature itself happens to vanish.

## Flat-orbit finite Jacobian

Fix a base connection D0 and a smooth even formal gauge map U with D=U^(-1)D0 U. Denote the base transfer projection and differential by p_0,h_0. The finite even matrix
A_U=p_0 U i_V : H→H
is formally invertible near U=I (there p_0 i_0=I), and maps transferred harmonic coordinates to the base coordinates. For flat D0,D it intertwines h_0 A_U=A_U h_V. Write F=U^(-1) dot U and use dot V=[D,F]. Differentiating i_V gives dot i_V=−L[D,F]i_V. For C=0 the homotopy identity implies
dot A_U=A_U(p_V F i_V)+h_0 X+X h_V,  X=p_0 U L F i_V odd.
Indeed the two ±F i_V terms cancel upon differentiating U i_V, and p_0 U D=h_0 p_0 U. After multiplication by A_U^(-1), the last two terms are an anticommutator with h_V and have zero finite supertrace. Therefore
d log Ber(A_U)=Str_H(p_V F i_V)=Str(RΠS F).
The last expression is exactly the negative of the surviving compact heat defect in the flat bulk wheel variation (whose H_L limit is Π). Consequently W(V)+κ log Ber(A_U) is constant along the flat gauge orbit at these coefficient orders. In particular for a gauge transform of bare Q, take p_0=p and h_0=0; invertibility of A_U then also proves h_V=0. This is a basis transport factor, not the determinant of h_V (which can be identically zero).

## Independent cubic torus Fourier check

Take the flat scalar example with pure gauge U=e^G, V=dG, where the three distinct primitive modes in G are g_p,g_q,f_r with p,q orthogonal of equal norm, r=−p−q, Qg_p=e^(ipx)dbar z, Qg_q=e^(iqt)dt and f_r=e^(irx). Use normalized Fourier modes and let Δ=det(v_p,v_q) for the contractions of P. The finite matrix is A_U=p e^G(I+P QG)^(-1)i. Its first-order harmonic matrix at any of these nonzero modes vanishes. Consequently the distinct-label cubic of log Ber A_U is just the finite supertrace of its cubic matrix part. The G³ term is scalar exterior identity (supertrace zero); the G²P QG term has only one wedge/contraction pair (supertrace zero); the term with three P QG factors ends in a harmonic-output P and is zero. Only G(P QG)^2 remains. In units of Δ its six ordered terms, indexed by rightmost and second derivative primitive modes (p,q), (p,r), (q,p), (q,r), (r,p), (r,q), give respectively 1/2,1,1/2,1,1/2,1/2. They follow from v_(p+q)=(v_p+v_q)/2 and the two-dimensional scalar-minus-one-form trace, summing to 4. Hence the finite correction is +4κΔ, exactly opposite to the nonzero −4κΔ wheel gauge variation in hepp_HT_compact_torus_harmonic_projection_gauge_defect.md. This calculation uses the gauge derivative in the f_r label and the corresponding cross coefficient in g_p,g_q.

## What survives for curved orbit transport

For a curved base C0=D0², set C=U^(-1)C0U and retain the same formally invertible A_U. It is no longer a chain intertwiner. With X defined above, put
Z=h_0 A_U−A_U h_V=p_0 U L C i_V−p_0 C0 L_0 U i_V,
Y=p_0 C0 L_0 U L F i_V−p_0 U L C L F i_V+p_0 U L F L C i_V.
The exact differentiation is
dot A_U=A_U(p_V F i_V)+h_0 X+X h_V+Y,
using the curved homotopy identities in the first section. Therefore
d log Ber(A_U)=Str_H(p_V F i_V)+Str_H(A_U^(-1)Y+A_U^(-1)Z A_U^(-1)X).
The additional finite-rank terms are curvature terms (C0 is the pulled curvature), not another bare harmonic defect. Adding this transport Berezinian removes the bare harmonic term but in general alters the curvature response by these explicit finite corrections; it does not make a generic curved effective differential square to zero or guarantee gauge invariance. Nothing here replaces a physical treatment of residual harmonic fields or implies anomaly cancellation in other sectors.
