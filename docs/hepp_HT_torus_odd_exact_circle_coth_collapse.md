# Exact collapse of the circle sum at each spatial lattice point
For the oriented flat-torus odd bulk of the shape note, keep h=1/ρ>0 and spatial constants A=q(l+(1,1)), B=q(l+(0,1)), C=q(l)>0 at u≠v. Set
F_h(x)=x²/[(x²+A)(x²+B)((x−h)²+C)((x+h)²+C)].
Cancel x² when B=0. Define c=√C, G_h(D)=(C−D+h²)²+4Dh² (also equals (D−C+h²)²+4Ch²), and put
Ψ_h(D)=[−(√D/2)coth(π√D/h)+(h²+C+D)coth(π c/h)/(4c)]/G_h(D).
At D=0 set √D coth(π√D/h)=h/π, its removable limit. Then exactly
h Σ_(m≥1) F_h(mh) = π[Ψ_h(A)−Ψ_h(B)]/(B−A).
For A=B use −π Ψ_h′(A). Thus the full infinite circle sum collapses to real coth and divided differences; only the two-dimensional spatial lattice remains. This can support independent interval calculations for broad radius windows without retaining larger numbers of circle modes. There is no physical-anomaly assertion.

Proof. First take A,B>0 distinct. The simple upper poles of F_h are ia, ib, h+ic, −h+ic. Residue summation of π cot(πz/h) F_h(z) using expanding boxes between the real lattice poles gives
hΣ_(m≥1)F_h(mh)=−πΣ_(upper z) coth(π Im(z)/h) Im Res(F_h,z);
here F_h(0)=0 and the real parts of all upper poles are integer multiples of h, so their cotangents are exactly −i coth. The integrals over the expanding box vanish from O(z^−6) decay and standard bounded cot away from its lattice poles. At ia the imaginary residue is a/[2(B−A) G_h(A)], and at ib it is b/[2(A−B) G_h(B)]. The other two residues satisfy Res at −h+ic =−conj(Res at h+ic), and
Res(F_h,h+ic)= (h+ic)/[8 i h c ((h+ic)^2+A)((h+ic)^2+B)].
Their summed contribution to minus the imaginary residues is
[(h²+C+A)/G_h(A)−(h²+C+B)/G_h(B)]/[4c(B−A)].
Combine these three real coth channels to obtain the formula. The spatial l=(0,−1) permits B→0; the discrete m≥1 sum is continuous as B tends to 0 and the limit of √B coth is h/π. More explicitly, the limiting B channel contains −h/[2 A(C+h²)^2], precisely the omitted half-weight circle m=0 of the algebraically canceled F_h. It is not an extra endpoint/contact. At equal A,B the derivative prescription is just their continuous coalescing limit. These identities respect the original absolute spatial/circle bounds, hence can be summed over l without a change of ordering assumption.
Cold direct comparison of uncollapsed m sums and this formula at several distinct/equal/zero cases is recorded separately when available.
Cold check artifact hepp_HT_torus_odd_exact_circle_coth_cold_replay.json records six cases (including equal poles and either single zero A or B), each compared to a direct uncollapsed cutoff m=100000. The maximum absolute double difference is 2.39e−14; this is a numerical phase/normalization check, not the proof of the exact identity.