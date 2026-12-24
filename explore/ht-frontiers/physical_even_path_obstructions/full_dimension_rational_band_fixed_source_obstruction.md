# One further genuine width at fixed source: full-dimensional positive band, all even path counts

For every even m≥2 in the strict signed single-return (8+m)-loop graph family, one may assign one fixed holomorphic source and integrate over a positive **full-dimensional** band domain in the 2m+1 original widths (old return c and both widths of each new path), keeping the ordinary algebraic-dlog no-go for the actual moving-w primitive. The band restricts only one explicit smooth combination of the widths to a nonzero finite interval; all remaining coordinates range over their complete positive fibres; no equality condition remains. The values delimiting the band and the source references can be rational. This does not establish the integral over all 2m+1 independently positive complete axes, change the source during any integration, or evaluate a fully definite graph constant. An explicit n10 union of eleven named nonzero bands is given below.

## Geometry and exact fixed-source off-support correction

Use the [earlier compensated full width chart](../physical_ten_loop_obstruction/compensating_return_full_fixed_source_fiber.md), but distinguish the **physical** fixed reference ξ0>0 from a **geometric** coordinate Ξ:
```
r_i=t_i+g_i, a_i=1/r_i, s=Σa_i, g=Σa_i g_i/s, v=gs,
Ξ=1/c−s(g/g0−1), Δ=ξ0−Ξ, b=c/(1+cs)=1/(Ξ+v/g0).
```
Here g0 is one fixed positive source reference, chosen later. Fix the source as the old cut tree's assigned unit-potential currents, with old return current ξ0 and new leaves 1/g0; all old/new reference internal currents vanish. These numbers defining the source are fixed throughout the whole band. Set z_i=a_i(g_i/g0−1). In the original cycle block M, the exact residual of the old compensated equation is
```
CTj0 − M(0,z) = c Δ (C_e, −1,…,−1) .
```
The old Schur square is A_b=A0+b C_e C_eᵀ, with J=C_eᵀ A_b^−1 C_e and h_j=C_jᵀ A_b^−1 C_e. In fact the old block of M^−1(C_e,−1) is (b/c)A_b^−1 C_e; the new block is (b/c)(a_i(bJ−1))_i. Thus the actual old currents are
```
y_j=y_j^cut−Δ b h_j      (j≠e),
y_e=(b/c) [1/b+Δ(1−bJ)] .
```
The old cut values y_j^cut here are fixed and vanish on each active internal edge. The current in each dg_i slot is the fixed midpoint charge 1/g0, independent of Ξ and all split variables.

## Complete signed slot ledger

In the chart (old widths,r_i,g_i), dM contains no dg_i. The complete top coefficient of the network form det(M)^−3/2 Pf(−½ dM M^-1∧dM)∧∏ψ therefore takes all dg_i from the current wedge. Their independent new directions are occupied, so no remaining current slot can use dr_i: each original t_i/g_i column is purely new. Hence the Pfaffian uses all dr_i and exactly eight old mark slots, and the remaining eight old slots are currents. The column determinant in the Pfaffian factors into the old determinant and the signed new coordinate columns (present for every selected subset); the current determinant projects to the old eight directions after the dg_i extraction. No topology is discarded.

Exactly one old return dc slot occurs in each term. If it is a current, use the displayed y_e and extract b/c. If marked, its covariance is (b/c) h_j with other old j, or (b/c) a_i(1−bJ) with dr_i (whose cycle column is −e_i in the chosen orientation). Thus it supplies the same factor b/c regardless of its placement. The other marked pairs are old-old C_iᵀA_b^-1 C_j, old-new −b a_i h_j, and distinct new-new −b a_i a_j(1−bJ). Here 1−bJ=det A0/det A_b. The complete signed sum thus factors (b/c)∏a_i with an active kernel K_b^Δ, independent of all other fibre variables. This proves equality for the full sign-sensitive sum, not just after a choice of cut (off the compensated support several dozen/1240 candidate minors can contribute). At Δ=0, return must be a current: with the held old gauge edge removed, there are exactly eight supported old crossing slots and every one is needed. Its transformed coefficient is 1/b, so K_b^0=K_b/b for K_b in the compensated result.

Every Δ^k sector is a finite sum of numerators with denominator det(A_b)^(h+k+3/2), h=(8+m)/2. Split the current factor into its cut and defect terms before counting, and assign one extra inverse to each Δ current. No new denominator appears: all old derived current factors use adj(A_b), or det A0 at the distinguished return, over det A_b. Each active variable x,y,z,w is internal; if its slot is a mark, the adjugate covariance containing its own column is independent of that column's own rank-one width. If it is a current, its cut part is zero and its defect h_j likewise has that own-width invariance. Thus clear denominators termwise with individual degrees at most h+k−1 in each active variable; this is the exact bound for the previously proved two original monodromy residue calculation (same half-integral exponent, replacing h by h+k). In the old return slot the transformed inverse has one fewer b degree (adj(A_b)C_e and det A0 are b-independent), or the cut current is 1/b. All other inverse numerators have b-degree at most one. This also bounds recovered R(w,b,Δ)=O(1) at generic infinity by the old residue power count (in fact the distinguished slot gains one degree). In particular no extra meromorphic puncture beyond b=0 and the three cubic roots appears; the cubic infinity is branch and regular here.

## Exact positive integrations and original contours

The complete coordinate Jacobian before integrating Ξ is the earlier c² times the same positive split Jacobian. Accounting for b/c gives an extra factor b compared to the previous compensated measure with K_b^Δ replacing K_b. Integrate g in (bv,∞), u over its entire simplex and q over its entire cube slice. The exact remaining form in (Ξ,v) is, up to fixed nonzero constants,
```
b^(2−m/2) B_m(v) K_b^Δ dΞ dv,
  0<v<m,      b=1/(Ξ+v/g0).
```
As before, g^{−1−m/2} controls g→∞, sqrt(1−bv/g) controls c→∞, and the residual bounded B_m(v) vanishes at the v extremes. For bounded Ξ band and compact positive b range these estimates and the termwise degree bound give genuine absolute Fubini on the positive germ. Indeed the old active determinant lower bound is a positive constant times ∏(1+x_i) for the independently varying internal active columns at fixed positive w; degree h+k−1 and denominator h+k+3/2 bound each active tail by O((1+x_i)^−5/2). The old common w paths, fixed first z detour, local contacts and second approach depend only on the active precision forms of A_b, which have not changed. The same y beta/x rationalization/z endpoint primitive for each half-integral sector gives the same polynomial tail bounds on those compact detours; original powers can be chosen commonly since the finite list of algebraic terms still has bounded branch orders. At both original monodromies continuations thus commute with all actual band and positive fibre integrals. The actual extracted numerator R(w,b,Δ) is polynomial in Δ of degree ≤8, has raw w/b denominators only L1,g_active (and a possible power at b=0), and sits over Y²=q=g_active L1. At Δ=0 it is exactly R_m(w,b)/b. This is a consequence of the same finite x,y beta and z residue algorithm sector by sector; it is not an approximation in Δ or insertion substitution.

## A band whose secondary elliptic period survives

Take 0<H−L<1/g0 and integrate Ξ∈[L,H]. Change v=g0(1/b−Ξ); then the inactive interval b∈[1/H,1/L] has Ξ∈[L,1/b], and v<1 throughout. After the two original continuations and moving-w derivative, the meromorphic relative inactive differential is, up to fixed nonzero constants,
```
η_L(w,b)=b^(−m/2)[∫_L^(1/b) (1/b−Ξ)^(m−1) R(w,b,ξ0−Ξ) dΞ] db/Y.
```
Because the integrand is polynomial in Ξ, the bracket is rational in b and polynomial in L of degree at most m+8. No endpoint integration is replaced by a moving source. At fixed ξ0 and fixed w,b differentiate only the explicit lower limit:
```
∂_L η_L|_(L=ξ0) = −b^(−1−m/2)(1/b−ξ0)^(m−1) R_m(w,b) db/Y.
```
The right side is exactly minus the compensated differential whose b=0 residue is not identically zero for suitable positive rational ξ0, proved in the [all-even compensated theorem](all_even_compensating_return_complete_positive_fibers.md). Residues commute with ∂_L by fixed local projected circles. Consequently a rational L arbitrarily close to ξ0 has nonzero relative residue. Choose positive rational H slightly larger, then choose g0 with the compact full b range contained in the same small common-contour neighborhood while H−L<1/g0; these choices are compatible by first choosing g0 with some slack, then L,H sufficiently close to ξ0. Fix source g0 once for the whole band. The exact formula and normalized numerator R are independent of g0, as all g0-dependence beyond b,Δ is a fixed measure factor removed before selection. Relative b endpoint 1/L can avoid the finitely many bad points; labels are disjoint near that endpoint. The actual tail on b≤1/H is bounded, with unchanged raw w root bands. It has no secondary monodromy on suitably small loops meeting two distinct branch labels at b=1/L. This uses the same strict monotone Möbius bands and common upper half-plane approach, not extrapolation of the inactive polynomial to the tail.

The cubic punctures over b=0 have the same nonzero relative homology translation as in the all-even compensated theorem, independently of the numerator. Thus normalizing by the just-proved nonzero residue, differentiating in w, and taking the difference of two secondary endpoint loops gives a nonzero non-Liouvillian compact second-kind period. Their compact class is nonzero modulo 2 by the two distinct ramification labels. The derivative removes constant puncture cycle contributions. The original **fixed-source full-dimensional band** moving-w primitive is consequently excluded from the ordinary algebraic-dlog class; no statement on eMPLs or a numerical endpoint period is made.

## An explicit ten-loop domain with no unnamed choice

For m=2 fix ξ0=1000, g0=1 and take the union of the eleven geometric bands
```
L_j = 1000+j/1000,       H_j=L_j+1/10000,       j=1,…,11.
```
The prior n10 fixed-Ξ rank39 certificate proves the compensated residue at w=1 is nonzero: its third-kind coordinate is 959204 mod 1000003 and 945067 mod 1000033, with the same nonzero q(1,0) gauge. Therefore the derivative in L at 1000 of the new band residue anchored at w=1 is nonzero. This polynomial in L has degree at most 10, so at least one of these eleven has nonzero residue. This finite union avoids having to decide which single band is selected.

The exact contour replay below certifies the full common original b range [1/1004,1/1000], all 11 sets of smooth endpoint exchanges, disjoint three full-range branch-label bands, and distinct 66 inverse knots from L_j+k and H_j+k (k=0,1,2) of the post-Ξ-integrated weights. At any chosen endpoint event of the qualifying band, the other bands have no support/spline endpoint at the same b, and other labels cannot cross their contours near that event. If that labeled moving root crosses inside another band's b support, it lies strictly within an analytic polynomial-weight piece. A sufficiently small b disk around the crossing is disjoint from every knot and other root; on the upper w approach the root lies on a definite side of the original b arc (nonzero derivative of its Möbius map). Replace the arc in this disk by the fixed semicircle on the opposite side. This deformation is homologous to the exact original lifted arc at the upper approach; the transported root stays inside a still smaller disk during the small w loop. The other band's analytically continued piece therefore has identity local monodromy. It cannot cancel the qualifying band's elliptic secondary variation. The contour proof applies to the actual compact signed weights, not to a complex extension through any nonanalytic spline knot. In fact later bands in L may already miss the event, but disjoint knots make this unnecessary.

## Exact fixed-source off-support signed coefficient replay

Use Python, SymPy, and the repository code/ directory on PYTHONPATH. Run under Python with optional prime argument. Uses actual m=2 incidence, strictness, full M inversion, the entire signed Pfaffian-minor sum, and two different full positive original points at the same fixed source and effective b, neither on Ξ=ξ0. Expected EXIT0 at p=1000003 with 1240 signed minors, normalized coefficient 649744 and distinct original 971969,934752. Measured 3.1s.

Run the [standalone checker](verify_fixed_source_full_band_signed_slots.py).

## Exact common and endpoint contour replay for the eleven named bands

Use the same dependencies, with no arguments. Expected all 60 Bernstein approach tests at depth zero, minimum rational own-tail separation 1688438571262132024/3380359093904914098765357545152197407, three full-range label bands disjoint, and all 66 inverse knots distinct.

Run the [standalone checker](verify_fixed_source_full_band_contours.py).
