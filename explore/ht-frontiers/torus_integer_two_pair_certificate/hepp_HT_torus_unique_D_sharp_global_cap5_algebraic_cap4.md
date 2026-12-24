# Sharp D unique-shell cap: S4 for algebraic frames, S5 for all real frames

In the same normalized paired scalar torus contrast, let a unique shortest unoriented reciprocal pair have fully distinct nonzero absolute source labels (type D), and let the covector be any real nonzero one. For every fixed algebraic normalized transverse geometry the geometric action survives by **S4**. Together with the nonalgebraic S5 theorem this gives **S5 for all real shapes**, and the independent index-seven example makes that global cap sharp. Thus the earlier general cap 24 for algebraic shapes is no longer necessary here. Claims remain fixed-shape and scalar.

The exact source splitting, comparison, lower rows, and higher coefficients are pinned in hepp_HT_torus_unique_D_all_real_jet5_projection_and_jet24_closure.md (public PR #3 at commit 6f0c7e0). The exact sharp example is the separately published hepp_HT_torus_unique_D_index7_exact_transcendental_fifth_jet_witness.md. This proof uses only S2,S3 and the two marker coefficients of S4; the earlier S5 result is needed only to cover nonalgebraic shapes.

## Reduction and physical positive-variance branches

Normalize signed axial labels to (n,1) with n rational and n≠0,±1, transverse entries A,B with B≠0, and true phase marker K'=2πJ. Write r=A/B, v=B²>0, and $S_4=C_0+(K')^2 C_2$. At algebraic A,B, a simultaneous S2,S3,S4 zero against a nonzero real d implies all three two-row determinants with S2 vanish separately: $F=[S_2,S_3]/B$ and $Q_j=[S_2,C_j]/B$ for j=0,2. This follows by transcendence in the single determinant $[S_2,S_4]$, whose coefficients are algebraic and do not contain unknown d. It does not assume a ratio of covector components algebraic and does not divide by an S2 component.

Use the previously replayed F polynomial up to its nonzero n factor. Define

$$
r_a=\frac{13-3n}{13n-3},\qquad r_c=\frac{181n+299}{299n+181}.
$$

For |n|>1, $-1<r_a<r_c<1$. In the F quadratic in v the leading factors are $(r-1)^3(r+1)(r-r_a)$ times a nonzero n factor, the constant term is proportional to $(r-r_c)$, and the middle coefficient has factor $(r-1)$ times a quadratic in r whose leading coefficient is positive and discriminant is $-20060(n-1)^2(n+1)^2$. Hence an exact coefficient-sign test confines any v>0 root to $(-1,r_a)$ or $(r_c,1)$. For n>1 the first branch coefficient signs (leading,middle,constant) are (−,+,+) and the second (+,+,−); for n<−1 all signs reverse. At the endpoints the nonzero coefficients have the same sign. This argument both confines the physical branches and guarantees the division denominators below are nonzero there.

## Projected resultant intersection

Reduce each Q_j in v modulo F, to $(L_jv+M_j)/d_j$. Every possible simultaneous zero of F,Q_j projects to a zero of the numerator R_j of $aM_j^2-bL_jM_j+cL_j^2$, writing $F=av^2+bv+c$. This holds also if L_j=0, since a simultaneous root then has M_j=0, so no lost branch.

The exact computed common factor of R_0,R_2, up to a nonzero constant, is

$$
(n-1)^3(n+1)(r-1)^2(13nr+3n-3r-13)\,W(r,n),
$$

where

$$
W=(13n^2-16n-1)r^2+(16n^2-24n+16)r-n^2-16n+13 .
$$

The first four factors are inadmissible n or physical branch endpoints. W has opposite signs at r=−1,1, hence exactly one root in (−1,1); its values at r_a and r_c are strictly negative and strictly positive, respectively (exact identities in the replay). Its physical candidate thus lies strictly in the forbidden gap $(r_a,r_c)$.

Isolated intersections of the coprime projections are accounted for separately, not dismissed merely from the gcd. After dividing the common factor, the resultant in r is a nonzero constant times $(n+1)^{32}(n-1)^{40}$ times four explicit primitive quartics. Each quartic has a degree-preserving rootless reduction modulo, respectively, 5,5,17,13. A rational root of a primitive integer polynomial whose leading coefficient remains a unit would reduce to a field root, so none of these four admits a rational root. All isolated possible projection intersections at admissible rational n are therefore excluded. This is an exact unbounded statement, not a finite phase-label scan.

If |n|<1 and r≠0, swap the sources, use a nonzero new B, and re-normalize the integer phase marker; the physical low-jet vanishing is unchanged, the new absolute ratio exceeds one, and algebraicity is preserved. If |n|<1 and r=0, the same projected resultants apply directly: none of the excluded denominator factors vanishes, the residual resultant still has no admissible rational n root, and $W(0,n)=-n^2-16n+13$ has no rational root. Thus this last source orientation is covered without an invalid r↦1/r step.

## Reproducibility

The self-contained replay assembles actual C0,C2 (both light circle modes), computes both projection polynomials and their common factor, checks the isolated n resultant and finite-field certificates, and verifies the physical branch polynomial identities. Cold runtime 35.07s wall (15.38s CPU), EXIT0.


[Standalone exact source and resultant replay](verify_unique_D_global_sharp_cap_and_algebraic_cap4.py).
