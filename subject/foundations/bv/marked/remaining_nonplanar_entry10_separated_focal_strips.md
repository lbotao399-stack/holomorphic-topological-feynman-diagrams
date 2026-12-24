# Separated single-focus middle strips: a complete rational Taylor atlas

Fix unit marker \(p\) and focal radius \(\delta=1/8\). In each of four lanes exactly one active vertex lies in the ball of adaptive radius \(T(a)=\min(1/8,a/8)\) about its designated focus \(F=0,p\); here \(a=|\text{retained vertex}-F|\). The retained vertex is outside both radius-\(1/8\) focal balls and has its original radius below 64. Hence the entire active-strip domain lies in the middle, with \(\max<64\), \(\min<8\). The four strips are disjoint (the active vertex and its designated focus are unique off boundaries) and disjoint from all four complete joint focal rectangles. The earlier full positive separated box **overlapped the lower-v strip** and must instead be replaced by its certified \(s\ge1/8\) subset. The entirely regular negative prototype has neither focal radius small and is disjoint.

## Certified full-strip intervals (degree 10)

| lane | affine contribution enclosure |
| --- | --- |
| u0 | \([7.5557636,87.8163470]\,10^{-8}\) |
| v0 | \([-2.6110928,34.0191814]\,10^{-6}\) |
| up | \([-2.4381442,42.7398540]\,10^{-6}\) |
| vp | \([-24.6984235,79.4602719]\,10^{-6}\) |
| Sum | \([-2.9672104,15.7097472]\,10^{-5}\) |

The complete four-strip allowance is thus much smaller than the exploratory compact-signal scale of \(0.0025\); this is not a rigorous estimate of that scale or of the compact sign. The lower-u strip is individually positive; the other displayed intervals do not determine their signs. The combined **radial** omission is under \(9.820674\cdot10^{-6}\); the rest of the interval width above is the deliberately coarse retained two-variable signed Bernstein cubature.

For disjoint aggregation, use the full strips, all four larger joint blocks, entire exterior, both-radii-at-least-8 middle annulus, and (optionally) the restricted separated prolate box with \(s\ge1/8\). In particular the old full positive box and the tiny prototype are not added. With the restricted positive box, excluding the optional asymmetric signed negative regular diagnostic, the aggregate covered interval is \([-7.0406323,33.1226013]\,10^{-5}\) (outward sums of the displayed component certificates). The compact remainder is not bounded by this interval. For an interchange-symmetric regular computation, also omit the restricted positive diagnostic from the covered aggregate unless its swapped mirror is allocated separately.

## Radial Taylor and signed exterior rows

Reflect both vertices for \(F=p\), so the retained chart is always \(w\) measured from the active focus and the moving vertex is \(t n\) before undoing reflection. Write \(a=|w|,\ b=|w-p|,\ P=1+a+b,\ D=n\cdot w\). Distinguish physical holomorphic \(z_w,z_p,z_n\) from top components \(w_t,n_t\).
The mixed inverse distance is \(a^{-1}(1-2D t/a^2+t^2/a^2)^{-1/2}\). Using the scaled same-focus stars, remove active radius powers into the radial measure. After including all reflection signs the polynomial source-normal factors, and the corresponding weights, are:

| lane | factor after radial powers removed | power of \(t\) in measure | retained exterior factor |
| --- | --- | ---: | --- |
| u0 | \(z_p z_n(z_w+t z_n)(t n_t-w_t)\) | 2 | \(V(w)\) |
| v0 | \(z_w z_p(z_w+t z_n)(w_t-t n_t)\) | 0 | \(U(w)\) |
| up | \(z_p(z_p-t z_n)(2z_p-z_w-t z_n)(t n_t-w_t)\) | 1 | \(V(p-w)\) |
| vp | \(z_p(z_p-z_w)(2z_p-z_w-t z_n)(w_t-t n_t)\) | 1 | \(U(w)\) |

The moving factors are the analytic \(\widehat U,\widehat V_0,\widehat V_p\) from the same-focus certificate. The lower-v degree-zero spherical mean vanishes identically; the other lanes retain their exact degree-zero coefficient. For the retained rows \(E,F\) in the previous certificate, the numerator of \(V(p-w)\) has row \(\{ab F-[z_p P-(z_w+a z_p)]E\}\) wedged with \(L(p-w)\), denominator \(a^3b^6P^3\). It follows from \(S_0(p-w)=S_0(w)\), \(S_1(p-w)=z_pS_0(w)-S_1(w)\); this extra row sign is essential. The other retained denominators are \(a^5b^5P^5\) for \(U(w)\) and \(a^6b^3P^3\) for \(V(w)\).

Expand the inverse mixed distance by the quadratic binomial recurrence and the moving stars by the earlier rational recurrence. Contract each moving sphere coefficient using exact rational unit-sphere Wick, then project the retained orientation via its polynomial moment formula. The coefficient generation pads each order \(k\) by a common \(a^{2k}\); inverse-distance terms of degree \(j\le k\) acquire \(a^{2(k-j)}\) in the numerator. The active and retained angular factors give \(1/64\); the \((a,b)\) change of retained measure gives \(ab\,da\,db\), so after the mixed factor \(1/a\) the local measure is \(b\,da\,db/64\). Integrate the active radial power exactly: degree \(k\) and radial measure \(t^d\) give \(T(a)^{k+d+1}/(k+d+1)\). These normalizations give the rational shape atlas below.

The independent original-star replay holds three retained shapes fixed, averages the physical density over the two spheres, and compares to the exact degree-three normalized radial projection at \(t=1/1024\). All 12 comparisons agree within \(2.63\cdot10^{-13}\). No approximation from this replay is used in the certificates.

## Exact retained atlas and mixed-sign cubature

For all lanes require \(a,b\ge1/8\), \(|a-b|\le1\), \(a+b\ge1\). For lower-focus lanes impose \(a<64\); for upper-focus lanes the original retained radius is \(b\), so impose \(b<64\). For \(a\in[1/8,7/8],[7/8,9/8],[9/8,\infty)\), the lower b-bound is respectively \(1-a,\ 1/8,\ a-1\); upper b-bound is \(1+a\) except clipped at 64 when the original radius is \(b\). Split additionally at \(a=1\) for \(T=a/8\) versus \(T=1/8\), and at regular dyadic-scale bands for denominator variation. Map each resulting trapezoid to the unit square by taking \(a\) affine in the first coordinate and \(b\) affine between its two graph bounds in the second. Every denominator base \(a,b,1+a+b\) is strictly positive and multilinear on each rectangle; exact corner bounds are valid. Polynomial factors are expanded rationally after exact radial integration and common a-power clearing.

The tensor Bernstein decomposition uses *both* positive and negative coefficients: \(P=P_+-P_-\) with both component values nonnegative. On each dyadic integration box, evaluate exact rational primitive masses \(m_\pm\) with integer tensor Horner precomputations; with denominator bounds \(D_0,D_1\) use \([m_+/D_1-m_-/D_0,m_+/D_0-m_-/D_1]\). Only the final quotient conversions and summed endpoints use outward-rounded binary64. Mixed signs cannot be replaced by pointwise positivity. The \(16^2\) mesh per trapezoid is enough for a combined strip error well below the compact signal scale; finer meshes are not needed merely to budget the strips.

## Uniform quantitative discarded radial tail

Use complex disk \(\sigma(a)=\tfrac12\min(1,a)\). Then \(T/\sigma=1/4\). The mixed normal ratio on this disk is bounded by \((a+\sigma)/(a-\sigma)\le3\); the exact complex sqrt branch follows by factoring in the two roots of modulus \(a\). The analytic active scaled factors are bounded by \(|\widehat U|\le1856,\ |\widehat V_0|\le112,\ |\widehat V_p|\le1152\) on radius \(1/2\). In the same-focus formulas, \(|b_t|\ge1/2,\ |P_t|\ge1\); for \(S'\) the \(l,q,-LB\) coefficient bounds are \(6,6,1\), and for \(G'\) the \(l,q,Le\) bounds are \(14,8,2\). Applying the determinant identities gives the stated constants; for \(V_p\) the two wedges with \(q-tl\) are at most 24 and 48, and its extra inverse \(b_t\)-factor yields \(16(2\cdot24+\tfrac12\cdot48)=1152\).

After source and mixed-normal bounding, the four retained majorants (not including shape volume) are \(8352a|V(w)|,\ 504a^2|U(w)|,\ 8352(5/2+a)|V(p-w)|,\ 3456 b(5/2+a)|U(w)|\), respectively. Bound the retained stars sharply on each rational \((a,b)\) box by the same determinant formulas, taking the closer focus and reflecting if advantageous. Concretely at real closer radius \(A\), other distance \(B\), \(P=1+A+B\), set
\[
 C=2(1+A/P+A^2W),\quad T_*=2AW,\quad W=1/(BP)+1/B^2,\quad J=2/P,
\]
\[
 G_l=2A^2J/(BP)+2/P+4(1-1/P),\quad
 G_q=2AJ/(BP)+4/P,\quad G_e=2/P .
\]
Use \(|z_p-Aj|\le1\) since \(A/P\le1\). Then apply the same determinant combinations to \(S',G'\):
\[
 |U|\le\frac{G_l(4+2T_*)+G_q(4+2C)+G_e(8+4C+4T_*)}{A (BP)^2},\qquad
 |V_{\rm lower}|\le\frac{J(4+2T_*)+2G_q+4G_e}{A^2 BP}.
\]
For the upper reflection use numerator \((1+AJ)(4+4A+2C+2AT_*)+A(2G_l+2AG_q+4(1+A)G_e)\) over \(AB^4P\). If the physical retained radius is at least 2 everywhere on a cell, also use the sharper real \(2650/r^5,143/r^5\) bounds on \(U,V\). All these comparisons require only rational positive endpoint inequalities. A cell straddling closer-focus equality may take the larger bound for both descriptions.

For each retained cell integrate an upper bound on \(ab\,M(a,b)T(a)^{d+1}/64\) using the largest Jacobian and other factors. The combined normalized tail through degree 10 is then at most this retained upper sum times \(4^{-11}/[(d+12)(3/4)]\) for each lane. Exact rational checker gives, in \(10^{-6}\) units: u0 \(0.1787370\), v0 \(1.8350855\), up \(5.2699882\), vp \(2.5368625\), combined \(<9.8206740\). This bounds the omitted **radial** Taylor series, not the prefix magnitudes.

## Compact remainder strategy

Once all strips are included, the unallocated middle is focal-trimmed: if a vertex has a focal distance below \(1/64\), either the other vertex is also within \(1/8\) of a focus (a joint box already covered), or the adaptive single-strip cutoff is at least \(1/64\). Thus every remaining \(r,b,s,d\ge1/64\). For interchange symmetry, obtain the full undecorated regular enclosure and omit asymmetric prior positive/negative diagnostic boxes from aggregate, or subdivide their swapped mirrors as well. The six-moment Frobenius note gives the axis-uniform \(O(d_{\rm mer}^2\log d_{\rm mer})\) singular term of the symmetric numerator; the nonlog part can be retained across coincidence. In a diagonal tube, use polar radius in the two real meridional differences and integrate powers times \(\log d_{\rm mer}\) exactly. For simultaneous axis/diagonal, split by \(\rho_u+\rho_v\) relative to the meridional difference, factor their common scale and keep the original unsplit normal ratio bounded by 1. Away from this tube use local polynomial/log surrogates or the separated multipoles on safe ratios. Explicit regular chart interval accounting is still unresolved; none of these reductions is substituted for an actual complete middle sign certificate.

## Replay commands

The generator takes `10 u0 16`, `10 v0 16`, `10 up 16`, or `10 vp 16`. The principal version is the version used for the displayed integrals. The optimized sibling uses an exact Horner change of variables and checks one separate rational substitution identity per atlas rectangle; all four low-degree controls pass. The independent original-star sibling uses arguments `3 u0`, etc., and does not use cubature box information. A fast rational majorant-only replay takes `10 16` and reproduces the analytic tail budget without symbolic moment generation. No residual shape cubature or global sign is inferred.


[Generator](remaining_nonplanar_entry10_separated_focal_strips.py) · [optimized exact generator](remaining_nonplanar_entry10_separated_focal_strips_optimized.py) · [rational tail](remaining_nonplanar_entry10_separated_focal_strips_tail.py) · [independent original-star diagnostic](remaining_nonplanar_entry10_separated_focal_strips_direct_check.py). All four degree-ten block results were independently cold replayed.
