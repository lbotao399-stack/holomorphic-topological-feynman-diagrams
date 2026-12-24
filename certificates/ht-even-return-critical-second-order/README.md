# Two different second-order signs at the limiting first gauge

Scope is the same fully integrated signed fixed-exterior even-return family as the [fixed-gauge first-order theorem](../ht-even-return-critical-source-window/README.md). Here z is the higher of the two simple positive zeros of the limiting pure polynomial R. Define t=1/r, y=1/g0, h=ξ/r+y, H(t,h,y)=G_t(h−y,y), and B(t,y)=H(t,y,y). The signed first raw critical gauge constant is A=−B_t(0,z)/R′(z)>0. All derivatives below are at t=0,y=z (and h=z for H). This does not apply to the limiting second gauge without a separate certificate.

* At the fixed physical gauge y=z, the upper **raw** source satisfies
    ξ(r)=A+F/r+O(r^−2),   2.690 < F < 18.035.
  Therefore it approaches A from above and is eventually strictly decreasing (analytically as a function of real large r and hence also on the actual integer sequence). There is no assertion that this happens at every smaller r.
* The actual moving first-gauge axis has expansion
    y_first(r)=z+A/r+L/r²+O(r^−3),   −21.696 < L < −6.218.
  Consequently the formally continued source on the exact straight critical path y=z+A/r has ξ=L/r+O(r^−2)<0 eventually, so it is **absent** as a strictly positive branch on that path. More generally y=z+A/r+η/r²+o(r^−2) has ξ=(L−η)/r+o(r^−1); η<L yields a positive branch, η>L yields absence, and equality requires higher order. Earlier first-order critical λ equality with an arbitrary O(r^−2) gauge shift is not universally absent.
* Since L<0, the 1/r² coefficient of the first entry g_first(r)=1/y_first(r) is strictly positive: A²/z³−L/z²>0. This resolves the sign left open by the separate first-order threshold-drift report.

## Signed algebra and root elimination

Put D=B_y=R′(z)<0, X=B_t, Y=B_yy=R″(z), W=B_tt/2, J=B_ty. The first-order centered heat term is S(h)+y² R″(h)/12, so H_th=J−zY/6. For either implicit continuation the first derivative is A=−X/D. The coefficient of t² in the implicit h(t,z) (fixed gauge) or y_first(t) (axis) is, respectively,
  −[W+A(J−zY/6)+A²Y/2]/D,
  −[W+AJ+A²Y/2]/D.
Multiplying by D² yields the numerator tests Kf=W D²−X(J−zY/6)D+X²Y/2 and Ka=W D²−XJD+X²Y/2. The resulting coefficient is −K/D³, whose sign equals K's because D<0. For the moving gauge path, Taylor expansion around the axis at the same t gives h(t,y)−y=(y_first(t)−y)(1+O(t)) since H_y vanishes relative to H_h at t=0; multiplying by r gives the stated window law.

It is essential **not** to bound the D,X,Y,W,J independently on the full box. The exact replay uses the same primitive affine source variables as the accepted O5/T0/T1 proof and substitutes the exact limiting root relation
  A7=−z^(−7)Σ_(j=0)^6 A_j z^j
before forming products, where A_j are the coefficients of R. All five derivatives are multiplied by the same positive z^7, clearing the substitution's denominators; the cubically homogeneous numerator and D³ each gain the same positive factor. The old A7 interval is no longer needed in the substituted expressions, only in the initial rigorous z bracket, so no unsupported assumption about correlations involving A7 is imposed.

For clarity, the exact centered enclosure of each quantity keeps a rational center, a common affine part in signed variables u_i∈[−1,1], and an interval remainder. If p=p0+ℓ_p+r_p and q=q0+ℓ_q+r_q, multiplication keeps the constant p0q0 and shared affine part p0ℓ_q+q0ℓ_p, and rounds **outward exactly** the interval p0r_q+q0r_p+(ℓ_p+r_p)(ℓ_q+r_q). This is an elementary containment rule, not a numerical sampling argument. The checker bisects the rational z/A6 box deterministically until every leaf independently verifies Kf>0, Ka<0, and scaled D<0; there are 32 covering leaves, all at depth 5. Rigorous per-leaf quotient then gives the two outward intervals above. Every exact primitive input remains inside its accepted interval, and shared coefficient directions are retained until nonlinear remainders.

## Independent compact replay

Run:
~~~sh
python3 replay.py ../ht-all-even-return-physical-phase/phase_inputs.json
~~~

The standard-library replay reconstructs the three needed Taylor rows of the physical raw moments from the shared affine certificate and uses the limiting high-root bracket already independently verified in the first-order packet. It runs the centered-affine sign cover from these boxed inputs only. The original pinned scalar replay independently produced the same 32 covering cells and strict directed bounds. No quadrature was rerun.
