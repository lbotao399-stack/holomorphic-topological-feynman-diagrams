# Validated positive compact-ratio cubature for the mixed primitive sum

This bounds a nontrivial compact region \(C=[1/4,3/4]\times[-3/4,3/4]^2\) in the three-variable ratio/cosine domain (x,u,v), including **all** scales and relative angles. It does not extrapolate the axial line or truncate unnoticed endpoints.

Use the exact measure and constants of K5_MIXED_CYCLE_FULL_POSITIVE_TAIL_AND_SCALE_ELIMINATION.md:
\[
 J_\alpha(C)=\frac8{\sqrt\pi}\int_C x^2(1-x)^{2-2\alpha} k(u)^2k(v)^2 I_\alpha F_{\angle}\,dx\,du\,dv,\quad \alpha=0,1,\quad k(u)=\sqrt{1-u^2}.
\]
The two inner factors are the exact elementary-eliminable scale and elliptic-eliminable angular integrals. The certificate encloses them through positive one-dimensional integral representations rather than numerically subtract elliptic functions at endpoint shapes.

## Positive scale and angle enclosures

Put \(\lambda=\tau/(1-\tau)\), \(y=1-x\), and \(U_x=(1-\tau)^2-2xu\,\tau(1-\tau)+x^2\tau^2\). Then
\[
 I_\alpha=\int_0^1\frac{\tau^{3-2\alpha}(1-\tau)}
                      {U_x(\tau,u)U_y(\tau,v)^{2-\alpha}}\,d\tau .
\]
For each τ cell, use outward interval arithmetic and strengthen the denominator lower bound by \(U_x\ge(1-|u|)[(1-\tau)^2+x^2\tau^2]\). This is positive on every chosen interval, including the first and last. Multiply reciprocal bounds by the exact rational mass of \(\tau^{3-2\alpha}(1-\tau)\) in the cell. The λ tail is included through τ=1, not estimated separately or discarded.

Put \(\ell=1-2w^2\),
\[
 A^2=(2x-1)^2+xy[(u-v)^2+(k(u)-k(v))^2],\qquad
 \Delta=4xy k(u)k(v)>0,\qquad \mathcal R=\sqrt{A^2+\Delta w^2}.
\]
The exact angle factor is
\[
 F_{\angle}=\int_0^1 8w\sqrt{1-w^2}\,\frac{w/\mathcal R}{1+\mathcal R}\,dw .
\]
Because \(w/\mathcal R\) is increasing in w and decreasing in the two nonnegative parameters, its endpoints give rigorous range bounds, using lower zero if a cell begins at w=0. Its upper never divides by zero. Independently bound the reciprocal \(1/(1+\mathcal R)\), and multiply by the exact elementary positive mass \(8[(1-w_-^2)^{3/2}-(1-w_+^2)^{3/2}]/3\). The unresolved value at \(A=w=0\) is harmless and bounded in the integrated cell. At the exact normalization point x=1/2,u=v=0, one has \(I_0=4,I_1=2,F_{\angle}=8-2\pi\), since \(\mathcal R=w\) and \(\int_0^1\sqrt{1-w^2}/(1+w)\,dw=\pi/2-1\).

## Certified results

Run k5_mixed_cycle_compact_ratio_box_certificate.cjs with defaults 20,48,48. It uses 20³ outer boxes, 48 scale cells and 48 angle cells per outer box. Every arithmetic operation is outward directed in BigInt fixed point with 25 decimals; sqrt uses integer enclosures and π uses the alternating Machin series. The three intervals are:
- \(J_0(C)\): [0.8737124071903861767540062, 5.1843466884586410433921349].
- \(J_1(C)\): [1.9817640880179825014028554, 5.8737696164825588413561327].
- Total on C: [2.8554764952083686781568616, 11.0581163049411998847482676].

A deliberately smaller 12³,32,32 run enclosed the total in [2.0100099416764842921247460,17.1836102805551980339869600]. No unvalidated tail or relative-angle corner is assigned zero inside C. Combining the earlier rigorous full lower \(P+Q>19\) with the compact upper proves the complement of C contributes more than 7.94188, so the compact enclosure cannot stand in for the full integral. The global upper \(P+Q<85\) gives a complementary upper after subtracting the compact lower. The original radial cutoff/collision decomposition remains the separate route to arbitrary full-domain enclosure. No full complement cubature or exact full value is claimed.
