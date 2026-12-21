# Exact positive h³ log coefficient of the physical nonzero-mode increment

Canonical fixed K5 2244343341, original real moving scalar,
ordinary xy/xu and half yu. Let \(I_u(h)\) and \(I_{0,u}(h)\)
denote its full and pure-mode-zero spare tails, no retained
restriction. Their **difference** satisfies
\[
 I_u(h)-I_{0,u}(h)= \mathcal D\,h^3\log(1/h)
                    + o(h^3\log(1/h)),
\]
where the exact positive constant is the convergent reduced integral
\[
 \mathcal D=\frac1{48\sqrt\pi}
 \int_0^1\frac{da}{a}\int_{\mathbb R^2}
 \frac{e^{-2d_a(z,z')}\,dz\,dz'}
             {(1+z^2)^{5/2}(1+z'^2)^{5/2}},
 \quad
 \cosh d_a(z,z')=\frac{1+a^2+(a z-z')^2}{2a}.
\]
In particular \(0<\mathcal D\le1/(54\sqrt\pi)\).
This is a genuine all-shape coefficient for the higher-mode
increment. It does not assert the coefficient of the full
unsubtracted order \(h^3\log\) term, since the subleading
mode-zero term at that order is not computed. Nor is the
three-dimensional positive \(\mathcal D\) integral evaluated
in standard periods here.

Use the shell and conditional original angular notation
in [ht_mixed_K5_mode0_spare_global_h3log2_20261221.md](ht_mixed_K5_mode0_spare_global_h3log2_20261221.md):
\(r=R_u,\ s=\min(R_x,R_y),\ v=\max(R_x,R_y)\).
Positive mode difference satisfies \(0\le J-J_0\le2n\),
\(n=e^{-h_{xy}-h_{xu}-h_{yu}}\le \min(1,r^2/v^2)\),
by exact physical angular representation and height ratios.
We first show that only the main anchor3 inner chart can
contribute to the normalized shell limit \(r^2\log(1/r)\).

## Exterior estimates one order below the previous all-mode bound

Near anchor3, normalized retained conditional angular charges
\(W_x,W_y\) are bounded uniformly, as proved in the global
mode-zero proof. After extracting the two powers of r in the
damping the original spare density is at most
\(C r^3/(r^2+t^2)^2\) per dr dt. Off the main inner
\(|t|\le s/4\) with \(s>16r\), its t integral is \(O((r/s)^3)\).
Insert \(s/v\) for retained attenuation and \(2r^2/v^2\)
for higher modes. The positive radial charge is at most
\(C\int_{16r}^1 ds\int_s^1 dv\,r^5/(s^2v^3)=O(r^2)\).
For \(s\le16r\), use full bounded t mass, then split
\(v\le16r\) (area \(O(r^2)\)) and \(v>16r\), with integrand
\((s/v)(r^2/v^2)\) giving again \(O(r^2)\).
Away both anchors 0 and 3 the entire original shell was
already \(O(r^2)\,dr\), hence the increment is no larger.

For u near anchor0 the previous bound on the original full
shell is only \(O(r^2\log(1/r))\). We need little-o and
prove it for the original full shell, which is sufficient.
Set \(A=R_x/r,\ B'=R_y/r,\ w=(\theta_u-0)/r\).
The original spare angular factor is at most
\(C r^{3/2}(1+w^2)^{-1/2}dw\) per dr, with
\(|w|\lesssim1/r\). After extraction of \(r^{3/2}\) from
the two dampings and radial scaling of retained conditional
charges, the scale-free retained radial upper is \(1/r\)
times the integrable positive kernel on \(A,B'\in(0,\infty)\)
\[
 \frac{\min(A,B')/\max(A,B')}
             {(1+A^2)\sqrt{1+(B')^2}} .
\]
Its integrability is shown in the global mode-zero proof.
The part with either A or B' outside \([1/M,M]\) has
arbitrarily small normalized \(r^2\log(1/r)\) upper as
\(M\to\infty\), by this fixed integrable kernel.

For fixed compact \(A,B'\), refine x's angular bound.
Near retained anchor0, putting \(\phi=r z\) in its exact
conditional angular majorant gives \(r^2 W_x\) bounded by
a constant times
\[
 \int_{\mathbb R}\frac{A^2\,dz}{(A^2+z^2)^{3/2}
                                  (1+A^2+(z-w)^2)} .
\]
This follows from the original x near0 weight and the
full translated angular denominator (there is no circle
wrap on the selected fixed arcs). Off that retained arc
\(W_x=O(1)\) by fixed-angle separation, contributing \(O(r^2)\)
to the normalized bound. Split the displayed z convolution
into \(|z|\le |w|/2\) and its complement to bound it by
\(C_M/(1+w^2)\), uniformly in compact A and all w.
The normalized \(r W_y\) stays bounded on compact B'
by the previous uniform upper. Therefore the w integral
against \((1+w^2)^{-1/2}\) on the compact radial subset
is \(O_M(1)\), not logarithmic. Its shell is \(O_M(r^2)\).
First take \(r\to0\), then \(M\to\infty\), to conclude
the whole anchor0 shell is \(o(r^2\log(1/r))\).
This completes disjoint exterior suppression before
computing the main limit.

## Comparable retained heights and normalized angular limit

On the main inner chart put \(s=a v,\ v=r^\alpha\),
\(a,\alpha\in(0,1)\). The retained height Jacobian is
\(ds\,dv=v\,da\,dv\). Since \(s>16r\), an indicator
approaches one at every fixed positive a and \(0<\alpha<1\).
After extracting \(r^2/v^2\) from the nonzero modes,
the radial Jacobian with this factor is
\(r^2\log(1/r)\,da\,d\alpha\).
Use true retained B measures, leading Lorentz w
probability \(2\,dw/[\pi(1+w^2)^2]\), and original
ratio to the main nonangular geometry exactly as in
the global mode-zero proof. This ratio is uniformly bounded
on the inner chart (\(E\) near 1, physical distance ratio
bounded, and M≤exp(2)). The remaining retained attenuation
\(e^{-h_{xy}}\le a\), and \(J-J_0\le2n\le2r^2/v^2\).
Thus the normalization gives an integrable angular and a
majorant, with the same retained fixed-angle decomposition
and majorants \(C(1+z^2)^{-3/2}\) as above.
Angular complements vanish in the radial limit by their
\(O(R)\) height marginal and the uniform majorant.

For fixed \(a,\alpha,z,z',w\), the main original-to-leading
nonangular ratio tends to one. Only both retained at
anchor3 contribute: if both are at anchor0 the extracted
mode factor goes to zero because actual dampings are
\(O(rR_x),O(rR_y)\) by angle separation; if at opposite
anchors the retained \(e^{-h_{xy}}\) tends to zero and the
same majorant applies. For the retained sites both at
anchor3 (small angle \(av z\) and large \(v z'\)),
the exact retained distance tends to \(d_a\) stated above,
by the local polar identity. Also
\[
 e^{-h_{{\rm small},u}}\sim \frac{r}{av(1+z^2)},\qquad
 e^{-h_{{\rm large},u}}\sim \frac{r}{v(1+z'^2)} .
\]
Thus \(n/(r^2/v^2)\to
e^{-d_a}/[a(1+z^2)(1+z'^2)]\). Since \(m,n\to0\),
\((J-J_0)/n\to J_1(0)=\pi/16\); the normalized baseline
\(J_0(0)=\pi/4\) leaves the factor \(1/4\).
The remaining retained attenuation supplies another
\(e^{-d_a}\). Each retained angle profile has pointwise
density \((8\pi)^{-1}(1+z^2)^{-3/2}\) per height.
Therefore dominated convergence on the full support gives the
stated angular numerator and denominators. The normalized
Lorentz w probability simply integrates to one. The \(\alpha\)
interval length is one. Include both orders of the retained
sites: although ordinary/half powers differ, their inner
nonangular ratios are one at this limit, so the contributions
are identical. The shell prefactor is
\(8\pi\sqrt\pi(8\pi)^{-2}(1/4)\cdot 2=1/(16\sqrt\pi)\).
Finally, \(\int_0^h r^2\log(1/r)dr\sim h^3\log(1/h)/3\).
This confirms exactly the displayed coefficient.

For its elementary upper \(e^{-d_a}\le a\) from
\(\cosh d_a\ge(a+a^{-1})/2\). Each separate angular
mass \(\int(1+z^2)^{-5/2}dz=4/3\), and
\(\int_0^1 a\,da=1/2\). Multiplying gives \(1/(54\sqrt\pi)\).
Strict positivity follows on every positive-volume bounded
subset away from a=0. No numerical recognition occurs.
