# Absolutely removed multisite plane waves with Neumann-sourced branches

This strengthens MULTISITE_PARALLEL_JUNCTION_WARD.md from localized profiles to **unwindowed** plane waves at three or more distinct sites, under an explicit parity hypothesis. Use its \(m\)-loop parallel-junction graph, root height \(A>0\), one holomorphic direction, and k sourced long-branch interiors with \(2\le k\le m\). Give both edges of every sourced branch Neumann BCs. The unsourced long branches can have either matching pair of BCs, and the central edge can have either BC. Use \(f_i(x_i)=\cos(q_i x_i)\) at all sourced interiors, and the repository-projected sine or cosine \(g(u)\) at the junction, as determined by the full incident BC pattern. Keep the same holomorphic divergence and no antiholomorphic source. If the frequency vector is nonzero, the same compact angular Ward formula gives the jointly removed full lower chain, now with absolutely integrable spatial coefficients after the indicated profile/image projection. No generic-frequency or nonresonance exclusion is needed.

For every \(0<\alpha<1/2\), the absolute bulk cutoff error is \(O(\varepsilon^\alpha+L^{-\alpha})\), and the upper flux is \(O(L^{-1/(4k+4)})\) at fixed nonzero frequency vector. This proof does not apply when a sourced branch is Dirichlet or has a required odd source, nor when k=1: the spatial decay argument specifically uses at least two Neumann-sourced interiors. A finite explicit all-plane-wave three-site/three-loop witness is given below.

## The differentiated branch also has the image gain

Use the effective real heat forms, Ward sign and slot determinant of MULTISITE_PARALLEL_JUNCTION_WARD.md. Only the subslots selected by the holomorphic base minor can supply the k spatial differentials in the real Ward term. If the derivative is on the junction source, every sourced branch supplies its interior differential, exactly one spatial slot, and the central heat factor is a time slot. For any such branch put
\[
F_\pm=F_d(x\mp u),\quad D_\pm=D_d(x\mp u),\qquad
F_{a,1}=F_a(A-x),\quad F_{a,2}=F_a(A+x)
\]
and similarly \(D_{a,1},D_{a,2}\). With an even interior cosine, the first-edge spatial slot uses the odd-in-x sum \(F_++F_-\) in the other slot and therefore the odd first-edge difference \((D_{a,1}-D_{a,2})/2\). The second-edge spatial slot uses the even sum \(D_++D_-\) and therefore the even first-edge sum \((F_{a,1}+F_{a,2})/2\).

If a derivative hits \(f_j\), its factor is odd in \(x_j\). The u spatial differential can only come from the central edge or the second edge of branch j. An unsourced effective edge is excluded by the holomorphic minor; choosing a different sourced branch would require two spatial slots there for both du and that branch's interior differential, which the minor forbids. If u comes from the center, branch j has two time slots and its \(F_++F_-\) is odd. If u comes from the second edge of j, its spatial coefficient contains the image sign, giving \(D_+-D_-\), again odd. In both cases the odd \(f_j'\) projects the first-edge time slot onto the **same** even centered sum \((F_{a,1}+F_{a,2})/2\). Thus every sourced branch has a centered first-edge gain in every Ward term, even the differentiated branch. The other branches retain their even-profile argument. This is an exact sign/parity statement termwise after the finite image folding, not an estimate on an unsigned expansion.

A mean-value estimate for either centered first-edge factor gives a multiplier \(C\omega_A(x)\), \(\omega_A(x)=\min(1,A/|x|)\) up to harmless constants when \(|x|\lesssim A\), relative to a heat factor with weakened Gaussian. The distances in this comparison can be taken as \(|A\pm x|\), with finite sign variants on the second edge. The grouped Laplace estimate of the multisite note now bounds each source-derivative term after its time integrations by
\[
 C\prod_{i=1}^k\frac{\omega_A(x_i)}{R_i},\qquad
 R_i=|A\pm x_i|+|x_i\pm u|,
\]
times the bounded profile/derivative coefficients, with only finitely many sign choices. The sign choices need not match across groups for this bound. For \(|u|\) large,
\[
\int_\mathbb R\frac{\omega_A(x)}{|A\pm x|+|x\pm u|}\,dx
\le C_A \frac{1+\log(2+|u|)}{1+|u|},
\]
by splitting at \(|x|=2(1+|u|+A)\). On compact u intervals the bound is a sum of \(1+\log_+(1/|u\pm A|)\) factors. The product of k such integrals is therefore integrable in u for \(k\ge2\). This proves absolute bulk removal for all fixed frequencies, without placing a decaying envelope on the source itself.

The moment estimates of the multisite note survive. A removed small-time factor costs one \(|z|^{-2\alpha}\) after weakening a heat Gaussian. Locally, integration in its branch variable leaves at worst \(|u\pm A|^{-2\alpha}\) times other logarithms, integrable for \(\alpha<1/2\). At large u the same split in x, with an extra strip around \(x=\pm u\) if that is the residual being weighted, still gives a group bound no larger than \(C(1+\log|u|)/|u|\). A large-time factor weakens one group by at most \((1+|u|)^{2\alpha}\) after its x integral, or contributes that power directly if it comes from an unsourced time slot. The product remains integrable since \(k-2\alpha>1\). This gives \(O(\varepsilon^\alpha+L^{-\alpha})\) for the bulk difference.

## Upper plane-wave flux

In the rescaled upper charts all times are bounded by two. Reserve half the spatial Gaussian in every effective heat slot; the first edge of each sourced branch and the central edge supply a joint Gaussian envelope in \((u,{\bf x})\). The upper slot proof in MULTISITE_PARALLEL_JUNCTION_WARD.md gives an absolute scalar envelope of the form
\[
 C e^{-c\lVert (u,{\bf x})\rVert^2}\prod_{i=1}^k(1+R_i^{-1})
\]
for bounded scaled anchor, uniformly in the lower cutoff. It belongs to \(L^s\) uniformly for \(1<s<1+1/k\): integrate each x first to obtain at most a power \(|u\pm A'|^{1-s}\), then use \(k(s-1)<1\). One can use a slightly weaker Gaussian when moving it into the L^s norm so the unbounded strips below have finite Gaussian-weight volume. Away from the finitely many heat-residual strips \(|z_e|\le\delta\), one spatial derivative of the upper kernel in any fixed unit direction is bounded by \(C\delta^{-1}\) times the same weakened envelope, by differentiating its heat slots. Smooth strip cutoffs cost another \(C/\delta\). With \(s=1+1/(2k)\), discarded strip mass is \(O(\delta^{1/(2k+1)})\) by Hölder. The frequency vector in the upper unit chart is \(\sqrt L(p,\pm q_1,\ldots,\pm q_k)\) for each exponential component of the projections. One phase integration by parts outside the strips costs \(O(1/(\sqrt L|\xi|\delta))\), and optimization in \(\delta\) gives the stated \(O(L^{-1/(4k+4)})\) bound. This excludes zero vector only; it imposes no slope condition. The bulk angular formula from the multisite theorem therefore gives the simultaneous limit.

## Explicit unwindowed three-site witness

Take m=3,k=2, central Dirichlet and all three long branches Neumann, A=1, \((\lambda_0,\lambda_1,\lambda_2,\lambda_3)=(0,1,1,1)\). The junction profile is \(g(u)=i\sin(\pi u/2)\). When both interior momenta are zero, the exact mixed step identity gives \(2i\pi^{3/2}\). Choose instead the two distinct nonzero branch momenta
\[
q_1=10^{-40},\qquad q_2=2\cdot10^{-40}.
\]
The fully removed amplitude with all three literal unwindowed sources is nonzero, with distance less than \(10^{-8}\) from \(2i\pi^{3/2}\). Here is a deliberately loose quantitative enclosure.

At these fixed graph data let \(I(u)\) be the spatial branch majorant obtained by integrating \(\omega_1(x)/R\). For \(|u|\le3\) use \(I(u)\le8[1+\sum_\pm\log_+(1/|u\pm1|)]\); outside use \(I(u)\le20(1+\log|u|)/|u|\). On a changed cosine profile the branch integral is at most \(40|q|[1+\sum_\pm\log_+(1/|u\pm1|)]\), by \(|\cos(qx)-1|\le2\min(1,q^2x^2)\), and at most \(2I(u)\) as well. When comparing g' terms, telescope the two cosine factors, integrate the minimum of these bounds against the other \(I(u)\), and split at \(|u|=1/|q|\). The result is bounded by an explicit constant times \(|q|[1+\log(1/|q|)]^2\), for each changed branch. New \(f_i'\) terms cost \(O(|q_i|)\) directly against \(I(u)^2\). The spatial constants in these bounds, including \(|g'|\le\pi/2\), can all be bounded by \(10^6\). The conservative time/exterior envelope from the localized witness is unchanged: at most \(8\cdot8\cdot3\) terms, holomorphic minor bound 36, real minor ≤2, the gain comparison counted at most \(16\cdot100^2\) times, and the softened heat factors and the two reciprocal-total groups bounded by \((\sqrt{32\pi})^6\cdot32\). Thus
\[
|\mathcal K(q_1,q_2)-2i\pi^{3/2}|
\le10^{27}\sum_{i=1}^2 |q_i|[1+\log(1/|q_i|)]^2<10^{-8}.
\]
This explicit enclosure is deliberately loose; it is not a claim that such small branch momenta are necessary. All three momenta are nonzero and attached to distinct free vertices, and no windowing is used.

[The companion checker](check_multisite_neumann_branch_plane_waves.py) checks the four exact parity identities, including the two differentiated-branch alternatives, and multiplies the explicit witness budget. The separate rank-three recurrence checker already verifies the 240 dense Gaussian differential coefficients for literal independent three-site frequencies at finite times. No contact or counterterm prescription is inferred.
