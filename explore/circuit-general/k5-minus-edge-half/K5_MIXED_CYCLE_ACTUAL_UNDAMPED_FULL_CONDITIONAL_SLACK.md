# Actual undamped mixed K5 interval by full conditional Busemann slack

The complete physical undamped value obeys \(19.76794935<P+Q<20.67575768\). Its lower is the independently [directed positive spectral certificate](K5_MIXED_CYCLE_DIRECTED_SPECTRAL_LOWER_REFINED.md). The upper uses full conditional longitudinal and transverse slack on the compact region, and a uniform spare-site bound on the entire rim. The [balanced](K5_MIXED_CYCLE_ACTUAL_UNDAMPED_BALANCED_UPPER.md) and [longitudinal](K5_MIXED_CYCLE_ACTUAL_UNDAMPED_LONGITUDINAL_UPPER.md) proofs give the normalization. The upper is not a finite-cutoff correction.

# Retain both components of the transfer slack

This additive refinement of the longitudinal undamped upper uses no new pair grid. It bounds the spare site's attenuation uniformly, but conditions its \(s\) distribution on the exact transverse coordinate before evaluating that attenuation. Each bound is global over the physical rim.

In notation \(l=\log\cos\varphi\), put \(d_x=l_x-l_u,\ d_y=l_y-l_u\). The exact leftover transverse majorant in the two Busemann comparisons is
\[
 e^{-|d_x|-d_x/4-|d_y|/2+d_y/4}.
\]
The reflection in \(s\) does not change any l. After symmetrizing, the longitudinal factor is bounded by \(\tfrac12[1+e^{-2|s_x-s_u|-|s_y-s_u|}]\). For either of the two positive terms, apply Hölder weights \(2/3,1/3\) to the two factors with respective site centers \((s_x,l_x),(s_y,l_y)\). For the first term there is no s kernel. For the second, the normalized s kernel in both factors is \(e^{-3|s-s_j|}\). The two normalized l kernels have signed-distance exponents
\[
 K_x(d)=\exp[-\tfrac32(|d|+d/4)],\qquad
 K_y(d)=\exp[-\tfrac32(|d|-d/2)].
\]
Their rates on \(d>0\) are \(15/8,3/4\), and on \(d<0\) are \(9/8,9/4\) respectively. For any fixed transverse l, the conditional longitudinal density is even decreasing in \(|s|\); the convolution with \(e^{-3|s-s_j|}\) is therefore maximized at \(s_j=0\) by ordinary interval layer cake, independently of the transverse center.

## Explicit transverse marginal and tilted marginal

Set \(t=\sin\varphi\), and pair its signs since l is unchanged. Using the exact polar expression in the longitudinal proof, integrate
\[
 \int_{\mathbb R}\left[\frac1{\cosh s-t}+\frac1{\cosh s+t}\right]ds
 = \frac{2\pi}{\sqrt{1-t^2}}.
\]
For instance their sum \(2\cosh s/(\cosh^2s-t^2)\) admits the substitution \(\sinh s\). Thus with \(\theta=|\varphi|\in[0,\pi/2]\), \(R=\cos\theta\), the ordinary marginal is simply
\[
 dM(\theta)=\frac{\sqrt{\cos\theta}}{2\sqrt2}\,d\theta .
\]
For the \(e^{-3|s|}\)-weighted marginal, the same substitution with \(v=\sinh|s|/R\) gives the half-Cauchy conditional law \((2/\pi)dv/(1+v^2)\). Since \(v=\tan\psi\) for \(\psi\) uniform on \([0,\pi/2]\), the tilted marginal \(dM_3\) is \(dM\) times the exact s-conditional mean
\[
 \mathbb E_\psi\big[\sqrt{1+R^2\tan^2\psi}+R\tan\psi\big]^{-3}.
\]
This positive function is decreasing both in \(R\) and in \(\psi\). No angular corner exception remains, even as \(R\to0\).

Let \(M_x,M_y\) be the respective suprema over arbitrary transverse centers \(c\le0\) of \(\int K_x(c-l)\,dM\) and \(\int K_y(c-l)\,dM\); let \(M_{3,x},M_{3,y}\) use \(dM_3\). The spare upper is
\[
 \frac12\left[
 \min\left(I_u,\frac{2M_x+M_y}{3}\right)
 +
 \min\left(I_{u,3},\frac{2M_{3,x}+M_{3,y}}{3}\right)
 \right].
\]
Indeed Hölder first gives each geometric weighted product, bounded by its arithmetic weighted mean. The arithmetic replay also retains the alternative symmetric \(e^{-|d|}\) comparison before taking the minimum, justified by the weaker rates \(3/4,1/4\) from each separate slack and their corresponding Hölder weights.

## Directed 1D marginal maximizations

Use 512 equal angular cells and 1024 bins in \(R_c=e^c\in[0,1]\). In each fixed angular cell, integrate the normalized marginal by the upper height square root at the left endpoint; all cosine endpoints are computed by directed rotations with exact axes. For the tilted marginal, independently bound its positive conditional attenuation using the lower height on that angular cell and 512 left rectangular \(\psi\) means (only the endpoint bound is used, not a sampled expectation). In disjoint height and center bins, the maximum of the ratio \(\min(R/R_c,R_c/R)\) uses the nearest directed endpoints and the appropriate one of the four positive dyadic rates. If they overlap, use one. For all weighted powers use successive square roots; the worst center-bin sum is then a rigorous upper supremum. No kernel dependence on the x,y azimuth remains after these inequalities, so the original exact modular pair convolution proves the final undamped upper using this smaller spare multiplier.


# Full conditional one-sided slack: a single modular contraction

This uses the same balanced Busemann transfer and exact pair NTT as the earlier undamped upper. Unlike the reflected conditional-transverse bound, it no longer discards the sign of the longitudinal slack even inside the compact grid, and requires only one modular angular convolution.

Before any reflection or scalar upper, the spare factor is at most
\[
 \int d\mu_u\, e^{-2(s_x-s_u)_+-(s_y-s_u)_+}
          e^{-|d_x|-d_x/4-|d_y|/2+d_y/4},
 \qquad d_j=l_j-l_u .
\]
Apply Hölder \(2/3,1/3\) directly. Define
\[
 F_j(s_j,l_j)=\int d\mu_u\ e^{-3(s_j-s_u)_+}K_j(l_j-l_u),
\]
with the previously audited asymmetric kernels \(K_x,K_y\) (rates \(15/8,9/8\), and \(3/4,9/4\)). The compact factor is bounded by \(F_x^{2/3}F_y^{1/3}\), separable in the two retained site locations. No symmetrization or uniform maximum over their locations is used in this factor. The previously proved uniform asymmetric reflected bound is still used only on the complete discarded radial rim.

Condition on the spare \(\theta\in[0,\pi/2]\) in its exact transverse marginal \(dM=\sqrt{\cos\theta}\,d\theta/(2\sqrt2)\). Given \(R=\cos\theta\), the magnitude of \(\sinh s_u\) has the representation \(R\tan\psi\) with \(\psi\) uniform on \([0,\pi/2]\), and its two signs equiprobable. Put \(P=\sqrt{1+(R\tan\psi)^2}+R\tan\psi\). Then the exact conditional average of the one-sided factor is
\[
 \mathbb E_\psi\tfrac12[
      \min(1,(P/p_j)^3)+\min(1,(1/(Pp_j))^3)],\qquad p_j=e^{s_j}.
\]
Thus evaluate it by directed monotone positive rectangle sums: for the first term use the upper height in the spare θ bin and the right ψ endpoint; for the second use the lower height and left ψ endpoint. At the right ψ endpoint \(\pi/2\) use 1 for the first term. The condition \(p_j\) enters monotonically decreasing in both terms, hence it suffices to compute at the lower edge of a longitudinal p-bin. The asymmetric l kernel is bounded separately by the exact positive center-bin ratio from the preceding proof. No signed conditional Fourier reconstruction occurs in the spare integral.

The deterministic lookup uses 160 geometric longitudinal thresholds on powers of \(15/16\) and their reciprocals, 256 transverse-center bins, 192 spare θ bins and 128 spare ψ bins. Each spare trigonometric endpoint is enclosed via the adjacent cells of a finer 512-level directed cosine table, so even 192 counts require no nonalgebraic trigonometric evaluator. Site weights retain the exact closed center arguments
\[
 e^{l}=\frac{R}{\sqrt{1-b^2\cos^2\theta}},\qquad
 e^{s}=\sqrt{\frac{1+b\cos\theta}{1-b\cos\theta}}.
\]
Unfavorable whole-cell intervals determine all transverse center bins to be included and the smallest admissible longitudinal argument; monotonicity in p then needs only one lookup row. Multiply the previous directed positive site mass upper by its center-dependent Hölder factor. The same single exact modular convolution and the same complete-rim budget then give the resulting full undamped upper. No transfer parameter or asymptotic formula has been fitted to an approximate period.


Directed replay: one exact modular contraction, CRT row maxima 177226,325919; compact variable upper 1.85913745264169, full rim .0645259343828277, analytic additive constant18.7520942887055. Thus **actual undamped P+Q <20.675757675731** (4.544s, EXIT0).

# A normalized two-site enclosure lemma for general positive transferred triangle powers

This is a reusable inequality for hyperbolic H² integrals of the shape that occurs after the mixed K5 transverse-angular reduction. It applies only once the original graph is rigorously represented or majorized by the stipulated positive triangle integrand; it does not assert such a representation for arbitrary HT diagrams.

Use the upper half-plane with two ideal anchors 0 and infinity, and their opposite normalized Poisson factors \(P_0,P_\infty\). Put \(x=e^s\sin\varphi,z=e^s\cos\varphi\), \(\ell=\log\cos\varphi\). Then \(\log P_\infty=s+\ell-\log2\), \(\log P_0=-s+\ell-\log2\) and geodesic distance satisfies \(h(i,j)\ge|\Delta s|+|\Delta\ell|\). Let a positive triangle integrand be \(K(x,y) w_x(x)w_y(y)w_u(u)e^{-a h(x,u)-b h(y,u)}\) times hyperbolic measures, with \(K\ge0\), \(a,b>0\). For each \(j\in\{x,y\}\) take \(a_x=a,a_y=b\) and a real \(\eta_j\) with \(|\eta_j|\le a_j\). Make the Busemann transfers
\[
 T_j=\left(\frac{P_\infty(j)}{P_\infty(u)}\right)^{(a_j+\eta_j)/2}
     \left(\frac{P_0(u)}{P_0(j)}\right)^{(a_j-\eta_j)/2}.
\]
Absorb them into the three weights \(w_j^\star\); suppose the transferred spare \(d\mu=w_u^\star dA_H\) is finite. Then writing \(A=a+b\),
\[
 \int w_u(u)\, e^{-a h(x,u)-b h(y,u)}\,dA_H(u)
 \ \le\ 
 \text{(transferred kept factors)}\,
 F_x(s_x,\ell_x)^{a/A}F_y(s_y,\ell_y)^{b/A},
\]
where
\[
 F_j(s_j,\ell_j)=\int
 \exp\!\left[-2A(s_j-s_u)_+-A|\ell_j-\ell_u|
       -\frac{A\eta_j}{a_j}(\ell_j-\ell_u)\right]\,d\mu(u).
\]
In particular the final two-site integral still separates all profile refinements. Proof: the ratio \(e^{-a_j h}/T_j\) is bounded by \(\exp[-2a_j(s_j-s_u)_+-a_j|\ell_j-\ell_u|-\eta_j(\ell_j-\ell_u)]\); apply positive Hölder with weights \(a/A,b/A\). All residual powers are nonnegative attenuations by the bound on \(\eta_j\). Conditioning simultaneously on both coordinates, as opposed to taking a supremum of \(F\), is possible without any sign cancellation. If the remaining pair is isotropic around a fixed hyperbolic center, a positive circular transform can be used on two **new one-site** masses; no three-site angular grid is required.

For the exactly normalized spare profile \(d\mu=(2/\pi)P_0^dP_\infty^dP_1\,dA_H\), \(d>1/2\), its total mass is \(2^{-2d}\sqrt\pi\Gamma(d-1/2)/\Gamma(d)\). The folded transverse marginal is
\[
 2^{1-2d}\cos^{\,2d-2}\theta\,d\theta,\quad
 \ell=\log\cos\theta,\quad0\le\theta\le\pi/2,
\]
and given \(R=\cos\theta\), \(s_u\) has equiprobable signs and \(\sinh|s_u|/R\) is half-Cauchy (\(\tan\psi\), \(\psi\) uniform on \([0,\pi/2]\)). To derive, write the joint density proportional to \(\cos^{2d-1}\varphi/(\cosh s-\sin\varphi)\); pair ±φ, then substitute \(\sinh s/R\). This turns all kernels \(e^{-2A(s_j-s_u)_+}\) into elementary monotone functions of a compact angular \(\psi\) coordinate, with directed endpoint sums available even when \(\cos\theta\to0\). For a third-anchor exponent c other than one, monotonicity in \(s_j\) and the positive two-site lemma still hold, but this particular Cauchy conditional identity is not claimed.

In the mixed K5 application the two attenuation exponents are \(a=1,b=1/2\), \(\eta_x=1/4,\eta_y=-1/4\), and \(d=5/4\). The actual bound 20.675757675731 follows by the directed one-contraction replay and its complete rim bound. The lemma concerns a positive upper only; it does not constitute classification or arithmetic evaluation of any elliptic master.


[Complete directed C++ replay](k5_mixed_cycle_actual_undamped_full_conditional_replay.cpp), independently compiled with `g++ -O3 -std=c++17 -fno-fast-math`. It reproduces compact upper 1.85913745264169 (outward display), full rim 0.0645259343828277, and total strictly below 20.675757675731.
