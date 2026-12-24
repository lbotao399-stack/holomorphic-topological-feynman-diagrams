# Mixed K5 finite cutoff: complete proof, anchor normalization, and directed arithmetic

## Source: K5_MIXED_CYCLE_FINITE_CUTOFF_CONDITIONAL_COMPARISON.md

# Finite-K conditional angular bound without asymptotic constants

This is a non-asymptotic compact-side comparison of the full positive cube remainder to the exact full original angular kernel. It eliminates the conditional angle of a selected high edge by a positive rational-moment certificate. It does not yet integrate the six planar variables or give a new global numerical remainder, but its estimates can be directly propagated through an existing positive planar cell upper, with no new inner quadrature or subtraction of near-equal amplitudes.

Use the established S³ angular notation for a fixed planar triple and beta parameter. Label the selected edge 1, set \(m=A_1+B_1\), \(\xi=2B_1/m\), \(\kappa=\lambda_2\lambda_3\), and write \(y=(1-\ell_1)/2\). Then \(z_1=m(1-\xi y)\), \(0\le\xi\le1\). Ignore measure-zero \(m=0\) or \(\kappa=1\) by limits. Let \(G(p)\) be the exact full conditional angular integral, including beta average if any. Define
\[
 \mathcal M_N(\xi,\kappa)
 =(1-\kappa)\,
 \mathbb E_{Y\sim\mathrm{Beta}(1/2,3/2)}
 \frac{(1-\xi Y)^N}{(1-\kappa)^2+4\kappa Y}.
\]
For edge 1, its conditional high-edge tail times the two unchanged edges is \(\le G(p)m^{K+1}\mathcal M_{K+1}(\xi,\kappa)\), at fixed beta. For a uniform beta-integrated bound on the same planar triple, take the other edges' \(\lambda_2,\lambda_3\) at their largest beta value (t=1 if present). This bounds the true beta average because \(\mathcal M_N\) is increasing in \(\kappa\). It is also decreasing in \(\xi\), so interval bounds on \(m,\xi,\kappa\) give a direct certified cell multiplier. The same edge estimate applies to the half-power edge by using its positive beta mixture and dropping \(t_1^{K+1}\le1\).

For the entire positive cube remainder on that triple, the relative multiplier is no more than
\[
 \min\!\left(1,\sum_{\text{three edges}}m_e^{K+1}
                 \mathcal M_{K+1}(\xi_e,\kappa_e^{\max})\right).
\]
It thus multiplies any certified mass upper in an arbitrary planar cell; on unresolved rim or degenerate cells it safely reduces to the old multiplier 1. The bounds form a partition-friendly rather than a global uncontrolled blend, and require no addition of overlapping lower bounds.

## Proof by stochastic domination of the retained high-edge angle

Integrating the common third S³ direction gives the positive convolution
\[
 \frac{4}{H_2H_3}\sum_{\ell\ge0}
 \frac{\kappa^\ell U_\ell(1-2y)}{\ell+1}
 =\frac{4}{H_2H_3}\int_0^1
 \frac{da}{(1-a\kappa)^2+4a\kappa y}.
\]
The sign-varying Gegenbauer sum has become a positive mixture. The remaining angular raw law is \(Y\sim \mathrm{Beta}(3/2,3/2)\). At each \(a\), the full angular norm weights this law by \((1-t_1 m+2t_1B_1 y)^{-1}[(1-a\kappa)^2+4a\kappa y]^{-1}\). The tail weight adds \((t_1m)^N(1-\xi y)^N\). Dividing the weighted tail by the corresponding full norm makes the ratio an expectation of a decreasing function. Replacing the first denominator by a pure y pole, and taking \(a=1\) for the second, both shift this expectation upward in monotone likelihood-ratio order: for \(u\ge v\), the ratio \((y+u)/(y+v)\) decreases in y. This turns the first raw beta into \(\mathrm{Beta}(1/2,3/2)\), then leaves the second displayed resolvent at \(\kappa\). Since the bound is pointwise in \(a\), average with the true positive normalizing weights, and then average beta similarly. A direct arcsine moment gives \(\mathbb E_\mathrm{Beta}[(1-\kappa)^2+4\kappa Y]^{-1}=1/(1-\kappa)\), proving the stated formula. Increasing \(\kappa\) decreases \((1-\kappa)^2/(4\kappa)\), again giving the required monotonicity. The full cube estimate uses the exact positive union inequality.

## Directed finite benchmarks and practical obstruction

For \(b=\xi=1/2\), several certified upper multipliers after factoring out \(m^{K+1}\) are
\[
\begin{array}{c|rrr}
 K & \kappa=0&\kappa=0.6&\kappa=0.8\\
10 &.445555&.707397&.838241\\
20 &.334281&.602812&.767327\\
50 &.219683&.455629&.648790\\
100&.157422&.351734&.546679
\end{array}
\]
rounded upward. The Node BigInt checker expands \((1-\xi+\xi W)^N\) with positive coefficients, \(W=1-Y\sim\mathrm{Beta}(3/2,1/2)\); its moments obey \(\mu_{j+1}/\mu_j=(2j+3)/(2j+4)\). Expanding the second resolvent with \(t=4\kappa/(1+\kappa)^2\) gives an all-positive double sum. After 2048 entries in the geometric direction, its directed normalized tail is at most \(t^{2048}/(1-\kappa)\); all table enclosures narrower than \(5\cdot10^{-11}\), and no floating-point operation determines the endpoints. The significant factor \(m^{K+1}\) is additional. Example: on a certified cell with \(m\le0.98,\xi\ge1/2,\kappa\le0.6\), one selected edge's tail at \(K=100\) is less than 0.046 of its full conditional mass; endpoint-only \((0.98)^{101}\) exceeds 0.129.

The method is useful on compact separated planar cells. It deliberately yields no artificial suppression in near-rim cells or where all three transverse poles are nearly coincident: as \(\kappa\to1\), the tilted beta concentrates at zero and its normalized moment tends to one. A useful **complete** finite-\(K\) enclosure now requires an explicit physical-mass budget for these high-\(\kappa\)/near-rim cells, rather than substituting an unweighted box count; this is not supplied here. Nor is a finite error assigned to the asymptotic three-term formula.


---

## Source: K5_MIXED_CYCLE_HYPERBOLIC_HIGH_KAPPA_MASS_BUDGET.md

# Certified physical mass of near-coincident transverse poles

For one selected edge let \(\kappa\) be the product of the other two transverse parameters \(\lambda\), with the half-edge's beta parameter maximized at 1. For \(0<k<1\), the **complete physical \(P+Q\)-normalized original variable-kernel mass** from planar triples with \(\kappa>k\) is bounded by
\[
 B(k)=\frac{56\sqrt{\pi}}{15}\,k^{-5/2}
 \left[\frac{\log(1/k)}{4}(k^{-1}-k)
              -\frac{k^{-1}+k}{2}+1\right].
\]
There is no restriction on individual planar radii, including the physical rim. This is a rigorous budget for the high-\(\kappa\) exceptional cells of the finite-cutoff conditional comparison, not a replacement for the independent low-\(\xi\) endpoint budget. For the union over all three choices, \(3B(k)\) is safe. One may instead use \(B(k)\) once for each tail inside a positive union upper.

## Hyperbolic transfer

Set \(w_i=(p_i,R_i)\in S^2_+\). Equip that hemisphere with its complete hyperbolic metric \(ds_H^2=ds_{S^2}^2/R^2\). In disk coordinates \(p/(1+R)\), the standard distance formula gives
\[
 |w_i-w_j|^2/(R_iR_j)=4\sinh^2(h_{ij}/2),\qquad h_{ij}=d_H(w_i,w_j).
\]
In the established S³ conditional coefficient at beta value 1, \(q-C=|w_i-w_j|^2/4\) and \(q+C=q-C+R_iR_j\). Thus \(H=q+\sqrt{q^2-C^2}=R_iR_j e^{h_{ij}}/2\), and \(\lambda=C/H=e^{-h_{ij}}\).

The exact half-edge beta reduction bounds its scalar elliptic integral by
\(\mathcal E\le(4/\pi)\sqrt{2/H_{yu}}\). In fact the residual elliptic integrand \(\sqrt{(1-v^2)(1-mv^2)}/(1-nv^2)\) is at most one for \(0\le n\le\sqrt{m}\), as seen by squaring and checking the resulting affine-in-\(v^2\) difference after removing a nonnegative factor \(v^2\). The entire transverse angular value \(4\mathcal E/(H_{xy}H_{xu})\) is therefore bounded by
\[
 (128/\pi) R_x^{-2}R_y^{-3/2}R_u^{-3/2}
   e^{-h_{xy}-h_{xu}-h_{yu}/2}.
\]

The original planar site density including its three anchor chord factors is
\((2/\pi)R_i^3\prod_A d(w_i,A)^{-a_{iA}} dS^2\).
In anchor order \((A_0,A_3,A_5)\), use the **site rows** \(x=(3,1,2)\), \(y=(3,2,2)\), \(u=(1,4,2)\). Thus their half-sums are \((3,7/2,7/2)\). Define the normalized Busemann scalar \(\beta_A=\log(d(w,A)^2/R)\). It has hyperbolic gradient of norm one: in the hyperboloid \(X=(1/R,p/R)\) this is \(\log[2(X_0-X_p\cdot A)]\), the logarithm of the pairing with a null direction. The factor \(R_i^{5-s_i-\sum_Aa_{iA}/2}\) cancels exactly, where \(s_i=2,3/2,3/2\) are the transverse upper's powers. With \(dA_H=dS^2/R^2\), define densities
\[
 w_i^*(w)=(2/\pi)\exp[-\tfrac12\sum_Aa_{iA}\beta_A(w)].
\]
Their log-Lipschitz constants are \(3,7/2,7/2\), respectively. The physical factor preceding their three-site product and exponential edge kernel is \(128\sqrt\pi\), since the graph fixed-anchor and moving chord constants total \(1/256\), and physical conversion multiplies \(256\pi^{3/2}\).

## The exact merged planar density integral and the exceptional volume

At one point the summed Busemann weights \(\Delta_A=\sum_i a_{iA}/2\) are \(7/2,7/2,3\). In the upper half-plane let the associated ideal anchors be \(0,\infty,1\), respectively. The exact functions \(e^{-\beta_A}\) are
\[
 \frac{z}{2(x^2+z^2)},\quad \frac z2,\quad
 \frac{z}{(x-1)^2+z^2}.
\]
Thus
\[
 \int\prod_i w_i^*\,dA_H
 =\left(\frac{2}{\pi}\right)^3 2^{-7}
 \int_{\mathbb R}\!\int_0^\infty
 \frac{z^8\,dz\,dx}{(x^2+z^2)^{7/2}((x-1)^2+z^2)^3}
 =\frac{7}{960\pi^2}.
\]
To replay the elementary contact integral, combine the two denominators with a beta parameter, shift x to complete the square, then integrate x by the Gaussian beta identity. The z integral leaves a factor \((t(1-t))^{-3/2}\); the remaining beta is \(B(2,3/2)\). The bare x,z integral is \(7\pi/60\).

If \(\kappa>k\), the two edges defining \(\kappa\) meet at a common root. Let \(r,s\) be their independent distances to that root and \(L=\log(1/k)\); then \(r+s<L\). Compare the two neighbor densities to their values at the root using their log-Lipschitz constants. The surviving exponential factor is at most \(e^{(5/2)(r+s)}\). For selected edge \(yu\), the common root is x and the two other edges both have coefficient 1, giving exactly this upper immediately. For either selected doubled edge, the other radii have costs \(2r+3s\) after accounting for their own exponential edge factors, and the remaining selected doubled edge has length at least \(|r-s|\). Thus \(2r+3s-|r-s|\le(5/2)(r+s)\) in both orders. Integrate the two hyperbolic directions and the two radii against \((2\pi)^2\sinh r\,\sinh s\,dr\,ds\), then integrate the merged contact density. The radial triangle evaluates exactly to
\[
 \int_0^L\!\int_0^{L-r}\sinh r\sinh s\,ds\,dr
 =\tfrac L2\sinh L-\cosh L+1.
\]
Bounding the remaining exponential by \(k^{-5/2}\) proves the budget.

The checker uses rational upper arithmetic for \(\log(1/k)\), \(\sqrt\pi\), and \(k^{-1/2}\), and retains the cancellation in the exact radial formula. This is an integrated physical mass budget from the full original kernel, not a raw count or an asymptotic remainder. A compact cover can use the finite-cutoff conditional moment when \(\kappa\le k\) and pay this integrated exceptional budget when \(\kappa>k\), even if the latter spans arbitrarily thin planar rims.


---

## Source: K5_MIXED_CYCLE_HYPERBOLIC_LOW_XI_FINITE_SPAN_BUDGET.md

# Exact low-height contact moment and joint low-xi finite-span budget

Let \(\xi=2B/m=R_iR_j/m\) be the chosen selected edge's conditional angle parameter and \(\kappa\) the product of the other two maximal beta-\(\lambda\)'s. For any \(k,\epsilon>0\) with \(k<1\), the original physical variable-kernel mass on
\(\{\xi\le\epsilon,\ \kappa\ge k\}\) is at most
\[
 B(k)\,\min\!\left(1,\frac{3\epsilon}{2(k-\epsilon)}\right)
 \quad (0<\epsilon<k),
\]
where \(B(k)\) is the preceding explicit high-kappa mass. This refines the low-xi budget for a whole finite-span hyperbolic stratum, including rim radii tending to zero. For \(\epsilon\ge k\) use simply \(B(k)\). The method does not yet control the independent infinite-span region \(\kappa<k\).

Indeed let the third point be the root and \(r,s\) the two hyperbolic radii to the selected endpoints (so \(r+s=-\log\kappa\le\log(1/k)\)). In the hyperbolic metric \(|\nabla_H\log R|\le1\), since \(1/R=\cosh d_H(o,w)\), with \(o\) the disk center. Consequently \(R_iR_j\ge R_{\rm root}^2 e^{-r-s}\ge kR_{\rm root}^2\); also \(R_iR_j=m\xi\le\xi\). Thus \(R_{\rm root}^2\le\epsilon/k\). The prior hyperbolic mass proof transfers both other site densities to the root without any dependence on its height, so we can now restrict the exact merged root measure to this set. Its normalized moment is
\[
 \mathbb E_{\rm merged}R^{-2}=\tfrac52.
\]
Apply Markov to \(R^{-2}-1\), whose mean is \(3/2\), to get the claimed factor.

## Exact moment check

In the preceding upper-half-plane coordinates \(R=2z/(1+x^2+z^2)\). With \(D_0=x^2+z^2,\ D_1=(x-1)^2+z^2\), the unweighted merged measure is proportional to \(z^8 D_0^{-7/2}D_1^{-3}dx\,dz\), with bare mass \(7\pi/60\). Inserting \(R^{-2}\) replaces the numerator by \(z^6(1+D_0)^2/4\). The three x,z integrals, for powers \(D_0^{-(7/2-j)},j=0,1,2\), are respectively \(3\pi/8,5\pi/24,3\pi/8\); hence the bare weighted integral is \(7\pi/24\). Each value follows from a Feynman beta parameter, Gaussian x integration, and the z radial beta integral. For direct replay, the general formula in the strictly convergent case is
\[
 \int_{\mathbb R}\int_0^\infty z^n D_0^{-a}D_1^{-b}\,dz\,dx
 =\frac{\sqrt\pi\,\Gamma((n+1)/2)\Gamma(T)\Gamma(a-T)\Gamma(b-T)}
 {2\,\Gamma(a)\Gamma(b)\Gamma(a+b-2T)},\qquad
 T=a+b-(n+2)/2.
\]
The denominator contact mass and the weighted values are independently recovered by the same identity. Numerically, for \(\epsilon=.10,k=.7\), the mass per selected edge over this entire finite-span low-xi region is \(<.002745\); at \(\epsilon=.05,k=.6\) it is \(<.009342\). No small disjointness or lattice-cell assumptions are used. Extension to infinite span cannot be done by summing these estimates: \(B(k)\) grows rather than decays as \(k\to0\), while the Markov factor eventually becomes 1.


---

## Source: K5_MIXED_CYCLE_GLOBAL_LOW_XI_AND_FINITE_CUTOFF_UPPER.md

# Global low-xi budget and a finite positive cube-cutoff upper

The finite-span restriction is removed: for every \(\epsilon\in(0,1)\) and **all** values of \(\kappa\), the physical mass of \(\xi_e\le\epsilon\) obeys a linear explicit upper, given below. A separate composition with the conditional angular bound gives a complete finite cutoff upper with no large grid or asymptotic constants. It is still loose at \(K=100\), but beats the low-order-polynomial retained bound for a few thousand terms without actually summing them.

## Site anchoring by hyperbolic Busemann transfer

Use the positive angular upper and densities from the high-kappa budget. Let \(P_A=e^{-\beta_A}\) be the normalized boundary Poisson factor in hyperbolic coordinates. Since \(|\nabla_H\beta_A|=1\), \(e^{-h(v,w)}\le P_A(v)/P_A(w)\) in either directed orientation. In the exact angular majorant apply
\[
 e^{-h_{xu}}\le P_{A_3}(x)/P_{A_3}(u),\qquad
 e^{-h_{yu}/2}\le [P_{A_0}(u)/P_{A_0}(y)]^{1/2}.
\]
Thus the underlying three density profiles now have powers
\[
 x:(3/2,3/2,1),\qquad y,u:(1,1,1)
\]
in \(P_{A_0},P_{A_3},P_{A_5}\), respectively, with prefactor \(2/\pi\) each, all hyperbolically integrable. The physical bound is \(128\sqrt\pi\) times the product of these independent profiles times the unused \(e^{-h_{xy}}\).

The height marginals \(R\in(0,1)\) of the y and u profiles have **exact density** \(1/(1+R^2)\), and the x profile has density bounded above by \(1/[2(1+R^2)]\). For verification let \(b=\sqrt{1-R^2}\), \(A=1-b^2\cos^2\theta\), \(B=1-b^2\sin^2\theta\). The hyperbolic area element is \(dR\,d\theta/R^2\). Reflect \(\sin\theta\) to its negative to replace the \(A_5\) factor by \(1/B\). Then \(A+B=1+R^2\) and \(\int d\theta/A=\int d\theta/B=2\pi/R\). The y/u marginal follows immediately from \(R/(4\pi)\int d\theta/(AB)\). The x marginal is \(R^2/(8\pi)\int d\theta/(A^{3/2}B)\le R/(8\pi)\int d\theta/(AB)\) since \(A\ge R^2\). Also retain the remaining edge via
\(e^{-h_{xy}}\le\min(R_x/R_y,R_y/R_x)\), again by \(|\nabla_H\log R|\le1\). No large-span exception remains.

Since \(\xi_e=R_iR_j/m_e\) and \(m_e\le1\), enforce \(R_iR_j\le\epsilon\) instead. On \(xy\) the two-height square integral weighted by the unused edge is exactly \(\epsilon-\epsilon^2/2\): for \(R_x\le R_y\) integrate \(R_x/R_y\) up to the smaller of \(R_y,\epsilon/R_y\). On \(xu\) or \(yu\), first integrate the spare site height with the unused edge; \(\int_0^1\min(r/v,v/r)\,dv=r(1/2+\log(1/r))\). Integrating the other selected height up to \(\min(1,\epsilon/r)\) gives \(3\epsilon/2-\epsilon^2(1+\tfrac12\log(1/\epsilon))\). Combining the marginal normalizations yields the all-span physical budgets
\[
 {\sf Rim}_{xy}(\epsilon)\le16\pi^{3/2}(\epsilon-\epsilon^2/2),
\qquad
 {\sf Rim}_{xu,yu}(\epsilon)\le64\sqrt\pi\left[\tfrac32\epsilon-\epsilon^2(1+\tfrac12\log(1/\epsilon))\right]
\]
where the latter bound applies **to each edge**. These are linear as \(\epsilon\to0\), stronger than an unweighted or threshold-logarithmic budget.

## Full finite K: integrate the conditional ratio, not a hard rim exclusion

Let \(N=K+1\), choose \(k\in(0,1)\). Pay \(B(k)\), the exact high-kappa budget, on each selected edge when \(\kappa>k\). On the complement, use \(\mathcal M_N(\xi,\kappa)\le 2/[(1-k)\sqrt{\pi N \xi}]\) and \(m_e^N \le \exp[-N(R_i-R_j)^2/4]\) from the projected chord. Also \(\xi^{-1/2}\le(R_iR_j)^{-1/2}\). Integrate this continuous majorant against the transferred marginals and unused-edge ratio.

For \(xy\), set \(R_x=tR_y\) on the ordered half of the square; by symmetry and extension of the one-height Gaussian,
\[
 J_{xy}(N)\le \min\left(\tfrac43,\ 2a(1+\log(1/a))\right),\qquad
 a=\sqrt{\pi/N}\quad(N\ge\pi).
\]
Here the integral inside the \(dt\) is at most \(\min(1,a/(1-t))\); split at \(t=1-a\) after bounding \(t^{1/2}\le1\). The uncut integral is \(4/3\).

For \(xu,yu\), taking \(r\) to be the endpoint of the unspent edge and \(s\) the other selected height gives
\[
 J_{\rm oth}(N)\le \min\left(\tfrac{14}{9},\
    \frac{3\sqrt{2\pi}}{\sqrt N}
    + \frac{4\sqrt2(2+\log N)}{N}\right).
\]
To replay the directed analytic bound, after integrating the spare height the integrand is \(r^{1/2}(1/2+\log(1/r))s^{-1/2}e^{-N(r-s)^2/4}\). On \(s\ge r/2\), use \(s^{-1/2}\le\sqrt2 r^{-1/2}\), extend the Gaussian s integral to the full line, and use \(\int_0^1(1/2+\log(1/r))dr=3/2\). On \(s<r/2\), use the exponent \(e^{-Nr^2/16}\), integrate \(s^{-1/2}\) exactly, and set \(v=\sqrt N\,r/4\). Bound \(\log(1/r)\) by \((\log N)/2+(-\log v)_+\), then use \(\int_0^\infty ve^{-v^2}dv=1/2\) and \(\int_0^1 v(-\log v)dv=1/4\). Without the Gaussian the result is \(14/9\).

Finally the complete physical cube loss satisfies
\[
 L_K\le 3B(k)+\frac{2}{(1-k)\sqrt{\pi N}}
 [16\pi^{3/2}J_{xy}(N)+128\sqrt\pi J_{\rm oth}(N)].
\]
All three angular sectors and the original rim are accounted for; there is no comparison to an unbounded remainder or discarded sector. No three-term asymptotic constant is used. The accompanying arithmetic replay gives directed high-K numerical instances.


---

## Source: K5_MIXED_CYCLE_HIGH_KAPPA_ATTENUATED_FINITE_CUTOFF.md

# Integrate the full finite-K decay also on the high-kappa stratum

The previously certified physical whole-cube upper paid the full original high-kappa cell mass \(B(k)\) for each selected edge. The region actually has useful finite-cutoff attenuation, including the physical planar rim, except at a set of very small relative volume. The sharpened upper below uses no asymptotic constant and can replace \(3 B(k)\) in the earlier complete formula.

Let \(N=K+1\), \(t=h_{\text{other }1}+h_{\text{other }2}=-\log\kappa\), and \(V(t)=\tfrac t2\sinh t-\cosh t+1\). With \(C=56\sqrt\pi/15\), define
\[
 B_N(k)=C\int_0^{-\log k}
 e^{5t/2}\min\!\left(1,
  \frac{64\,e^{t/2}}{7\,\pi^{3/2}\sqrt N(1-e^{-t})}\right)\,dV(t).
\]
Then each exponent-one or exponent-two selected edge's physical tail mass on \(\kappa>k\) is at most \(B_N(k)\). The bound is never worse than \(B(k)\) analytically (directed discretizations may take their minimum). In combination with the preceding all-span low-xi angular comparison,
\[
 L_K \le 3 B_N(k)+
       \frac{32\pi J_{xy}(N)+256J_{\rm oth}(N)}{(1-k)\sqrt N}.
\]

## Height conditional estimate

In the high-kappa proof choose the common endpoint of the two other edges as hyperbolic root. The selected endpoints' heights obey \(R_i R_j\ge R_{\rm root}^2 e^{-t}\), by the Lipschitz bound of \(\log R\). Hence the true positive finite-K relative bound obeys
\[
 m^N\mathcal M_N(\xi,\kappa)\le
 \min\!\left(1,\frac{2e^{t/2}}
                   {(1-e^{-t})\sqrt{\pi N}\,R_{\rm root}}\right)
\]
uniformly in both endpoints' orientations and both beta positions. The high-kappa proof transferred all profiles to the root with weight at most \(e^{5t/2}\), independently of its location or height. Its exact normalized contact law has moment
\[
 {\mathbb E}_{\rm root}R^{-1}=32/(7\pi).
\]
Indeed in upper half-plane variables insert \(R^{-1}=(1+D_0)/(2z)\) into \(z^8D_0^{-7/2}D_1^{-3}\,dx\,dz\). The two integrals before averaging have \(n=7\) and \(a=7/2,5/2\) with \(b=3\); both equal \(8/15\) by the already proven Feynman beta formula for these moments. Normalizing by \(7\pi/60\) gives the result. The expectation of the capped bound is no larger than the cap of its expectation. The hyperbolic radial triangle volume and exact merged density supply \(C\,dV(t)\), as in the earlier high-kappa budget. This proves the displayed attenuated bound.

For directed implementation use \(z=e^{-t}\in[k,1]\). On a rational slab \([z_0,z_1]\), retain the **exact** positive radial mass \(V(-\log z_0)-V(-\log z_1)\), multiply by \(z_0^{-5/2}\), and use the worse of the two endpoints in \(1/(\sqrt z(1-z))\), since \(\sqrt z(1-z)\) is concave on \([0,1]\). At \(z_1=1\) use capped value one. Both positive endpoint masses and their difference are directed. This avoids numerical differentiation of a small radial mass or falsely assigning zero omitted mass near exact collision.

### Directed whole-cube instances

The [replay](k5_mixed_cycle_complete_finite_cutoff_replay.cjs) gives the following strict upper bounds in the physical normalization: \(K=2048: 3.452884126\), \(K=4096: 1.809165897\), \(K=10^4: 0.793062416\), and \(K=10^5: 0.096982412\). They are independent of the asymptotic expansions and do not improve the earlier bound at \(K=100\).
