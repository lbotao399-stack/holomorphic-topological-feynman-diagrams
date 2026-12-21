# All small-to-half ratios positive for sufficiently remote physical markers

For the original uniquely tuned distant derivative family, write \(A=35/1024\) and \(G(w)=\lim_{P\to\infty}P^2xF_P(w)\). Then \(G(w)>A w^2/25\) for **every** \(0<w\le1/2\). Moreover the normalized scaled physical response after exact linear tuning converges uniformly down to \(w=0\). Consequently for sufficiently distant finite profiles the **actual full response** is positive simultaneously on the entire punctured \(0<w\le1/2\), not just on fixed compact intervals bounded away from zero. This also holds over the nonnegative [remote-support cone](MIXED_EAR_DN_REMOTE_TAIL_PROFILE_SELECTION_RULE.md), scaled by \(M_2\), when its lower support edge is sufficiently large. No explicit distance threshold for this entire interval is asserted.

## Limiting sign certificate

Use the exact Taylor coefficient formula and the independent physical cosh / complex analytic tail strategy in [the small-ratio proof](MIXED_EAR_DN_REMOTE_LIMIT_SMALL_RATIO_CONTINUUM.md). The stronger replay retains cosh orders \(j\le14\), computes degree 240 in \(w\), and evaluates the resulting normalized Bernstein polynomial on \([0,1/2]\). Here are the two sharpened tails.

For real \(0<w\le1/2\), after integrating the original radial weight, an omitted order \(j>J\) costs at most \((A_J+M_J)(2+1/(2j))\rho(w)^{2j}\), where \(A_J=E_A c_A^{2J}\), \(M_J=E_M c_M^{2J}\), \(\rho(w)=2w/(1+w^2)\). This uses \(|\Phi|\le1\), monotonicity of the bounded covariance powers, and \(|1/\beta-2+2w^2/3|\le1/\beta+2\). Since \(\rho(w)^{2j}/w^2\le4\rho(1/2)^{2j-2}\), the total normalized tail bound is
\[
4(A_J+M_J)\left(2+\frac1{2J+2}\right)
 \frac{(16/25)^J}{1-16/25}.
\]

For the finite-cosh expression on the complex circle \(|w|=3/4\), use
\[
e^{x^2}\operatorname{erfc}x=\frac2{\sqrt\pi}\int_0^\infty e^{-t^2-2xt}dt
\]
as an entire function of \(x=w\sqrt{\beta X}\). With \(a=(\Re x)_-\), its modulus is at most \(2e^{a^2}\), and its difference from 1 at most \((2+4a)|x|e^{a^2}\) (integrate the first difference of the exponential along the straight segment). Therefore \(|\phi(x)|\le6(1+\beta)e^{a^2}\), \(|\phi(x)-1|\le12\sqrt\beta(1+\beta)e^{a^2}\). Combining these bounds with the actual \(e^{-(1+w^2)\beta}\) leaves at least \(e^{-\beta(1-|w|^2)}\) damping: \(-\Re(w^2)\beta+a^2\le|\Im w|^2\beta\). Retain the weaker positive rate \(1/4\), \((1+\beta)^2\) prefactor, and \(|1/\beta-2+(2/3)w^2|\le1/\beta+3\). For \(j=0\) use the \(\sqrt\beta\) special bound and the unit-mass marginal. For \(j>0\) use the exact finite signed coefficient norms of the covariance auxiliaries, times \((2|w|)^{2j}/(2j)!=(9/4)^j/(2j)!\). Exact positive Gamma integrals give complex-circle bound \(M<3.588\cdot10^{32}\). Cauchy's estimate gives the normalized Taylor tail at most \(12(2/3)^{241}M\).

Run `node MIXED_EAR_DN_REMOTE_LIMIT_HALF_RATIO_CONTINUUM_REPLAY.js` (a bounded, heavier rational run). It obtains the Bernstein lower above .04689833, Cauchy tail below \(1.571\cdot10^{-9}\), and real cosh tail below .000723679; the exact difference exceeds \(1/25\). The output decimal approximations are not the basis of the guard, which uses exact rational comparisons.

## Uniform transfer through zero at the exact physical tuner

To prevent illicit interchange of the \(w\downarrow0\) and large-marker limits, work in the original native variables \(b_0=t(1-R), L=tR\). Write \(\mathcal S(w,b_0)\) for the exact unpeeled covariance shape, \(S_1=k_{\rm pin}\sqrt{b_0}\) for its exact right-linear coefficient, and \(E(w,t,L)\) for the fair-ray ear after the phase \(e^{2\tau wL}\). The exact integral of \(wS_1E(0,t,L)\) is the directional linear term \(w C(a;h)\). Inside the radial integral, subtract it and divide by \(w^2\), using the identity
\[
(\mathcal S-wS_1)e^{-w^2t}E(w)/w^2
+ S_1\,[(E(w)-E(0))e^{-w^2t}+E(0)(e^{-w^2t}-1)]/w .
\]
This decomposition is made at the fixed source for all \(w\); for a mixture of shells the subtracted linear coefficient vanishes only after integration at the exact common tuner.

For \(0\le w\le1/2\), the weighted normalized first shape \((\mathcal S-wS_1)/w^2\) has continuous extension at 0 by its exact shape expansion, and an absolute bound \(C(b_0+b_0^2+b_0^{5/2}+b_0^4)e^{2wb_0}\), from the same physical Wick and phase estimates as the remote quadratic proof. The fair ear is even, so \(E(w)-E(0)=w^2\int_0^1(1-s)E''(sw)ds\); its derivatives are bounded pointwise by a fixed polynomial in \(t\), the phase \(e^{2wL}\), and the threshold Gaussian \(W=\sqrt{L/d}e^{-LP^2/(16d)}\), uniformly for fixed-size translated bumps and all sources in a collar of 2. The last difference uses \(|e^{-w^2t}-1|\le w^2t\). Thus the terms with restored damping use \(e^{-t(1+w^2)+2w(b_0+L)}\le e^{-t/4}\), and the last term already retains \(e^{-t}\).

Now put \(L=z/P^2\) (or \(L=z/p^2\) for a single threshold \(p\)); the radial prefactor is bounded by \(1/(b_0\sqrt L)\), whose \(b_0\downarrow0\) singularity is integrable against the normalized shape or \(S_1\). The scaled \(\sqrt L\)-density leaves the same integrable Gaussian envelope in \(z,d\), with no \(w\) dependence. Pointwise at each interior \(b_0,z,m\), the scaled convolutions **and their first two mean derivatives** converge uniformly on bounded mean intervals by the paired threshold Gaussian formula; integrated twice in \(w\), this gives uniform convergence of the ear differences including their continuous normalized extensions at zero. The exact shape is independent of the translating marker, continuous at zero after the displayed subtraction. Dominated convergence of the supremum of the integrand differences now proves uniform convergence of the scaled normalized response on the closed interval, allowing the source to tend to 2. At an actual exact tuner it equals \(P^2xF_P(w)/w^2\), and for \(w>0\) the limit agrees with \(G(w)/w^2\) from the already derived fixed-ratio formula. Positivity of the limit with uniform margin transfers to all \(0<w\le1/2\) for sufficiently distant finite translated markers.

For the unbounded remote-support cone, apply this proof to individual shells with distance \(p\), source \(a_H\) fixed throughout the superposition. The convergence and bounds just established hold uniformly as \(p\ge P\to\infty\) while \(a_H\to2\) uniformly, and the scaled signed remainders are bounded by a constant times \(p^{-2}\). Fubini against the nonnegative \(H(p)\,dp\) is therefore valid. Its exact total linear coefficient vanishes at the common tuner, so the same uniform margin transfers with normalization \(M_2\). No center, label, or regulator changes are made.
