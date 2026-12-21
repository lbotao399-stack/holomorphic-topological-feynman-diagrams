# Effective all-ratio joint-small wheel guard and unconditional compact localization

For the phase-stripped complete physical Q/8 wheel in reduced Euler units, one has the strict finite guard
\[
 F(a,b)<0\qquad \text{if }a,b>0,\ \max(a,b)\le 2^{-220}.
\]
This is independent of any stronger finite small-simplex guard. Combining it with the effective weak-face remainder and the prior all-survivor strong half-plane makes the possible nonnegative set explicitly contained in \([2^{-95000},100]^2\). This is a coarse localization, not a global sign theorem.

## Exact row powers and uniform estimates

By reflection put \(a=p\epsilon,\ b=\epsilon,\ 0<p\le1\) and \(0<\epsilon\le1/4\). With the same original source row notation \(m,n,M,N,\nu,\nu',i,j,h,i',j',h'\) as in the effective weak-face proof, write
\[
 u=px+y,\quad v=p(1-x)+1-y,\quad
 A=pxy,\quad A'=p(1-x)(1-y).
\]
The split stars are exactly \(\epsilon u[z+\epsilon A/u]\) and \(\epsilon v[1-z+\epsilon A'/v]\), with \(0\le A/u,A'/v\le1\). The original outer monomial and the two overall star powers leave the rate factor
\(\epsilon^{m_z+n_z-1}p^{i+i'}\). This follows directly from \(M+N+k+l=18\) and \(\nu+\nu'=21-M-N\).

For the angular coefficient \(J_{kl}\), place \(T=\epsilon(1+p+p\epsilon)\), \(\eta=1/(1+T)\). The positive Euler integral with endpoint powers \(l+1/2,5-l\) and inverse exponent \(k+3/2\) has a uniform bound \(2^{40}\epsilon^{-[k+l-9/2]_+}\) after including the bounded factor \((T/(\epsilon(1+b)))^k(T/(\epsilon(1+a)))^l\). Indeed \(T\in[\epsilon,(9/4)\epsilon]\), and \(1-\eta\ge\epsilon/2\), so on the Euler endpoint half the inverse weight is bounded by a shift of at least \(\epsilon/4\); the primitive growth denominator is at least \(1/2\) because \(k+l-9/2\) is half integral. Use the elementary shifted primitive bound as in the weak-face calculation, \(\beta_k\le1\), and \((T/\epsilon)^{k+l}\le3^{10}\). Thus
\[
 J_{kl}\le 2^{40}\epsilon^{\min(k+l,9/2)}.
\]
For \(k+l\le3\), the normalized \(J_{kl}/\epsilon^{k+l}\) has a finite \(\epsilon=0\) value and both it and its first \(\epsilon\)-derivative have bounds \(2^{30}\), uniformly in \(p\). To check the derivative at \(\eta=1\), one Euler derivative leaves terminal exponent \(5-l-(k+3/2)-1=5/2-k-l\ge-1/2\); the factor \(k+3/2\) is bounded, and the remaining elementary prefactors and their \(\epsilon\)-derivatives have bounded products with \(k+l\le3\).

On \(z\le1/2\), the dark factor after \(\epsilon v\) is bounded between \(1/2\) and \(5/4\), costing at most \(2^7\). The bright shifted primitive extracts at most \((\epsilon A/u)^{-g}\), where \(g=[9/2-m_x-m_y]_+\), at cost \(2^{10}\). The exact total \(\epsilon\)-power lower in this half is therefore
\[
 E_{\rm bright}=\min(k+l,9/2)+m_z+n_z-1-g.
\]
In the opposite half exchange \(m,n\). The independent original-source replay checks all 16810 rows: precisely 832 are leading, with \(E_{\rm bright}=E_{\rm dark}=2\), both gains zero, \(k+l\le3\), and both unshifted \(z\)-endpoint exponents at least \(-1/2\); all other row-half powers are at least \(5/2\). Thus no logarithmic borderline exponent was silently classified as a power.

For completeness the remaining \(x,y\) integrals have a uniform \(2^{20}\) bound for both types at every positive \(p\). On the lower \(y\) half the complementary \(v\ge1/2\), and on the upper half the analogous \(u\ge1/2\); the fixed factor costs at most \(2^7\). For a bulk term the possible lower half gain from the shift \(y+px\) is \([9/2-m_x-m_z]_+\), leaving nonnegative \(x\)- and \(p\)-exponents (the affected \(x\) exponent is \(m_z+1/2\) when active). For the true bright layer, the \(p,x,y\) factors after \((A/u)^{-g}\) have respectively exponents \(m_y+1/2+i'\), \(m_y+1/2\), \(m_x+1/2\); the new \(u\)-exponent is \(6-m_z\). The same \(y\)-shift gain leaves \(M-4\) on \(x\) when active; the upper half gain strips only the complementary variables and leaves \(1+m_y+n_z\) on \(p\) when active. These are all nonnegative. Every primitive comparison is the elementary split at the positive shift with a half-integer primitive denominator, so costs at most \(2^{10}\) per \(y\) half, plus the \(2^7\) opposite-star comparison. The incoming layer is the reflection. In particular the bound does not degrade as the ratio \(p\) tends to zero. Including angular and both \(z\)-halves, each nonleading row per unit source coefficient is therefore at most \(2^{80}\epsilon^{5/2}\).

## Leading-row error and finite guard

For a leading row no endpoint gains are extracted. After factoring its \(\epsilon^2\) rate power, its normalized angular coefficient changes by at most \(2^{30}\epsilon\). The remaining shifted \(z\)-integral differs from its unshifted one by at most \(2^{24}\sqrt{\epsilon}\), uniformly in \(x,y,p\) after the fixed \(u^{-\nu}v^{-\nu'}\) weights are factored out. On \([\epsilon,1-\epsilon]\), both relative shifts are \(\le1\), and the multiplicative change is bounded by \(2^{16}\epsilon(1/z+1/(1-z))\); both base endpoint exponents are \(\ge-1/2\), so the integral of this change is bounded by a universal multiple of \(\sqrt{\epsilon}\). On \(z<\epsilon\) the unshifted density has at worst an inverse square root. A positive bright inverse exponent can only decrease the shifted bright factor there. For a nonpositive bright inverse exponent, bound the shifted positive power by \((2\epsilon)^{|\nu|}\), multiply the unshifted numerator \(z^h\), and integrate the collar; this remains \(O(\sqrt{\epsilon})\) with the same coarse \(2^{24}\) constant. The opposite endpoint is reflected. Multiplying by the uniform \(x,y\) bound shows that the normalized leading-row error is at most \(2^{80}\sqrt\epsilon\) per unit coefficient. With \(\|Q\|_1<2^{21}\),
\[
 \left|\epsilon^{-2}F(p\epsilon,\epsilon)-L_{\rm small}(p,1)\right|
 \le 2^{101}\sqrt\epsilon .
\]
The exact prior arbitrary-ratio leading theorem gives \(L_{\rm small}(p,1)\le-5308416/124479355<-1/32\). The margin remains valid for this normalization by degree-two homogeneity of the published simplex-normalized leading coefficient. When \(\epsilon\le 2^{-220}\), the displayed error is at most \(2^{-9}\), proving the claimed finite guard.

The old leading margin is the pinned public [all-outer-boundary exclusion, joint small subsection](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/574934889df25e1d9e47c2724cddc9ac6bf870f3/explore/ht-frontiers/H2_wheel/balanced_complete_marginal_sign/all-outer-boundaries-negative.md). The independent source-from-scratch rate-power audit `-replay.py` completed EXIT0; its exact margins check the applicability of the elementary estimates, not the conclusion by numeric sampling.

## Effective compact box and all-line applicability

Set \(b_0=2^{-220}\), \(b_1=100\) in the separate proved quarter-power weak-face estimate. Its \(D=2+b_1+1/b_0<2^{221}\), and the exact weak-limit gap exceeds \(1/(1000D^6)>2^{-1336}\). For \(0<a\le2^{-95000}\), its uniform error is \(<2^{-1529}\) on this survivor range by \(\|Q\|_1<2^{21}\). For \(b<b_0\) use the new joint-small guard, and for \(b\ge100\) the previously public all-survivor strong half-plane. Hence the whole \(a\le2^{-95000}\) slab is strictly negative, and the reflected slab is identical. This gives the explicit localization at the top of this note with no reliance on a stronger \(10^{-4}\) small guard. For a common log radius, \(95000\log2<70000\) (e.g. \(\log2<5/7\) directly from the positive exponential series) and \(\log100<70000\). Thus \(R=70000\) is an unconditional, deliberately coarse input to the separate uniform log-line Jensen bound. It does not rule out actual zeros or positive islands in the central compact shape region, and it does not sign the entire outer period.
