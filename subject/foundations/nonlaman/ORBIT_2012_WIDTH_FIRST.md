
# Absolute width-first position-space reduction of both 2012/25 quartic projections

This is a rigorous equivalent integral form for both still-undetermined pure quartic coefficients. It is not a nonzero sign certificate. Use canonical edges \(03,04,05,13,14,15,23,24\), fixed vertices \(2,5\), and \(\mathbb C^2\) position space. Rotate the fixed separation onto a real first-coordinate axis and write \(w_i\) for the holomorphic second (transverse) coordinate at vertex \(i\). Coordinates may be midpoint centered; the quartic is unaffected by the common translation phase.

## Two independent differential projections

For four dummy variables \(a,b,c,d\) in interior order \(0,1,3,4\), define
\[
T_1=(a-b)(c-d)(a^2+b^2-c^2-d^2),\qquad
T_2=(a-b)(c-d)(ab-cd).
\]
The integrated quartic in these transverse sources is \(\kappa_1T_1+\kappa_2T_2\). Put \(P_-=T_1-2T_2\), \(P_+=T_1+2T_2\). The differential operators \(P_\pm(\partial_a,\partial_b,\partial_c,\partial_d)\) applied at zero have the following exact matrix on \((T_1,T_2)\):
\[
\begin{pmatrix}96&-48\\32&16\end{pmatrix}.
\]
The entries follow by coefficient matching with the factorial weights of derivative monomials. In particular these projections are independent and testing their two integral values decides the entire quartic.

In the original position and width integrand the derivative operators insert, respectively,
\[
P_-(w)=(w_0-w_1)(w_3-w_4)\big[(w_0-w_1)^2-(w_3-w_4)^2\big],\qquad
P_+(w)=(w_0-w_1)(w_3-w_4)\big[(w_0+w_1)^2-(w_3+w_4)^2\big].
\]
This follows directly by differentiating the source exponential before completing the Gaussian. The two polynomial insertions cure marginal collisions in the width-first integral.

## Fubini and the explicit position-space form

For an edge \(e\), let \(z_e\) be its complex vector difference in the canonical orientation. Let \(\mathcal D(\bar z)\) be the signed angular coefficient in the canonical grouped fibre convention, excluding numerical normalization, so the edge contributes the one-form \([\bar z_e,d\bar z_e]\) after the width form is placed first. Every determinant row has norm bounded by a constant times \(\|z_e\|\); hence \(|\mathcal D|\le C\prod_e\|z_e\|\). For \(D=2\) in this pure convention the physical width measure per edge is \(c_e\,dc_e\) and the factor is \(e^{-c_e\|z_e\|^2}\). The positive majorant obtained by integrating widths is therefore
\[
C\,|P_\pm(w)|\prod_e\|z_e\|^{-3},
\]
since \(\int_0^\infty c e^{-c\|z_e\|^2}dc=\|z_e\|^{-4}\). This positive function is integrable over all four positions, as shown below. Consequently absolute Fubini allows the width integrations before the position integrations. With the same overall normalization and orientation as the Gaussian-first presentation, the exact two integrals are
\[
\int_{\mathbb C^8} P_\pm(w)\,\mathcal D(\bar z)\prod_{e\in E}(\|z_e\|^2)^{-2}\,d^{16}z .
\]
An overall convention-dependent constant, if used in the original heat kernels and fibre measure, is common to these and Gaussian-first; the derivative matrix above concerns the coefficients with that same normalization. The replacement is for these finitely many polynomial jets only, not the unrestricted exponential integral.

### Finite clusters: all strict inequalities

A cluster of \(k\) free internal vertices around a free point contributes radial measure of dimension \(4(k-1)\). Around either fixed terminal it contributes dimension \(4k\). A collapsed internal edge or edge to the coincident pin costs at most three powers in the majorant. In the ratios in a collision tree, an insertion factor \(w_i-w_j\) whose labels lie in the cluster supplies at least one power of its own scale; this is also true for a linear combination of the internal coordinate differences within that cluster. Smooth coefficients and terms outside the cluster do not cost powers near finite positions.

* For a free cluster, \(k=2,3\) has at most \(1,2\) edges, giving strict \(3,6<4,8\). The full free \(k=4\) cluster has four edges and baseline \(12=12\), but both insertions vanish to order at least three on that common diagonal (order four for \(P_-\)).
* For a pinned cluster \(k=1,2\), there are at most \(1,2\) collapsed edges, giving \(3,6<4,8\). For \(k=3\) there are at most four collapsed edges; equality \(3\cdot4=4k\) occurs only if both degree-three neighbors of the pin lie in the cluster together with an internal vertex of the other part. The corresponding neighbor-pair difference divides both insertions and supplies one power. For \(k=4\) there are six collapsed edges, costing 18 against dimension 16; the insertion vanishes to order at least three at a shared point of all four labels, giving strict integrability. A cluster cannot contain both distinct pins.
* These checks apply to nested simultaneous clusters: in collision-tree coordinates use the relative scale of each internal node. Each distance factors into the product of those ancestral scales with a bounded smooth nonvanishing residual norm away from deeper collision strata. Endpoint factors \(w_i-w_j\) acquire at least the ancestral scales that contain both labels; the additional linear factor \((w_0+w_1)-(w_3+w_4)\) of \(P_+\) acquires all those containing all four. Configuration-space polar blowups provide these coordinates; see D. Sinha [arXiv:math/0306385](https://arxiv.org/abs/math/0306385), §4, especially Theorem 4.4. Each radial face of dimension \(D_{\rm face}\) accordingly has exponent \(D_{\rm face}-1\) from the Jacobian, minus the edge powers, plus the orders just established. All are greater than \(-1\).

### Infinity: real four-dimensional inversion

Use a single inversion centered away from both pins, writing \(z_i=z_{\rm inv}+u_i/\|u_i\|^2\). At \(\|z_i\|=\infty\) one has \(u_i=0\). Localize using patches on the compactified sphere; finite positions can still be treated as above. For inverted variables, \(\|z_i-z_j\|=\|u_i-u_j\|/(\|u_i\|\,\|u_j\|)\) and the Jacobian is \(\|u_i\|^{-8}\). Trivalency gives a net \(\|u_i\|^{9-8}=\|u_i\|\) at each free vertex before the insertion. Bound the inserted quartic by its finitely many monomials; a monomial of multidegree \(d_i\) contributes at most \(\|u_i\|^{-d_i}\) near zero, with \(\sum d_i=4\). The origin face for a subset \(J\) of \(k\) free vertices therefore costs at most
\[
3|E(J)|+\sum_{i\in J}(d_i-1)
\le 3|E(J)|+4-k .
\]
For \(k=1,2,3,4\) the bounds respectively are \(3,5,7,12\), all strictly below \(4k\). The free collision faces in inverted charts are also integrable: at \(k<4\) strict edge-only inequalities already suffice; for \(k=4\), including when that cluster lies inside a larger origin face, both insertions still vanish on the shared moving diagonal. To see this uniformly even at its intersection with the origin face, use the real inversion difference identity: after extracting the product of inverse norms for the two labels, their original difference is a bounded smooth matrix applied to the difference of their inverted normalized positions in any chart where their shared normalized location is nonzero. For a common subcluster at the origin itself, apply the origin inequality instead. Thus the free-collision relative scale contributes the same extra vanishing factor for the two pair differences, also when nested in an origin cluster. This ensures separate integrability for all local scale variables and proves the global absolute majorant bound.

## Consequence for further calculation

This gives standard four-dimensional two-point integrals with denominator powers two and polynomial numerator, and no separate ambiguity in the order of integration for the two signed projections. If scalar position-space integration-by-parts tools are preferred, average the polynomial over the orthogonal little group of the real pin axis. The denominator and measure are invariant and the integral is already absolutely convergent. The averaged polynomial uses only longitudinal scalar components and inner products of perpendicular components: reflections eliminate pseudoscalars. They are in turn polynomials in squared pairwise distances with powers of the nonzero pin length only in fixed coefficients. This provides a finite purely scalar position-space tensor reduction. Caution: expanding into many separate distance monomials can destroy manifest absolute integrability termwise; an IBP treatment must preserve the convergent combination or introduce and remove a common regulator legitimately.
