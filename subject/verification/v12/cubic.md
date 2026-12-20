# Cubic contacts in §9

Independent AI review of 9.13–9.23 at the ordered normalization of the [text](../../foundations/text/sections/s09_quantization.tex). [Exact replay](cubic.log) uses the standard library.

## Parity and one-loop selection

For the ordinary Lie field $\Phi$ in 9.18, $|\Phi|=1$, $|\mathcal I|=3\equiv1$ and a pair has parity $0$. The BV identification in 9.11 requires $D$ odd. The even-$D$ instances $H=2,T=0$ and $H=1,T=1$ still give alternating tensor identities. Their vanishing alone does not realize the stated odd cubic as a BV interaction at even $D$.

At positive loop order a dangling tree would violate the local count on the cycle core. Thus at one loop every vertex has valence two. On the $H+1$ cycle the loop current ranges over the affine simplex of partial source sums, whose oriented volume is $(-1)^H\Delta/H!$ in the order of 9.13. The oriented paired loop has stabilizer of order $H+1$ and the self-paired loop of order $2(H+1)$. External odd transposition cancels the determinant character, so the multiplier of the paired supertrace is

$$
N^{(H)}\frac{(H+1)!}{H+1}\frac{(-1)^H}{H!}\Delta=(-1)^H N^{(H)}\Delta .
$$

The self-paired loop gives half this multiplier. With real directions present, the odd Pfaffian order kills one loop. Two or more real directions kill every positive loop by the Pfaffian square. With pair weight one and vertex weight at most one, the remaining weight is bounded by $|V|-|I|=1-n$ and by $\mathrm{wt}(\mathcal O)-n$ with an operator insertion. This proves the nonnegative-weight assertion independently of the cubic.

## Two loops

A two-loop core has total excess valence two. Two edge-disjoint cycles would require $2(D+1)>2D+1$ edges. The core therefore has two trivalent junctions joined by three paths. The complement of any path has length at least $D+1$, so $1\le\ell_k\le D$. Conversely every proper one-cycle subset meets that bound and a two-cycle subset needs all three paths. This gives 9.14 and 9.21. There are $2D-2$ bivalent vertices, each with one external field. The junctions have zero external momentum.

Order each bivalent cubic by incoming, external, outgoing half-edges, and each junction by path order. The three unsubdivided edges have Wick sign $(-1)^{3+2+1}=1$ when acting by left derivatives from the right. Prepend successive bivalent vertices in reverse path order. Each new cubic introduces one external letter. Moving it past the outgoing half-edge and the old pair costs three transpositions. Reversing these three half-edges to form the new pairs costs another three. All crossings of intact pairs are even. The sign remains $+1$. The ordered tensor consequently has the path order $R_k=\operatorname{ad}_{x_{v_{k,1}}}\cdots\operatorname{ad}_{x_{v_{k,\ell_k-1}}}$ of 9.18. The $3!$ assignments cancel $1/6$ at each vertex. Labelled vertices and edges cancel their factorials except for junction reversal and equal-path permutations, giving $|\operatorname{Aut}\Theta|=2\prod_j(\text{multiplicity of length }j)!$. The remaining leg permutation gives $\operatorname{sgn}(\tau)$.

This derives the tensor multiplying the stated $N_2$ and $N_2^{(1)}$ in the two polarizations. At $T=0$ the overall $N_2$ is the [chosen convention](../../foundations/anomaly2/ANOMALY2.md) of 9.18. For $T=1$ and even $H$, the local physical heat multiplier at two loops is $1/(2^{2H+2}\pi^{2H+1})$, and the ordered cycle factor is $(-1)^{\binom H2}=(-1)^{H/2}$. The integrated identity of [the BV review](bv.md) gives

$$
[Q_0\mathcal O_2]_{\rm red}=-[Q_1\mathcal O_1+Q_2\mathcal O_0]_{\rm red}.
$$

At $T=1$, $Q_1=0$. At $T=0$ both lower curvatures must vanish for the stated implication.

At $H=3,T=0$ there are four external momenta at every positive order by $3|V|-2|I|=4$. Their sum vanishes. For the first three independent momenta the change of frame from coordinate momenta has determinant $\Delta$. The $n$ holomorphic cycle blocks give $\Delta^n$, and polynomiality extends the result to singular frames. Exchanging two of the four momenta changes $\Delta$ by $-1$. The odd fields supply one further minus sign. Thus the colour tensor transforms by $\operatorname{sgn}(\tau)^{n+1}$. For reductive algebras the centre drops out of every cubic and the semisimple invariant alternating four-tensors vanish by the exterior description of Lie algebra cohomology, with primitive degrees odd and at least three. This proves 9.19(ii), including every even order. At $n=2$, 9.15 with balanced momenta gives $-\Delta^2/432$ and $0$ on $133,223$, respectively. Division by four gives the coefficient $-1/1728$. At $H=2,T=0$ the two balanced momenta have rank at most one. At $H=1,T=1$ the exchanged paths of $122$ give two junction transpositions, so the symmetric colour and momentum factors cancel under alternation.

## 9.15 and 9.22. One determinant for both kernels

Use the path labels and source columns of 9.15. Write $T_k$ for path resistances, $\gamma_k=T_k^{-1}/\sum_{\substack{j\\\mathrm{paths}}}T_j^{-1}$ and $s_{k,j}$ for the fraction of resistance after vertex $v_{k,j}$. The three paths have the same voltage drop. Subtracting the successive source jumps from their weighted mean currents gives their first currents

$$
I_k=\gamma_k\lambda_\star-\sigma_k,\qquad
\sigma_k=\sum_{\substack{1\le j<\ell_k\\\mathrm{internal\ vertices}}}s_{k,j}\lambda_{v_{k,j}},
\qquad \lambda_\star=\lambda_w+\sigma_1+\sigma_2+\sigma_3 .
$$

In the two ordered current blocks the path columns of the derivative are $(\hat\gamma-\hat e_k)\otimes\lambda_{v_{k,j}}$, with $\hat\gamma=(\gamma_1,\gamma_2)$, $\hat e_1,\hat e_2$ the two coordinate vectors and $\hat e_3=0$. At $T=0$ the two first columns are additionally $\hat e_1\otimes\lambda_\star,\hat e_2\otimes\lambda_\star$. At $T=1$ the real form supplies both $d\gamma$ differentials. Indeed the two loops $P_1-P_3,P_2-P_3$ have metric with diagonal $T_1+T_3,T_2+T_3$ and off-diagonal $T_3$. Its inverse gives

$$
\rho_2=\frac{(-1)^{\ell_2-1}\,\iota_E(dT_1\wedge dT_2\wedge dT_3)}
{2(T_1T_2+T_2T_3+T_3T_1)^{3/2}}
=\frac{(-1)^{\ell_2-1}d\gamma_1\wedge d\gamma_2}
{2\sqrt{\gamma_1\gamma_2\gamma_3}} .
$$

Instead of polynomial divisibility, change the two-dimensional frame to the two path vectors. Their determinant and the coordinates of the third are

$$
\det(\hat\gamma-\hat e_1,\hat\gamma-\hat e_2)=\gamma_3,\qquad
\hat\gamma=-\frac{\gamma_1}{\gamma_3}(\hat\gamma-\hat e_1)
-\frac{\gamma_2}{\gamma_3}(\hat\gamma-\hat e_2).
$$

The determinant acquires $\gamma_3^H$ and the two extra columns at $T=0$ contribute another $\gamma_3^{-1}$ because their holomorphic vector is the same. Put $\bar\ell_k=D-\ell_k$. Exactly $\bar\ell_1,\bar\ell_2$ columns of path three must enter the first and second blocks respectively. The scalar dependence is therefore

$$
\gamma_3^{D-1}\left(-\frac{\gamma_1}{\gamma_3}\right)^{\bar\ell_1}
\left(-\frac{\gamma_2}{\gamma_3}\right)^{\bar\ell_2}
=(-1)^{\ell_3-1}\prod_{k=1}^3\gamma_k^{\bar\ell_k}.
$$

The shuffle contributes $(-1)^{(\ell_2-1)\bar\ell_1}$ and the signed split $\operatorname{Sp}$ of 9.15, with the additional sign $(-1)^{H-1}$ from the second leading column at $T=0$. The determinant is affine in the entire vector $\sigma_k$ for each path separately. Indeed if both leading vectors are replaced by any vector in the span of that path's columns, their combination with the path's two-dimensional coefficient lies in the span of the same path columns. The quadratic term vanishes. Independent uniform ordered path simplices thus replace $\lambda_\star$ by $\bar\lambda_\star$, since $\mathbb E s_{k,j}=(\ell_k-j)/\ell_k$.

The complementary tree minor including its shuffle has sign $(-1)^{\ell_2-1}$ in this path order, seen by omitting the last edge on paths one and two and resolving the internal incidence rows successively. This gives $(-1)^{(\ell_2-1)H}$ in the holomorphic determinant. Grouping the two current rows costs $\binom H2$ swaps. Pulling the three path resistances to the front costs $2(\ell_1-1)+(\ell_2-1)$ swaps. Replacing the three resistances by the common effective resistance and $\gamma_1,\gamma_2$ preserves orientation. The resulting sign exponents modulo two are

$$
\begin{array}{ll}
T=0&(\ell_2-1)(H+1+\bar\ell_1)+\binom H2+\ell_3-1+H-1
\equiv\binom{H+1}2+\ell_1\ell_2,\\
T=1&(\ell_2-1)(H+2+\bar\ell_1)+\binom H2+\ell_3-1
\equiv\binom H2+\ell_1\ell_2+1 .
\end{array}
$$

The simplex volumes give $\prod_k1/(\ell_k-1)!$. The remaining positive factors are

$$
T=0:\quad\frac{\prod_k\bar\ell_k!}{(H+1)!},\qquad
T=1:\quad\frac{\prod_k\Gamma(\bar\ell_k+1/2)}{2\Gamma(H+3/2)} .
$$

This gives both closed formulas with the published signs.

## 9.23 without the universal detector

Let $H=2,T=1$. The two kernels of 9.22 divided by their automorphism orders give $\pi(-3,2)/240$ times the two momentum brackets. For the trace pairing expand every commutator in the two junction traces. The identity on matrices with components in the standard basis of matrix units contracts a trace-dual pair by joining two different traces or cutting one trace into two. Empty traces contribute $N$ and single external letters have zero trace. The central generator drops out at each cubic. [cubic.py](cubic.py) compares all 18 resulting coefficients with [Paper II, eq. complete-theta-colors](../../../papers/II_supercharges/sec5_five_anomaly.tex). Both tensors are $-W_\Theta$. Since both orientations contract the same alternating tensors, a nonzero evaluation fixes each relative permutation sign independently of the Lie algebra.

To detect the class directly, take commuting Cartan inputs $x,x,y,y$ with momenta $(1,0),(0,1),(-1,0),(0,-1)$. Denote the three root charges by $\alpha,\beta,\gamma$, with $\alpha+\beta+\gamma=0$. A zero charge at a junction leaves at most one independent charge. For $133$ the alternating momentum-colour factor is the determinant with columns consisting of the momentum times the second charge stacked over the momentum times the third charge. Each block contributes the two permutations of its slots. Thus

$$
\begin{aligned}
133:\quad
(2!)^2\det\begin{pmatrix}\beta(x)&-\beta(y)\\\gamma(x)&-\gamma(y)\end{pmatrix}^{2}
&=4\big(\alpha(x)\beta(y)-\alpha(y)\beta(x)\big)^2,\\
223:\quad
\tfrac12\left(0-4\big(\alpha(x)\beta(y)-\alpha(y)\beta(x)\big)^2
-4\big(\alpha(x)\beta(y)-\alpha(y)\beta(x)\big)^2\right)
&=-4\big(\alpha(x)\beta(y)-\alpha(y)\beta(x)\big)^2.
\end{aligned}
$$

The second line polarizes the first charge block at $\alpha,\beta$. Its value at $\alpha+\beta=-\gamma$ is zero. Hence the coefficient per ordered triple, before the two junctions, is

$$
\frac{\pi N_2^{(1)}}{240}\big(2(-4)-3(4)\big)
\big(\alpha(x)\beta(y)-\alpha(y)\beta(x)\big)^2
=-\frac{\pi N_2^{(1)}}{12}
\big(\alpha(x)\beta(y)-\alpha(y)\beta(x)\big)^2 .
$$

Choose a compact real form and its positive invariant inner product. Every invariant nondegenerate form on a complex simple algebra is a scalar multiple, and six cubic tensors with seven inverse pairings scale by the inverse scalar. For unit root vectors in the associated Hermitian metric, the bilinear dual root vector is the compact conjugate. The two junctions give the squared absolute value of the same structure constant. Take $x,y$ in the imaginary compact Cartan so all root charges are real. Adjacent simple roots have a sum which is a root and bracket nontrivially. In rank at least two choose $x,y$ dual to those simple roots. Every term has one sign and at least one is nonzero.

Every Chevalley–Eilenberg boundary vanishes on these commuting plane waves. Every total derivative vanishes by momentum balance. Together with closedness this proves $[\omega_2]\ne0$ for every complex simple algebra other than $\mathfrak{sl}_2$ in the local quotient. The trace-metric test for $\mathfrak{sl}_3$, $x=\operatorname{diag}(1,-1,0)$, $y=\operatorname{diag}(0,1,-1)$, has twelve junction products $-1$ and determinant squares $9$, giving $\omega_2/(\pi N_2^{(1)})=9$.
