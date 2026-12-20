# All orders in the ordered gluon pole

Use the $\tilde J J\to{:}\tilde J^{m+1}{:}$ channel and the three bulk vertices of [§3](CELESTIAL.md). Each output comes from one linear defect coupling. Keep a single longitudinal translation, with the defect positions otherwise independent along the line. The argument applies to the bare connected graphs with those vertices and holomorphic jets. It makes no claim about additional vertices, finite counterterms or other OPE channels.

## Exclusion at the integrand

At the transverse coordinates $v^1,v^2$ of a bulk vertex, two distinct propagators ending on the defect see the same transverse differences. In either transverse coordinate $v^i$ their ordered one-forms satisfy

$$
(d\bar v^i-\bar v^i\,d\log t_e)
\wedge(d\bar v^i-\bar v^i\,d\log t_{e'})
=\bar v^i\,d\bar v^i\wedge d\log(t_e/t_{e'}).
$$

The right sides for $i=1,2$ wedge to zero. Holomorphic differentiation of the scalar Gaussians preserves the zero. This test needs neither bulk-cycle admissibility nor the form of an axion internal edge.

Denote the numbers of $\mathcal B\mathcal A\mathcal A$, $\eta\mathcal A\mathcal A$ and $\tilde\psi\mathcal A\psi$ vertices by $n_B,n_\eta,j$. There are $n_B-1$ internal gauge pairs, $m+1$ spokes and one ghost. Counting $\mathcal A$ legs gives

$$
2n_B+2n_\eta+j=(n_B-1)+(m+1)+1,
\qquad m+1\le n_B+n_\eta+j=m+1-n_\eta .
$$

Consequently $n_\eta=0$, and every vertex has exactly one spoke. Every matter vertex has used its only gauge leg. All its remaining lines form closed matter components disconnected from the vertex with the external $\mathcal B$. More generally a detached component has an independent longitudinal translation. Its incidence kernel survives grounding one vertex elsewhere, killing the top longitudinal coefficient. Thus $j=0$.

Each gauge vertex has one remaining $\mathcal A$ leg, used either for the ghost or for a pair with an internal $\mathcal B$. Direct each such edge from $\mathcal A$ to $\mathcal B$. There is precisely one start at the external $\mathcal B$ and one end at the ghost. A directed cycle would be a separate component. This leaves exactly the path with one spoke at each vertex. For labelled internal vertices and a specified start this gives $m!$ connected assignments, a single graph after relabelling.

The longitudinal tree determinant has absolute value one. The transverse moment calculation and its conversion to the ordered colour tensor follow the [current integral and source recursion](../../../explore/line-defects/higher_f/README.md). Thus the exclusion argument extends the graph part of the [celestial graph proposition](../../foundations/text/sections/s10_worked.tex) to every $m$, in the stated sector. The normalization remains that of [equation (V)](CELESTIAL.md), with $\kappa=1/(16\pi^2)$.

## One common displacement and colour

Take input Taylor weights $P^r/r!$, $Q^t/t!$ for the transverse modes $r,t$. Evaluate the ordered output symbol on $\tilde J_d[k]=X_d\,\xi^k$ with the same colour covector $X$ and transverse displacement $\xi$ at all spokes. This is a linear evaluation on the ordered products. The spoke currents satisfy the terminal conservation law. Therefore

$$
\prod_{i=0}^{m}\left(
\sum_{\substack{k_i\in\mathbb Z_{\ge0}^2\\\mathrm{transverse\ jets}}}
\frac{y_{s_i}^{k_i}\xi^{k_i}}{k_i!}\right)
=\exp\!\big((P+Q)\cdot\xi\big).
$$

The two contributions to the sign are the minus in $f^{(m)}$ and the minus in the ordered colour tensor $K^{d_0\cdots d_m}_{ab}$. With $K^{ab}$ the inverse colour pairing, contract the right colour index against a vector $Y^b$ satisfying

$$
K^{ac}f^d{}_{cb}X_dY^b=\lambda Y^a .
$$

Here $\lambda$ is the eigenvalue of the indicated endomorphism. The fan integral without current insertions is $\det(P,Q)^m/((m!)^3(m+1))$ in the stated order. The whole positive-order pole on this vector is

$$
\begin{aligned}
&\frac{e^{(P+Q)\cdot\xi}}{z} f^d{}_{ab}X_dY^b
\sum_{\substack{m\ge1\\\mathrm{loop\ orders}}}
\frac{(\hbar\kappa\lambda\det(P,Q))^m}{(m!)^3(m+1)}\\
&=\frac{e^{(P+Q)\cdot\xi}}{z} f^d{}_{ab}X_dY^b
\left[{}_0F_2\!\left(\,;1,2;\frac{\hbar\lambda\det(P,Q)}{16\pi^2}\right)-1\right].
\end{aligned}
$$

The series on the first line gives the definition of the generalized hypergeometric function on the second line after adding its constant $1$. For $\mathfrak{sl}_2$ take $X=K(h,\cdot)$ and the basis $e,h,f$ with $[h,e]=2e$, $[h,f]=-2f$, $[e,f]=h$. Invariance gives $K^{ac}f^d{}_{cb}X_dY^b=[Y,h]^a$. The eigenvalues in this order are $-2,0,2$. The Cartan vector has zero pole and the two root vectors have opposite odd-order corrections relative to their tree coefficients.

[Replay](polarized.log) from `python3 -B polarized.py` checks the longitudinal enumeration including detached cycles, and the Taylor coefficients against both step orders of [the published recurrence](../../../explore/line-defects/higher_f/coefficients.py) through order eight.
