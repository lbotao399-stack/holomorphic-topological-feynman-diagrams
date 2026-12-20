# A weighted three-point factorization for \(K_{3,3}+e\)

**Scope.** Let \(G\) have bipartition \(\{0,1,2\}\sqcup\{3,4,5\}\) and extra edge \(01\). Use the positive scalar cotree periods of [Period normalization](../../../papers/I_circuits/sections/periods.tex). In particular \(q,\alpha_f\ge1\) are integers, \(\sum_f\alpha_f=5q\), all periods converge absolutely, and \(b_f=q-\alpha_f\) denotes the position exponent. Convergence implies \(0<b_f<q\), since each edge is nonbridging and its single-edge complement is connected. Impose the two endpoint balances
\[
 \sum_{f\ni0}\alpha_f=\sum_{f\ni1}\alpha_f=2q .
\]
Equivalently, each of 0 and 1 has total incident position exponent \(2q\). All convergent endpoint-balanced inputs are covered at any pole order. They need not have a trivalent star of total index at most \(q\).

## Normalization

For a graph \(H\) with \(v\) vertices and weights \(b\) such that \(\sum b=q(v-1)\), use dimension \(2q\). Write \(J_H(b)\) for the integral of \(\prod_{ij}|x_i-x_j|^{-2b_{ij}}\) with two vertices at 0 and a unit vector, and measure \(d^{2q}x/\pi^q\) at each other vertex. Then
\[
 I_q(H;q-b)=\frac{\prod_f\Gamma(b_f)}{\Gamma(q)}J_H(b).
\]
To verify the prefactor, pin the first vertex at 0 and insert \(\delta(|x_{\mathrm{fixed}}|^2-1)\) while integrating the second. Its angular integral contributes \(1/\Gamma(q)\), including the \(1/2\) from the squared-radius delta. Schwinger parametrization of the position factors and Gaussian integration yield the grounded conductance determinant. In a chart fixing one conductance, scale the integration variables by the square root of the common conductance. The products of measures and parameters have complementary scale weights by \(\sum b=q(v-1)\); the remaining scale integral of the delta is one, since \(\int_0^\infty d\rho\,\delta(|u_{\rm fixed}|^2/\rho-1)/\rho=1\) when \(u_{\rm fixed}\ne0\). Inversion \(s_f=t_f^{-1}\) of the Schwinger conductances \(s_f\) gives the resistance cotree polynomial and the above projective scalar measure. All steps use positive integrands and/or exact changes of variables.

## Factorization

For \(i=3,4,5\) set \(w_i=b_{0i}+b_{1i}\), and for \(\{i,j,k\}=\{3,4,5\}\) set \(h_{ij}=(w_i+w_j-w_k)/2\). Equivalently,
\[
 h_{ij}=\alpha_{01}+\alpha_{0k}+\alpha_{1k}-q.
\]
In particular \(h_{ij}\) is integral. Strict power counting on the triangle \(01k\) gives \(h_{ij}>0\). The five-edge subgraph \(01\) plus the four edges between \(\{0,1\}\) and \(\{i,j\}\) has cycle rank two and index sum \(4q-(\alpha_{01}+\alpha_{0k}+\alpha_{1k})\); its power counting gives \(h_{ij}<q\).

Integrate over 0 and 1 while holding \(x_3,x_4,x_5\) fixed and distinct. Inversion about \(x_5\) sends it to infinity; write \(y_i=(x_i-x_5)/|x_i-x_5|^2\) for other vertices. At each integration vertex the conformal weight is \(2q\), so the transformation factors cancel the volume Jacobian exactly. At vertex \(i=3,4\), the outside multiplier is \(|x_i-x_5|^{-2w_i}\). The remaining two-point graph has the internal edge \(01\) and the four edges from 0,1 to 3,4. Its total weight is \(4q-b_{01}-w_5\); scaling, translation and rotation therefore give \(|y_3-y_4|^{-2h_{34}}J_A\). Here \(J_A\) fixes 3,4 at unit separation, so it is also the position integral of the complete tetrahedron \(A\) on \(0,1,3,4\) with a dummy edge \(34\) of weight \(q-h_{34}\), making its total weight \(3q\). Using the inversion distance identity, the entire three-point output is
\[
 J_A\,\prod_{3\le i<j\le5}|x_i-x_j|^{-2h_{ij}} .
\]
This proof uses only an exact inversion on a full-measure domain, not a delicate limit exchanging \(x_5\to\infty\) with the integral. The remaining integral is the complete tetrahedron \(B\) on \(2,3,4,5\), with its three old edges \(2i\) and the new triangle of powers \(h_{ij}\). The total position weight of \(B\) is \(3q\). Both integrals converge: by Tonelli the positive original finite integral requires a finite inner constant \(J_A\), after which it requires finite \(J_B\). In particular all six positive weights in either tetrahedron admit the same scalar Schwinger convention. Hence in the original convention,
\[
 I_q(G;\alpha)=
 \frac{\Gamma(q)\Gamma(b_{05})\Gamma(b_{15})}
 {\Gamma(q-h_{34})\,\Gamma(h_{34})\Gamma(h_{35})\Gamma(h_{45})}\,
 I_q(A;\alpha_A)I_q(B;\alpha_B),
\]
where the new index on the fixed edge of \(A\) is \(h_{34}\), and the new indices in \(B\) are \(q-h_{ij}\). The prefactor is rational. Both tetrahedra are three-loop wheels, so the repository’s integer-index wheel evaluation places this entire slice in \(\mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(3)^2\).

## Exact checks and complement

Use edge order \(01,03,13,23,04,05,14,15,24,25\). At \(q=2\) unit indices give two unit-power tetrahedra and unit prefactor, reproducing \(36\zeta(3)^2\). At \(q=3\), the convergent input
\[
 \alpha=(1,1,2,1,2,2,1,2,2,1)
\]
has four trivalent incident sums \(4,5,5,4>3\), so this is genuinely outside the nonpositive-star slice. It has \(h=(2,1,1)\) in order 34,35,45; in each output tetrahedron the three edges with Schwinger index two form a path, and the gamma prefactor is 2. The integer-index wheel residue formula gives \(-1/6+\zeta(3)/2\) for each tetrahedron, and consequently
\[
 I_3(G;\alpha)=2\left(-\frac16+\frac{\zeta(3)}2\right)^2
   =\frac1{18}-\frac{\zeta(3)}3+\frac{\zeta(3)^2}2.
\]
For example, the residue summand for a representative path ordering is
\[
 \frac14\left(\frac1{s+1}+\frac1{s-1}-\frac2s\right)
 +\frac16\left(\frac1{(s-1)^2}-\frac1{(s+1)^2}\right)
 +\frac1{2s^3},\quad s\ge2 .
\]
The first two brackets telescope to \(1/8\) and \(5/24\); the final sum gives \((\zeta(3)-1)/2\). The Python replay computes exact partial fractions directly for the actual input tetrahedron orderings. No numerical recognition is used.

Together with the three exact \(q=3\) nonpositive-star witnesses, this provides an independent analytic realization of all four directions in the finite list \(1,\zeta(3),\zeta(5),\zeta(3)^2\) at \(q=3\): their rational coefficient determinant is \(5/72\). This is an equality of spans of the four displayed periods and the four numbers, not a numerical independence claim, nor an upper bound on the complete \(q=3\) family without other results. The \(q=2\) unit vector and this \(q=3\) vector can be added, along with their pole orders, to yield convergent endpoint-balanced examples with all four trivalent sums greater than \(q\) for every integer \(q\ge2\); each strict subgraph convergence margin and each balance is additive.

| Pole order | Endpoint-balanced labelled inputs | Also covered by nonpositive-star slice |
| ---: | ---: | ---: |
| 2 | 1 | 0 |
| 3 | 30 | 6 |
| 4 | 370 | 75 |
| 5 | 2456 | 504 |

The union of these two rigorous reductions covers 69 of 153, 1899 of 4457, and 22130 of 53034 labelled convergent inputs at \(q=3,4,5\), respectively. Both structural pieces are exact, but the remainder is not evaluated by these reductions. For example, \(q=3\) indices \((1,1,2,1,1,1,2,2,2,2)\) have trivalent sums \(4,5,5,5\), and the incident sum at vertex 0 equals 4 rather than 6. A remaining generic integral involves four effective marked points after compensating the imbalance at infinity, so the three-point covariance argument does not imply its evaluation.

## Reproduce

Run python3 verify_weighted.py with SymPy and assertions enabled. The replay verifies the convergence and matching conventions of both exact examples, independently derives the wheel residues from the explicit formula, and enumerates the balanced subset through \(q=5\). The inversion argument above provides the all-order equality.
