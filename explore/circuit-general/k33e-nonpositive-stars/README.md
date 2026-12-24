# Exact five-loop periods on nonpositive-defect stars of \(K_{3,3}+e\)

The repository's [existing all-integer scalar span theorem](../three-stars/periods.md), already present in commit `4039247`, uses a different triangle-function reduction with common finite parts. The results here give independent direct and termwise absolutely convergent routes on screened inputs. They neither claim a new determination of the span nor presume that the older exact values were unknown.

**Scope.** Let \(G\) have bipartition \(\{0,1,2\}\sqcup\{3,4,5\}\) and extra edge \(01\); let \(U_G=\sum_{\mathcal T}\prod_{f\notin\mathcal T}t_f\) be the cotree polynomial. Use the scalar convention of [Period normalization](../../../papers/I_circuits/sections/periods.tex): \(I_q(G;\alpha)=\int t^\alpha U_G^{-q}\,d\log t\) in a positive projective edge chart, with integer \(q,\alpha_f\ge1\), \(\sum_f\alpha_f=5q\), and absolute convergence. We require a trivalent vertex whose three incident powers sum to at most \(q\). This is an exact scalar subfamily, not an all-word or full-core reduction. No regulator and no numerical recognition of constants are used.

## Reduction

Let the powers on the three star arms be \(a,b,c\), and write \(x,y,z\) for the new triangle resistances \(01,02,12\) in the order of the star neighbours. The positive Y–Δ change of variables is
\[
 (t_a,t_b,t_c)=\frac{(xy,xz,yz)}{S},\qquad S=x+y+z.
\]
It is a diffeomorphism of positive orthants, homogeneous of degree one. Set \(D=\operatorname{diag}(1/t)\). The matrix-tree identity writes \(U_G=(\prod_f t_f)\det(BDB^{\mathsf T})\) for a grounded incidence matrix \(B\) with the ground chosen outside the star. The pivot in the eliminated node is \(S^2/(xyz)\). Eliminating it by a Schur complement gives triangle conductances \(1/x,1/y,1/z\). Since \(t_at_bt_c=x^2y^2z^2/S^3\), the resulting cotree identity is \(U_{G_{\triangle}}=S U_G\). The log derivative matrix of the star transform is \(M-\mathbf1(x,y,z)/S\), with rows of \(M\) equal to \((1,1,0),(1,0,1),(0,1,1)\); \(\det M=-2\) and \(M^{-1}\mathbf1=\frac12\mathbf1\). The determinant lemma gives log Jacobian \(-1\). Fixing an edge outside the star as projective chart makes the positive absolute Jacobian computation immediate.

Put \(k=q-a-b-c\ge0\). The transformed numerator in logarithmic measure is
\[
 x^{a+b}y^{a+c}z^{b+c}\,S^{k}.
\]
Expand \(S^k\) by the multinomial theorem. For each \(i+j+\ell=k\), define \(A=a+b+i,\ B=a+c+j,\ C=b+c+\ell\). The coefficient of the resulting scalar interval term is \(\binom{k}{i,j,\ell}\). All coefficients, all densities and all chart variables are positive. Thus diluting the integral into this finite sum does not rely on convergence of differences: every term converges when the original period converges.

If the star is at vertex 2, its replacement has edges \(34,35,45\) and the resulting graph is the **simple** complete \(K_5\). The formula above already evaluates the original period as a finite sum of \(K_5\) periods at the same pole order. This is the graph on five vertices, not one of the larger graphs listed separately as \(K_5\)-cored.

If the star is at one of vertices \(3,4,5\), set its neighbours in order \(0,1,2\), so \(x\) is parallel to the old edge \(01\), of power \(d\). For each term apply parallel reduction with \(x=r/(1-u)\), \(t_{01}=r/u\), \(0<u<1\). Then \(U_{G_\triangle}=(x+t_{01})U_{K_5-e}\) and the exact edge exponent and beta integral are
\[
 \beta_{01}=d+A-q,\qquad 
 \mathrm B(q-d,q-A).
\]
Thus the answer is
\[
 \sum_{i+j+\ell=k}\binom{k}{i,j,\ell}
 \mathrm B(q-d,q-A)\,
 I_q(K_5-e;\ d+A-q,\ B,\ C,\ \text{unchanged powers}).
\]
Here \(A\le q-c<q\), and \(d<q\) follows from convergence by sending only the extra edge to infinity. Convergence at a single small reduced resistance requires \(d+A-q>0\), since the merged edge is in a spanning tree and the reduced \(U\) is strictly positive at that boundary with other resistances fixed. In particular the \(i=0\) contribution forces \(d+a+b>q\). The beta factor is rational. If \(k=0\), the exact factor is \(\mathrm B(q-d,c)\) and \(\beta_{01}=d-c\). These arguments are equivalences for positive forms with all reduced terms convergent; in particular the balanced right-star formula covers its entire convergent integral-index slice.

By the existing [three-constant theorem](../../../papers/I_circuits/sections/periods.tex) for the literal \(K_5\) and \(K_5-e\), all reduced periods in this theorem lie in \(\mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(5)\). This is an upper bound on a space of complex numbers, not a claim that the three generators are independent. The only analytic constants used below are the three stated exact prism rows of that theorem.

## Exact realizations and strict-defect control

Order the original edges by \(01,03,13,23,04,05,14,15,24,25\). For the following three rows at \(q=3\), eliminate vertex 3, use \(\mathrm B(1,1)=1\), then take the planar dual of \(K_5-e\) with the exponent map \(\beta\mapsto 3-\beta\). After relabelling the vertex names of the prism, the periods are:
 
| Original powers | Exact result |
| --- | --- |
| \((2,1,1,1,2,2,1,1,2,2)\) | \(1/6+5\zeta(3)/3-5\zeta(5)/3\) |
| \((2,1,1,1,2,2,2,2,1,1)\) | \(5\zeta(3)/3-5\zeta(5)/3\) |
| \((2,1,1,1,2,1,1,2,2,2)\) | \(-1/6+\zeta(3)/2\) |

The explicit dual map in [the replay script](verify.py) verifies the cotree complement involution. The determinant of the displayed rational coefficient matrix in the formal list \(1,\zeta(3),\zeta(5)\) is \(5/36\). Therefore the equality of the q=3 covered span with \(\mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(5)\) is unconditional; its numerical dimension is not asserted to be three. Two independent replays of rational graph checks were scripted in JavaScript and Python; neither rederives the imported analytic prism evaluations.

The all-integer family \((q-1,1,1,q-2,1,1,q-1,q-1,2,q-1)\), \(q\ge3\), satisfies strict power counting: among all nonempty proper edge subsets, the minimum of \(\sum_{e\in A}\alpha_e-q h(A)\) is at least one at \(q=3\), and its slope as a function of \(q\) is nonnegative for every \(A\). Its beta factor is \(1/(q-2)\). The convergent \(q=4\) tuple \((3,1,1,1,1,1,3,3,3,3)\) requires a strictly positive multinomial degree \(k=1\) on the right-star route.

| Pole order | Convergent labelled powers | Any right star | Left star | Overlap | Union | At least one strict star |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 1 | 0 | 0 | 0 | 0 | 0 |
| 3 | 153 | 27 | 21 | 3 | 45 | 0 |
| 4 | 4457 | 1008 | 761 | 165 | 1604 | 254 |
| 5 | 53034 | 12855 | 9606 | 2283 | 20178 | 5922 |

The counts use strict projective sector power counting on every proper nonempty edge subset and are labelled, not automorphism orbits. This theorem does **not** cover configurations where all four trivalent stars have total power greater than \(q\); it neither proves whole-core stabilization nor rules out \(\zeta(3)^2\) in the remaining slice. The fully symmetric bare \(q=2\) form lies outside the theorem.

## Reproduce

Run python3 verify.py with assertions enabled. The only dependencies are the Python standard library. The replay checks exact cotree transformations and the dual map, sector convergence, the three witness mappings and coefficient determinant, and the finite scope census. The all-order step is the positive change of variables above.
