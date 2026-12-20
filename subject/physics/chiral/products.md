# Matter products at arbitrary loop order

Use the marked product of [LLC](../../../sources/LLC_main.tex), lines 3023–3040. Take $A$ polynomial in undifferentiated $\gamma_i$ and $B$ polynomial in undifferentiated $\gamma_i,\beta^i,c$ with no $b$. No gauge invariance is required for the coefficient formula. For relative operators omit the undifferentiated ghost and impose constant gauge invariance.

## All-order formula

By [counting antifields on each tree](selection.md), at order $n>0$ the only possible graph has edges
$$
1A,1B,\ldots,nA,nB,AB .
$$
Vertex $k$ has the ordered interaction $-igc^{E_k}(t_{E_k})^{j_k}{}_{i_k}\gamma_{j_k}\beta^{i_k}$. The two matter propagators have product sign $+1$. Remove the auxiliary pair first. On working backwards from vertex $n$ to vertex $1$, the derivative on $B$ at vertex $k$ passes $n-k$ surviving ghosts. The derivative at $\beta^{i_k}$ passes one ghost. Reversing the order of the $n$ odd derivatives of $B$ cancels $(-1)^{\binom n2}$. The net sign from the odd derivatives is $(-1)^n$.

Give each surviving ghost a separate wave $\lambda_k$ and give the uncontracted part of $A$ wave $\lambda_A$. The [spider integral](../../../sources/LLC_main.tex) at lines 3540–3567 has $n$ arms of length one. To see the measure directly, let $r_k$ be the fraction of the source at $k$ transferred to $A$ on eliminating that vertex, and $s_k$ the fraction carried by that branch of the resulting parallel network. The reduced total current is
$$
y_{AB,+\dot a}^{\rm red}=\lambda_{A,+\dot a}
 +\sum_{\substack{1\le k\le n\\\mathrm{branches}}}
 r_k\lambda_{k,+\dot a}.
$$
Then $y_{kA}=r_k\lambda_k-s_k y_{AB}^{\rm red}$. The direct marked edge has fraction $1-\sum_{\mathrm{branches}\ k}s_k$. Positive times modulo common scaling give $0<r_k<1$, $s_k>0$ and positive marked fraction. Conversely the parallel fractions fix the total resistances on all branches up to common scaling, and $r_k$ divides each two-edge resistance uniquely.

In the wedge of the $n$ chord area forms $-d^2y_{kA}$, the coefficient of all $ds_k$ requires one from each branch. Modulo terms repeating this common direction in the two-component current at $k$, the $dr_j$ matrix is
$$
\left(\delta^k{}_j\lambda_{k,+\dot a}\, y_{AB,+}^{\rm red\,\dot a}
 -s_k\lambda_{j,+\dot a}\,y_{AB,+}^{\rm red\,\dot a}\right)_{k,j}.
$$
Here $k,j$ are branch labels and $\delta^k{}_j$ selects equal labels. Factoring by columns and taking the rank-one determinant leaves the marked fraction. Its integral over the $n$-simplex is $1/(n+1)!$. The ordered edges above use paired coordinates $(r_1,s_1,\ldots,r_n,s_n)$, so the sign is the product of the one-branch signs.

With $\partial_{k,+\dot a}$ acting on the $k$th ghost and $\partial_{A,+\dot a}$ on the differentiated polynomial in $A$ alone, replace $\lambda$ by $-\partial/2$ throughout. Keeping the ghost order fixed, the result is
$$
\begin{aligned}
[\hbar^n](A\star B)
={}&\frac{(-ig)^n}{(32\pi^2)^n n!(n+1)!}
\left(\prod_{k=1}^n(t_{E_k})^{j_k}{}_{i_k}\right)
\int_{[0,1]^n}d^n r\\
&\times\prod_{k=1}^n
\left[\partial_{k,+\dot a}
\left(\partial_{A,+}{}^{\dot a}+
\sum_{\substack{1\le j\le n\\\mathrm{branches}}}
 r_j\partial_{j,+}{}^{\dot a}\right)\right]\\
&\times
\left[
c^{E_1}\cdots c^{E_n}
\frac{\partial^n A}{\partial\gamma_{i_1}\cdots\partial\gamma_{i_n}}
\frac{\partial_L}{\partial\beta^{j_n}}\cdots
\frac{\partial_L}{\partial\beta^{j_1}} B
\right].
\end{aligned}
$$
The differentiated copies are identified only after applying the operators. The two special cases $n=1,2$ have scalar factors before Wick contraction
$$
\frac12(\lambda_{1,+\dot a}\lambda_{A,+}{}^{\dot a}),
\qquad
\frac{(\lambda_{1,+\dot a}(\lambda_2+2\lambda_A)_+{}^{\dot a})
(\lambda_{2,+\dot b}(\lambda_1+2\lambda_A)_+{}^{\dot b})}{24}.
$$

The integrated kernel is symmetric in the ghost waves. Repeating any ghost colour therefore gives zero by odd exchange, including at different jet orders after summing the derivative assignments. Consequently
$$
[\hbar^n](A\star B)=0
\quad\text{if}\quad n>\min\{\deg_\gamma A,\deg_\beta B,\dim\mathfrak g\}.
$$
This last bound uses the absence of input derivatives. A common kernel of the representation can be removed from the colour count.

## Saturation

Take $U(1)^n$ with one vectorlike pair of charges $+1,-1$ at each independent factor and $\bar W=0$. Use $A$ the product of all $2n$ scalars, and $B$ all positive-label $\beta$'s followed by all negative-label $\beta$'s, in increasing factor order in each block. Both are closed. In $B$ all spokes require $\gamma$, leaving none for internal edges. In the order-$n$ output take the coefficient with every positive-label scalar and positive-label fermion contracted. The only assignments are $n!$ permutations, all with the same sign after ordering the ghosts and the odd derivatives. Evaluate the derivative polynomial on $\partial_{k,+\dot a}=(1,0)$ and $\partial_{A,+\dot a}=(0,1)$. It gives
$$
\frac{1}{(n+1)!}\left(\frac{-ig}{32\pi^2}\right)^n.
$$
Thus the upper bound is attained on cochains. The [cohomology calculation](README.md) also gives exact divisibility by $\hbar^n$ for this family, using a different test.

## B29 · The scalar associator

Specialize to the three adjoints of $\mathcal N=4$ Yang–Mills. Here $A,B$ are invariant scalar polynomials, $D=(\gamma^3)_X(\beta_2)^X$. The tree variation of $D$ from the cubic superpotential has two identical $\gamma^3$ slots in an alternating tensor. The one-loop pure gauge-matter pair needs equal flavours at the $\gamma,\beta$ insertion, and any superpotential contribution would require two insertion antifields. Hence $\mathbf QD=0$.

Using $(t_E)^Y{}_X=i C^Y{}_{EX}$ and the supplied invariant metric, the one-branch formula gives
$$
[\hbar](A\star D)=\frac{g}{64\pi^2} C_{EX}{}^Y
(\partial_{+\dot a}c^E)
\partial_+{}^{\dot a}\left(\frac{\partial A}{\partial(\gamma^2)_X}\right)
(\gamma^3)_Y .
$$
No second power is possible. In $(A\star B)\star D-A\star(B\star D)$ the two cross terms are
$$
\frac{\hbar g}{64\pi^2} C_{EX}{}^Y
(\partial_{+\dot a}c^E)
\left(\frac{\partial A}{\partial(\gamma^2)_X}\partial_+{}^{\dot a} B+
\frac{\partial B}{\partial(\gamma^2)_X}\partial_+{}^{\dot a} A\right)(\gamma^3)_Y .
$$
Indeed the gradient of an invariant transforms in the dual representation. Acting on its derivative and contracting against $\gamma^3$ leaves only the differentiated ghost, with coefficient $-g C_{EX}{}^Y$. Reversing the two spinors in the antisymmetric pairing supplies a second minus. The expression equals
$$
\mathbf Q\left[
\frac{\hbar}{64\pi^2}\left(
(\partial_{+\dot a}B)\partial_+{}^{\dot a}
   \frac{\partial A}{\partial(\gamma^2)_X}
+(\partial_{+\dot a}A)\partial_+{}^{\dot a}
   \frac{\partial B}{\partial(\gamma^2)_X}
\right)(\gamma^3)_X\right].
$$
All higher operations on this primitive vanish by antifield count. The associator can be nonzero. For $SU(2)$ take the two invariant quadratic forms on $\gamma^2,\gamma^1$, each with coefficient $1/2$. In an oriented orthonormal frame use respectively the first, second and third basis directions for $\partial_{+\dot+}c,\gamma^2,\gamma^3$, and the first direction for both $\gamma^1,\partial_{+\dot-}\gamma^1$. Set the remaining derivatives to zero. The coefficient of the odd wave parameter is $\hbar g/(64\pi^2)$. Constant $A$ gives zero.

Run `python3 -B products.py | cmp - products.log`. The [replay](products.log) includes the all-parallel, generic and fully contracted tests against the evaluator and 5,913 independent orderings.
