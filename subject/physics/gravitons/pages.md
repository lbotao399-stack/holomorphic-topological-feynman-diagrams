# B95 · Which closed completions can be hit?

Use the notation of [LLC](../../../sources/LLC_main.tex), lines 4490–4556, in a fixed finite sector with all target sectors included. The cochain differential $\mathbf Q$ has coefficients $Q_j$ at loop order $j$, and $\mathbf Q^2=0$. At degree $k$, $Z_r^k$ consists of classical classes admitting a correction through order $r$. In the same classical space $H^k(Q_0)$ let $B_r^k$ consist of the leading classes of
$$
\hbar^{-r}\mathbf Q\mathcal X,\qquad
\mathbf Q\mathcal X\in\hbar^r C^k[[\hbar]],
\qquad \mathcal X\in C^{k-1}[[\hbar]],
$$
where $C^k$ is the cochain space. This is exactly the union over obstruction orders in LLC. Multiply a shorter lift by the missing power of $\hbar$ and absorb the minus into $\mathcal X$. Conversely its coefficient of order $r$ in $\mathcal X$ changes the result by a tree boundary only. Thus $B_0^k=0$ and $B_r^k$ is a subspace. Each such representative is closed to **all** orders, since applying $\mathbf Q$ to the quotient gives zero. Division here acts on an already divisible cochain. It need not make the quotient a boundary over the power series ring.

For $r\ge1$, let $\mathcal O$ represent a class of $Z_{r-1}^k$, so $\mathbf Q\mathcal O$ is divisible by $\hbar^r$. Take the leading class of $\hbar^{-r}\mathbf Q\mathcal O$ modulo $B_{r-1}^{k+1}$. The following operations describe the full ambiguity.

* Changing the leading representative by a tree boundary is implemented by adding a $\mathbf Q$ boundary. The remaining change has the form $\hbar\mathcal Y$. Its image after division belongs to $B_{r-1}^{k+1}$, since $\mathbf Q\mathcal Y$ is divisible by $\hbar^{r-1}$. Every element of that subspace occurs this way.
* Changing the input by $B_{r-1}^k$ allows a closed representative of the change and hence gives zero.
* If the output is zero in the quotient, subtract a suitable $\hbar\mathcal Y$, then subtract $\hbar^r$ times a tree primitive of the remaining leading output. This lifts the input through order $r$. Conversely such a lift gives zero.

This construction is the obstruction map $d_r$. Its kernel is $Z_r^k/B_{r-1}^k$ and its image $B_r^{k+1}/B_{r-1}^{k+1}$. Induction from $H^k(Q_0)$ gives the canonical isomorphism and the two rank identities
$$
\mathrm{BPS}_{\hbar^r}^k=\frac{Z_r^k}{B_r^k},
\qquad
\operatorname{rank}d_r^k=\dim Z_{r-1}^k-\dim Z_r^k
=\dim B_r^{k+1}-\dim B_{r-1}^{k+1}.
$$
Indeed any transfer choosing a partial lift returns exactly this coefficient upon projection. The tree-exact and lower-page ambiguities just computed exhaust the possible differences.

Let $M^k$ be the span of classical multi-gravitons, $F^k=H^k(Q_0)/M^k$. Each element of $M^k$ lies in every $Z_R^k$ by the [finite product construction](README.md). Subtraction at consecutive orders gives
$$
\begin{aligned}
\sum_{\substack{1\le r\le R\\\mathrm{obstruction\ orders}}}
\operatorname{rank}d_r^k
&=\dim H^k(Q_0)-\dim Z_R^k\le\dim F^k,\\
\dim(M^k\cap B_R^k)
&\le \dim B_R^k
=\sum_{\substack{1\le r\le R\\\mathrm{obstruction\ orders}}}
\operatorname{rank}d_r^{k-1}\le\dim F^{k-1}.
\end{aligned}
$$
Thus the dimension of the image of $M^k$ on the page is exactly $\dim M^k-\dim(M^k\cap B_R^k)$. A closed completion alone gives no lower bound stronger than the incoming-rank estimate.

[Replay](pages.py) · [rational ranks](pages.log). Take three consecutive spaces of dimensions $5,11,6$ with four incoming elementary arrows of orders $0,1,2,4$ and five outgoing arrows of orders $0,1,1,3,6$ on disjoint coordinates. Apply invertible polynomial changes of all three bases. On the resulting matrices solve the coupled coefficient equations through order seven. For each truncated map, the increase in rank on extending the truncation by one equals the dimension of possible last outputs when all earlier outputs vanish. Dually, for the kernel projection onto the constant term, subtract the preceding kernel dimension since lifts with zero constant are divisible by $\hbar$. This recovers
$$
\begin{aligned}
(\dim Z_r)_{r=0}^7&=(9,7,7,6,6,6,5,5),\\
(\dim B_r)_{r=0}^7&=(0,1,2,2,3,3,3,3).
\end{aligned}
$$
At order two the bare matrix has rank four and the induced map has rank zero. Three of the five explicit closed directions become targets. This tests the rank identities independently of any census.
