# Spokes fixed by the operator content

Use the [LLC interaction](../../../sources/LLC_main.tex) at lines 1275–1281 and 1343–1355. The antifields are $b,\beta$. Each physical edge uses one antifield. Gauge and matter vertices supply one each. A monomial of $\bar W(\gamma,w)$ supplies none, including when $w^A_{\dot a}=\partial_{+\dot a}c^A/2$ carries a jet. All source counts below are at translation-invariant vertices.

## A79–A80 · Local rank test

Let $I$ be the edges and $V$ the vertices. At $n$ loops the independent currents in two holomorphic dimensions have $2n$ components. The heat insertion and the propagators have total antiholomorphic degree $2+|I|-1$. Saturating the integration gives
$$
|I|+1=2(|V|-1),\qquad n=|I|-|V|+1,\qquad |V|=n+2,\qquad |I|=2n+1.
$$

For a connected subgraph $S$ with an edge, choose cycles of $S$ first in a basis of all cycles. With $t_e$ the positive Schwinger time, $y_e$ the two-component current and $C_e$ the oriented incidence of edge $e$ on cycle $C$, differentiation at fixed injected currents gives
$$
\sum_{\substack{e\in I\\\mathrm{edges}}} C_e t_e\,dy_e
=-\sum_{\substack{e\in I\\\mathrm{edges}}} C_e y_e\,dt_e .
$$
The left-hand side on current variations is invertible. Its matrix in loop coordinates is the positive Gram matrix of independent cycles for the diagonal form with entries $t_e$, once for each component. Thus a nonzero current volume requires the right-hand rows to be independent. The $2(|I_S|-|V_S|+1)$ rows for $S$ are supported on $I_S$ and annihilate the internal dilation $dt_e=t_e$ by the voltage equations. Consequently
$$
2(|I_S|-|V_S|+1)\le |I_S|-1,\qquad |I_S|\le2|V_S|-3.
$$
Add the bounds over nontrivial connected components. This excludes self-edges and parallel pairs. Deleting a vertex of degree at most one contradicts the bound for the complement for $n\ge1$. Any polynomial in currents multiplies the same volume. In particular, if all currents on a cycle are collinear, the two rows of that one cycle are dependent. This also excludes a passive two-terminal subgraph with a cycle. With fixed terminal potentials both components solve the same linear Dirichlet problem, so every internal current is a scalar multiple of the terminal potential difference.

## A84–A90 · One insertion

Let $s=\deg_\Gamma\mathcal O$ be the number of spokes at the insertion. For vertices of valence at most three the number of remaining interaction letters satisfies
$$
\#(\text{sources})\le 3(n+1)-2(2n+1-s)-s
=2-(n+1-s)\le2 .
$$
One nonzero interaction source at most gives collinear currents by linearity and conservation, hence zero at $n\ge1$. Equality forces $s=n+1$ and every vertex cubic. On a cycle of $k$ interaction nodes the spokes and cycle alone would have $2k$ edges on $k+1$ vertices. Thus the $n$ internal edges on $n+1$ vertices form a tree. Each vertex has at most two internal neighbours. This is the fan with one surviving field at either end.

For arbitrary $\bar W$ write $\#\bar W$ for the number of its vertices. Counting the **internal** edges first gives
$$
n\le 2n+1-s\le n+1-\#\bar W.
$$
With exactly one such vertex all spokes are forced. The same cycle bound applies, and only the $\bar W$ vertex can have more than two internal neighbours. With $a$ arms of lengths $\ell_i$,
$$
\sum_{\substack{1\le i\le a\\\mathrm{arms}}}\ell_i=n,\qquad
\ell_i\ge1,\qquad
\deg\bar W\ge a+1.
$$
At most two arms give a fan. In particular this covers every renormalizable interaction, including mass terms. Counting **all** edges gives
$$
\#(b,\beta)_{\rm out}=\#(b,\beta)_{\mathcal O}+n+1-\#\bar W-(2n+1)
=\#(b,\beta)_{\mathcal O}-n-\#\bar W .
$$
A negative right side excludes the contribution.

## B40–B42, B96 · Two insertions

The marked edge $AB$ leaves $2n$ physical edges and $n$ interaction vertices. In a connected component $T_j$ after deleting $A,B$, let $I_j$ denote its internal edges and $E_j$ its spokes. Take $t=|T_j|$. Applying the local test to $T_j\cup\{A,B\}$ gives $|I_j|+|E_j|\le2t$. The sum of the left sides is $2n$, since no second edge can join $A,B$. Hence
$$
|I_j|+|E_j|=2t,\qquad t-1\le|I_j|\le t-\#\bar W\text{ in }T_j .
$$
If $|I_j|=t$, every vertex is cubic and the $2|I_j|+|E_j|=3t$ contractions at those vertices leave no source. The component contains a cycle and is passive. The same exclusion of a passive component when $|I_j|=t-1$ follows by adjoining $AB$, since there are then $t$ cycles and $AB$ is also parallel in **current space** to the terminal voltage. Therefore
$$
|I_j|=t-1,\qquad |E_j|=t+1,\qquad
\sum_{\substack{v\in T_j\\\mathrm{vertices}}}\deg_\Gamma v=3t-1.
$$
At most one $\bar W$ is possible. Both terminals are met since each accepts at most $t$ spokes. Without $\bar W$ precisely one cubic has degree two. With $\bar W$ the cubic degree deficit is
$$
3(t-1)-(3t-1-\deg_\Gamma\bar W)=\deg_\Gamma\bar W-2.
$$
Each deficient cubic has degree two. The other $\deg\bar W-\deg_\Gamma\bar W$ surviving letters are at $\bar W$, for $\deg\bar W-2$ in all. A quadratic term is passive. Globally
$$
\#(b,\beta)_{\rm out}
=\#(b,\beta)_A+\#(b,\beta)_B+n-\#\bar W-2n .
$$
This proves the claimed truncations coefficientwise.

## Matter insertions

If $A$ contains no antifield, each tree must spend an interaction antifield on $A$. Its internal edges have already used $t-1$. Hence it has no $\bar W$, exactly one spoke to $A$ and all $t$ spokes to $B$. Deleting $B$ leaves a path in each tree, attached to $A$ at one end, with one surviving ordinary field at the other. All spokes to $B$ consume antifields there. This is a spider centred at $A$ with the edge $AB$ marked.

If $B$ also has no $b$, every interaction must supply $\gamma$ to a $\beta$ at $B$. There is only the matter vertex. Its unique $\gamma$ is spent, so two such vertices cannot contract. **Every component is a singleton**. In particular every loop uses one $\gamma$ in $A$ and one $\beta$ in $B$ and leaves one ghost. This is independent of the superpotential and holds for arbitrary jets. [Exact products](products.md).

[Replay](selection.log) with `python3 -B selection.py | cmp - selection.log`. The [script](selection.py) verifies the polynomial identities and the [atlas](../../atlas/graphs.json) in two holomorphic dimensions through seven loops, counting all vertex and edge choices before identifying any automorphisms. The counts concern necessary tests, with `W placement` counted per visited component. The proofs do not depend on atlas completeness.

## B110–B112 · Two distinct filtrations

For the $\mathcal N=4$ superfield, $Y$ counts letters and $\theta_I$ counts occurrences of the $I$th odd coordinate. Each cubic vertex supplies three letters and one of every $\theta_I$. Each edge removes two letters and one of every $\theta_I$. Every loop current area has one momentum of each dotted component. Differentiating a displacement raises its momentum degree by exactly the cost of the contracted derivative, so the net change of each derivative total $n_\pm$ is $n$ at order $n$. Thus in the [LLC grading](../../../sources/LLC_main.tex) at lines 4810–4940,
$$
\begin{aligned}
\Delta Y&=3(n+1)-2(2n+1)=1-n,&
\Delta\theta_I&=n+1-(2n+1)=-n,\\
\Delta\lambda&=-n\mathbf d,&
\lambda&=(\theta_1,\theta_2,\theta_3;n_+,n_-),\qquad\mathbf d=(1,1,1;-1,-1).
\end{aligned}
$$
A word with $\ell$ perturbations of total excess $m+1$ at transfer stage $r$ contains $\ell-1$ inverse shifts, since a homogeneous contracting homotopy inverts the leading differential on its image. Hence at stage $r+1$ the coefficient of $\hbar^m$ shifts by
$$
\begin{aligned}
\Delta Y&=\ell(1-r)-(m+1)+(\ell-1)(r-1)=-r-m,\\
\Delta\lambda&=\big[-\ell r-(m+1)+(\ell-1)r\big]\mathbf d
=-(r+m+1)\mathbf d .
\end{aligned}
$$
This inducts from the untransferred graph. The differential $d_r$ consumes $r$ of each flavour on the source and produces $r$ of each derivative on the target. Nonzero outgoing terms require $r\le\min_I\theta_I$. A nonzero incoming image requires $r\le\min(n_+,n_-)$. Positive powers in the transferred resolvent add their own order to each derivative count. Consequently a bounded derivative sector truncates that resolvent, under the homogeneous retract hypothesis.

For the **physical BRST filtration** of Appendix B, the constant supersymmetry ghost has $(J_L,\mathrm{gh})=(1/2,1)$. The total operator has shift $(0,1)$ with that ghost included. The coefficient $D_k$ of its $k$th power therefore has shift $(-k/2,1-k)$. A transferred word of $\ell$ such operators with total power $r$ has $\ell-1$ BRST homotopies of shift $(0,-1)$. Its ghost-number change is $\ell-r-(\ell-1)=1-r$. Concentration in ghost number zero would eliminate the terms with $r\ne1$. This is a grading statement and assumes no quantum equivalence between the two filtrations.

The [symbolic replay](selection.py) uses the independent loop, order, length and excess variables in the displayed identities. It also checks the physical charge changes $(\Delta E,\Delta R_I,\Delta J_L,\Delta J_R)=(1/2,1/2,-1/2,0)$ using LLC (A.10).
