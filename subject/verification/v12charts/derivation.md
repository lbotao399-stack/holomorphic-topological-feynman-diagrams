# A simultaneous simplex for the cubic product kernel

[LLC, Theorems `b-00249` and `b-00405`](../../../sources/LLC_main.tex) fix $k$ trees $T_j$, each with $m_j$ interactions, $m_j+1$ spokes to $A,B$ and a single root source $\lambda_j$. Thus $n=\sum_{\substack{j\\\mathrm{trees}}}m_j$. Order the interactions by depth-first traversal, then $A,B$. Orient every edge from the lower to the higher vertex and sort lexicographically, with the marked edge $AB$ last.

## Positive conductances

Eliminate all passive vertices from the leaves up. Keep the conductance $g_v$ created between $A,B$ by each elimination separate. The root $v$ of $T_j$ also produces such a conductance by series reduction. Let $g_0$ be the marked conductance. Projective scaling fixes

$$
G=g_0+\sum_{\substack{v\\\mathrm{interactions}}}g_v=1,\qquad
w_v=\frac{g_v}{G}>0,\qquad
w_0=1-\sum_{\substack{v\\\mathrm{interactions}}}w_v>0 .
$$

At a root use the archive series fraction $s_j$ and put $p_j=1-s_j$. The two effective conductances from the root to $A,B$ are

$$
c_v^A=\frac{g_v}{1-p_j},\qquad c_v^B=\frac{g_v}{p_j},\qquad
\frac{c_v^A}{c_v^A+c_v^B}=p_j,\qquad
\frac{c_v^A c_v^B}{c_v^A+c_v^B}=g_v.
$$

At any interaction $v$, $a_v,b_v$ denote the fractions of $c_v^A,c_v^B$ allocated to the first outgoing port. The second receives the complements. Each $x,y$ in the table is a separate interval variable.

| Ordered ports | $(a_v,b_v)$ |
|---|---|
| $(A,B)$ | $(1,0)$ |
| $(A,\mathrm{child})$ | $(x,0)$ |
| $(B,\mathrm{child})$ | $(0,x)$ |
| $(\mathrm{child}_1,\mathrm{child}_2)$ | $(x,y)$ |

For a child $v$ allocated conductances $l,h$ by its parent, set $D=lh+g_v(l+h)$. The conductance of its incoming edge and the two effective conductances leaving it are

$$
\left(c_{\mathrm{in}},c_v^A,c_v^B\right)
=\left(\frac D{g_v},\frac D h,\frac D l\right).
$$

Indeed the sum of the three arms is $D^2/(lhg_v)$. Dividing each pairwise product by this sum returns $l,h,g_v$. A direct terminal port keeps its allocated conductance. This gives a positive inverse at every step. The number of splits is the number of child edges, $n-k$. Including $k$ root fractions and $n$ independent weights gives $2n$ coordinates.

For the absolute Jacobian in [Chart.times](global_chart.py), the root contributes $g_v/[p_j^2(1-p_j)^2]$, and each split contributes the conductance being split. The inverse star contributes $D^3/(lhg_v)^2$. Indeed in logarithmic variables the star derivative is minus the reversal matrix plus a rank-one matrix with each row equal to the logarithmic gradient of $D$. Homogeneity of degree two gives determinant $1-2=-1$. The change from conductances to times contributes $\prod_e t_e^2$. At $G=1$ the radial factor $G^n$ equals one.

## Currents

Conservation at the terminals gives the voltage difference $T$ and the marked current

$$
T=\lambda_A+\sum_{\substack{j\\\mathrm{trees}}}p_j\lambda_j,\qquad y_{AB}=w_0 T .
$$

Write $L_v,H_v$ for currents toward $A,B$ just before resolving the two outgoing ports of $v$. At a root, balance and the voltage difference give

$$
L_v+H_v=\lambda_j,\qquad
\frac{H_v}{c_v^B}-\frac{L_v}{c_v^A}=T,\qquad
L_v=p_j\lambda_j-w_v T,\qquad H_v=(1-p_j)\lambda_j+w_v T .
$$

If interaction $u$ allocates fractions $x,y$ to its child $v$, splitting the two parallel currents and restoring the removed $AB$ conductance gives

$$
y_{uv}=xL_u+yH_u,\qquad
L_v=xL_u-w_vT,\qquad H_v=yH_u+w_vT .
$$

A direct spoke receives its allocated current. Thus every unmarked edge in $T_j$ has $y_e=\alpha_e\lambda_j+\beta_e T$ with coefficients polynomial in the interval variables and weights. Here $\alpha_e$ is independent of all weights, and $\beta_e$ is linear in the weights of $T_j$.

## Current determinant

Take the second outgoing edge of every interaction and $AB$ as a spanning tree. Every interaction follows a strictly increasing path to a terminal, and $AB$ connects the two terminals. The chord currents are the first-port currents $Y_v=A_v\lambda_{j(v)}+B_vT$ with $j(v)$ the component of $v$.

Use the list $x$ of interval variables in component order, $p_j$ first in each component and then split fractions in preorder. Take $w$ in vertex preorder. The matrix $\partial_w B$ is lower triangular, with diagonal $b_v-a_v$. With $\langle u,v\rangle=u^1v^2-u^2v^1$ in the two printed component slots, grouping one weight derivative with each pair of rows yields

$$
\det\frac{\partial(Y_1^1,Y_1^2,\ldots,Y_n^1,Y_n^2)}{\partial(x,w)}
=(-1)^{\binom n2}
\prod_v(b_v-a_v)
\det\left[\left\langle\frac{\partial Y_v}{\partial x_i},T\right\rangle\right]_{v,i}.
$$

Put $D_j=\langle\lambda_j,T\rangle$. The row of the last determinant is

$$
D_{j(v)}\,dA_v+B_v\sum_{\substack{j\\\mathrm{trees}}}D_j\,dp_j .
$$

The $\lambda_j$ coefficient of each edge is the total mass of its descendant leaves, with total one at the root. The masses of the first ports are the $A_v$. Subtracting the first-port mass from the incoming mass gives the second-port mass. Consequently $p_j$, the sum of all $A$-terminal leaf masses in $T_j$, is affine in the $A_v$ of that tree. Applying its linear part to the $B_v$ gives the $A$-terminal current shift. The internal allocations conserve the shift, while each vertex adds $-w_v$ toward $A$. Therefore

$$
\sum_{\substack{v\in T_j\\\mathrm{interactions}}}
\frac{\partial p_j}{\partial A_v}B_v
=-\sum_{\substack{v\in T_j\\\mathrm{interactions}}}w_v .
$$

The determinant of the diagonal matrix in the $A_v$ variables plus the displayed rank-one update is

$$
\begin{aligned}
\det\left[\left\langle\frac{\partial Y_v}{\partial x_i},T\right\rangle\right]_{v,i}
&=\left(1+\sum_{\substack{j\\\mathrm{trees}}}
 \sum_{\substack{v\in T_j\\\mathrm{interactions}}}
 \frac{D_j}{D_j}\frac{\partial p_j}{\partial A_v}B_v\right)
 \prod_j D_j^{m_j}\det(\partial_x A)\\
&=w_0\prod_jD_j^{m_j}\det(\partial_x A).
\end{aligned}
$$

The calculation for nonzero $D_j$ extends by polynomial identity.

## Orientation and split factors

Let $l_v^\alpha,h_v^\alpha$ be the $\lambda_{j(v)}$ coefficients in $L_v,H_v$. A split of an $A$ or $B$ mass contributes $l_v^\alpha$ or $h_v^\alpha$, respectively. To see the sign, augment one tree of size $m$ by a variable root mass $L$, evaluated at one. The map $(L,p)\mapsto(pL,(1-p)L)$ has negative determinant. For incoming masses $L,H$ at a vertex, the three possible nontrivial splits have positive determinants

$$
\begin{aligned}
(L,H,z)&\longmapsto(zL,(1-z)L,H) &&\det=L,\\
(L,H,z)&\longmapsto(zH,L,(1-z)H) &&\det=H,\\
(L,H,z,r)&\longmapsto(zL,rH,(1-z)L,(1-r)H) &&\det=LH .
\end{aligned}
$$

Moving a child's pair of masses over split variables is even. This computes the determinant from root mass and fractions to the depth-first list of leaf masses. The alternative map from root mass and first-port masses to the same list contributes $-1$ at each vertex from $(L,A_v)\mapsto(A_v,L-A_v)$. Moving the second-port total past the first subtree contributes $(-1)^{m_{\rm first}(v)}$, where $m_{\rm first}(v)$ counts interactions in that subtree. Dividing the two determinants gives

$$
\det(\partial_x A)_{\rm tree}
=(-1)^{1+m+\sum_{\substack{v\\\mathrm{interactions}}}m_{\rm first}(v)}
\prod_{v:\,A\ \mathrm{split}}l_v^\alpha
\prod_{v:\,B\ \mathrm{split}}h_v^\alpha .
$$

For the same tree let $S_m$ be the sign of the map from the interval block followed by the preorder $g$ block to ordered port conductances. Let $s_m$ be the sign starting with the two effective root conductances, the remaining split intervals and then the descendant $g$ block. The subscripts indicate tree size, with the tree implicit. Moving the root $g$ beside its fraction gives $S_m=(-1)^{m-1}s_m$. The root derivative is positive. For a leaf $s_1=S_1=1$.

For a unary parent of a subtree of size $u$, the child $g$ crosses $u-1$ intervals and one inverse star has negative determinant. For two subtrees of sizes $u,v$, the two negative star signs cancel. Moving both child conductances next to their input pairs and separating the subtrees costs $(u-1)+(u-1)(v-1)$ transpositions modulo two. In either case moving the second outgoing edge over edge pairs of the first subtree is even. Thus

$$
s_{1+u}=(-1)^u s_u,\qquad
s_{1+u+v}=(-1)^{(u-1)v}s_u s_v .
$$

Substituting the preceding formula for $\det(\partial_x A)$ gives by induction

$$
S_m=(-1)^{\binom m2}\operatorname{sgn}\det(\partial_x A)_{\rm tree}.
$$

Interleaving the separate tree blocks of fractions and conductances contributes one transposition for each pair of interactions in distinct components. The resulting global sign is $(-1)^{\binom n2}\operatorname{sgn}\det(\partial_x A)$. Putting $G$ last gives a positive conductance Jacobian. Inverting $2n+1$ conductances adds a minus sign, cancelled when replacing $\partial_G t=-t$ at $G=1$ by the positive radial vector.

In [the repository convention](../../../code/htk/CONVENTIONS.md), direction-first ordering differs from paired chord ordering by $(-1)^{\binom n2}$. LLC uses a factor $-d^2Y_v$ for each chord. Hence $\mathcal I_\Gamma=(-1)^{n(n+1)/2}K_\Gamma$ at $(H,T)=(2,0)$. The LLC minus signs convert $b_v-a_v$ to $a_v-b_v$. Finally the port order differs from lexicographic edge order by one transposition per unary vertex. Each fork accounts for two child edges, so the parity of the unary count is $n-k$ modulo two.

Relative to positive interval and simplex measure the **LLC density** is therefore

$$
(-1)^{n-k}\,w_0\,
\prod_j\langle\lambda_j,T\rangle^{m_j}
\prod_v(a_v-b_v)
\prod_{v:\,A\ \mathrm{split}}l_v^\alpha
\prod_{v:\,B\ \mathrm{split}}h_v^\alpha .
$$

The proof uses preorder to fix the sign. [Chart.flow](global_chart.py) evaluates the resulting scalar with whatever variable order is used for the positive measures.

## Full edge-minor test

In [network.py](network.py), $B$ is the incidence matrix grounded at the last vertex, $t$ the diagonal time matrix and $C$ an integral cycle matrix. In tree and chord column blocks, with $\mathcal T$ the chosen spanning tree,

$$
C=(-B_{\rm chord}B_{\mathcal T}^{-1},I),\qquad
y=t^{-1}B(B^{\mathsf T}t^{-1}B)^{-1}\lambda,\qquad
U=\det(CtC^{\mathsf T}).
$$

Differentiating $Cty=0$ at fixed sources gives $CtC^{\mathsf T}\,dY^i=-C\,dt\,y^i$ for the chosen chord currents. The two direction blocks contribute $U^{-2}$. Deleting the final column of the ordered edge form, with its even zero-based index, gives the scalar density of $K_\Gamma$

$$
\frac{\det[(C_{re}y_e^i)_{(i,r),\,e\ne AB}]}{t_{AB}U^2}.
$$

Here $e$ labels an edge, $r$ a cycle and $i$ a direction. The matrix entries are pointwise products. This calculation uses only original edge data. Multiplying by the absolute time Jacobian and the LLC sign reproduces the LLC density above at three distinct rational points of each marked forest.

## Table coordinates and integration

Group the weights tree by tree. For tree $T_j$ write $q_j$ for the sum of its weights and $W_v=w_v/q_j$. The relative weights in each tree sum to one. Their Jacobian contributes $q_j^{m_j-1}$. In particular, for nonnegative powers $c_j$,

$$
\int w_0\prod_j q_j^{m_j-1+c_j}\,dq
=\frac{\prod_j(m_j-1+c_j)!}
{\left(n+1+\sum_{\substack{j\\\mathrm{trees}}}c_j\right)!}.
$$

On one tree of size $m$, [charts.py](charts.py) converts the result into the archive's $2m-1$ variables.

1. Visit interactions in order of decreasing depth and then decreasing vertex number. Assign one interval variable to a unary split. At a fork assign two variables to the **second** child, $A$ before $B$, so the first child gets their complements.
2. The variable with zero-based index $m-1$ is $s_j$.
3. In the same traversal assign the remaining variables to the children's $W_v$ in reverse child order. The root gets the remaining mass.

This leaves $q_j$ outside each stored $\beta_e$, as in $y_e=a_e\lambda_j+q_j\beta_e T$. The stored density contains the split factors and the lexicographic sign. The factor $w_0$ and the source brackets belong to the forest integral.

For [moments.py](moments.py), keep all $n$ weights together. Expand every current monomial binomially, using the original forest and no stored polynomials. A nonroot interval power $x^d$ integrates to $1/(d+1)$. With nonnegative weight powers $e_v$ the remaining simplex integral is

$$
\int w_0\prod_v w_v^{e_v}\,dw
=\frac{\prod_v e_v!}{\left(n+1+\sum_{\substack{v\\\mathrm{interactions}}}e_v\right)!}.
$$

For powers $b_1,b_2$ of the two components of $T$, begin with the polynomial

$$
P(\lambda_A)=(\lambda_A^1)^{b_1}(\lambda_A^2)^{b_2}
\prod_j\langle\lambda_j,\lambda_A\rangle^{m_j}.
$$

Each residual root monomial $s^h$ contributes the translation by its root source $\lambda$. Taylor expansion and integration give

$$
\begin{aligned}
\int_0^1s^h P(\lambda_A+(1-s)\lambda)\,ds
&=\sum_{\substack{i=0\\\mathrm{Taylor\ orders}}}^{\deg_{\lambda_A}P}
 \frac{h!}{(h+i+1)!}
 \left(\lambda^1\frac{\partial}{\partial\lambda_A^1}
 +\lambda^2\frac{\partial}{\partial\lambda_A^2}\right)^i P(\lambda_A).
\end{aligned}
$$

These translations commute. The resulting terms are raw moments. For the displacement Taylor coefficient multiply by $(-1)^d/\prod_e(r_e!\,s_e!)$, where $r_e,s_e$ are the derivative counts and $d$ their total.

## Three-loop checks

For the alternating chain, take $p=1-s_1$ and let $x,y$ be the successive $A,B$ split fractions. The signed factor is $-w_0xy\,p(1-p)$. Thus

$$
\mathcal I_{(A,(B,(A,B)))}(\lambda;0)
=-\frac{1}{24}\frac12\frac12\frac16
  \langle\lambda_1,\lambda_A\rangle^3
=-\frac{\langle\lambda_1,\lambda_A\rangle^3}{576}.
$$

This agreement at zero displacement leaves a separate current discrepancy in [LLC line 3906](../../../sources/LLC_main.tex). Subtracting the first three displayed spokes from $\lambda_1=y_{1A}^{(2)}+y_{1B}^{(2)}$ forces

$$
y_{3B}=(1-r_1)y_{1B}^{(2)}
+\bigl(1-r_1+(r_1-r_2)r_4\bigr)y_{AB}^{(2)}.
$$

The printed expression exceeds this by $r_4(2r_2-1)y_{AB}^{(2)}$. The archive comparison uses the conserved current.

For the fork, the first child receives fractions $x,y$. The signed factor is $w_0(x-y)p(1-p)$, so the constant term vanishes. In the vertex order $1,2,3$ the first $A$ spoke carries $y_{2A}=xp\lambda_1-(xw_1+w_2)T$. Since $\int_{(0,1)^2}(x-y)x\,dx\,dy=1/12$ and $\int w_0w_1\,dw=1/120$, its first moment is

$$
\begin{aligned}
-\left.\partial_{z_{2A}}\mathcal I_{((A,B),(A,B))}\right|_{z=0}
&=\frac{\langle\lambda_1,\lambda_A\rangle^3}{12}
 \int_0^1p(1-p)
 \left[\frac{p\lambda_1}{24}-\frac{\lambda_A+p\lambda_1}{120}\right]dp\\
&=\frac{\langle\lambda_1,\lambda_A\rangle^3}{8640}(2\lambda_1-\lambda_A).
\end{aligned}
$$
