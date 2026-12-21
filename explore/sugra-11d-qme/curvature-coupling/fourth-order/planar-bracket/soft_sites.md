# Summing the soft insertion before integration

Use $n>0$ even, the odd multiplier $F$ of the [scalar equation](all-orders.md), and the [positive-cycle kernel](reduction.md). The cubic soft coefficient of $\mathcal O_n(F)$ can be computed on graphs with **three** external inputs. The insertion fraction integrates by the midpoint rule exactly. Summing the edges gives one vertex variation and one determinant variation. The determinant variation vanishes identically at two loops and survives at four.

## The graph with three inputs

Delete the soft vertex and join its two segments. The resulting graph $\Gamma$ has $3n$ edges, $2n+1$ vertices and three marked vertices carrying
$$
 (1,0),\quad (0,1),\quad (-1,-1).
$$
Use each unlabelled $\Gamma$ once. The three marks may be ordered arbitrarily. The automorphism group of the graph includes permutations of the marks and of any parallel edges. Assign an orientation and order to the edges, order internal flags by edge number, put the external flag last, and use the resulting [shuffle sign](reduction.md) $P$ with the three labels in this order.

Give the edges positive times $T_e$ and use the positive cycle matrix $C$ with column $c_e$ on edge $e$. Write
$$
 G=C\operatorname{diag}(T)C^{\mathsf T},\qquad U=\det G,\qquad
 \rho=U^{-1/2}\operatorname{Pf}\!\left(-\tfrac12\,dG\,G^{-1}\wedge dG\right).
$$
The currents $y_e$ obey Kirchhoff with outgoing minus incoming equal to the source, and $C\operatorname{diag}(T)y=0$. Choose the soft velocity $Q$ successively from
$$
 (-2,-1),\qquad (1,-1),\qquad (1,2).
$$
In determinant-one planar coordinates write $y_e=(Y_e,X_e)$ with $Q=(1,0)$ in that frame. Thus $X_e=[Q,y_e]$. On a directed edge $e=(i,j)$ choose scalar potentials satisfying
$$
 \phi_j-\phi_i=T_eX_e,\qquad
 \bar\phi_e=\tfrac12(\phi_i+\phi_j),\qquad
 K=C\operatorname{diag}(T_e\bar\phi_e)C^{\mathsf T},\qquad R=KG^{-1}.
$$
The potential exists by the cycle equation. Adding a constant adds the same scalar matrix to $R$.

At vertex $v$ take the first two flags, indexed locally by $1,2$. Give $Y,X,c$ the incoming signs on those flags. Define
$$
 \begin{aligned}
 z_v&=Y_1X_2-Y_2X_1,&
 L_v&=c_1 X_2-c_2 X_1,\\
 Z&=\prod_v F(z_v),&
 D&=\sum_{\substack{v\in\Gamma\\\mathrm{vertices}}}
      (\phi_v I-R)L_v\,F'(z_v)\prod_{w\ne v}F(z_w).
 \end{aligned}
$$
Here $I$ is the identity on cycle columns. All products are polynomial order by order, including when an area vanishes.

## Determinants

Use $T_0=1$ as projective slice. For an ordered subset $J$ of $n$ indices in $1,\ldots,3n-1$ let $\rho_J$ be its coefficient in $\rho$. Write $H$ for the complementary $2n-1$ indices, both lists increasing. Let $\epsilon(J,H)$ be the sign of their concatenation. Form the columns
$$
 A_e=\binom{Y_ec_e}{X_ec_e},\qquad B_e=\binom{c_e}{0}.
$$
Write $A_H$ for the listed columns, and $A_H[f\leftarrow B_f]$ for replacement at $f$. The determinant uses the additional column displayed after the comma. Set
$$
 \begin{aligned}
 M_J(Q)={}&\det\left(A_H,\binom{D}{0}\right)\\
 &+Z\sum_{\substack{f\in H\\\mathrm{columns}}}
 \det\left(A_H[f\leftarrow B_f],\binom{-Rc_f}{0}\right).
 \end{aligned}                                                    \tag{1}
$$
The two terms are unchanged by shifting the potential, since a second copy of $B_f$ gives zero. The required coefficient is
$$
 [\tau^3]\mathcal O_n(F)
 =2F'(0)
 \sum_{\substack{\Gamma\\\mathrm{three\ inputs}}}
 \frac{P}{|\operatorname{Aut}\Gamma|}
 \int_{T_0=1}\frac{dT_1\cdots dT_{3n-1}}{U^2}
 \sum_{\substack{Q\\\mathrm{three\ velocities}}}
 \sum_{\substack{J\\\mathrm{Pfaffian\ columns}}}
 \epsilon(J,H)\rho_J M_J(Q).                                  \tag{2}
$$

## Derivation

Split edge $e=(i,j)$ into times $T_e(1-m),T_em$, inserting the soft source $\tau Q$. Keep the first segment at $e$ and append the second. The new vertex is last and has ordered flags (incoming, outgoing, external). The old head flag is replaced by the new head flag, and the old head and new tail are the first two appended flags. The exchange with the old head and the reordering of these two flags give two minus signs. Thus $P$ is unchanged. Extending a spanning tree by the appended segment moves it past $n$ chords and adds a factor $-1$ in the grounded incidence determinant. The extended cycle matrix with duplicated column therefore has negative orientation. The real Pfaffian changes sign on restoring positive orientation. The two planar determinants together are unchanged. Moving the soft label from first to last gives the other minus sign.

The new column of the holomorphic rows for $dm$ is $\tau T_e B_e$, as in the [split-time calculation](../subdivision.md). The new area is exactly $\tau X_e$ when balancing by a shift parallel to $Q$. Consequently the soft multiplier contributes only $F'(0)$. At degree three exactly one other factor is differentiated. The original vertices and the remaining holomorphic columns use the endpoint currents and the time means respectively. Their first variations depend affinely on $m$, since the mean source on the split edge is $mQ$. This proves the midpoint rule. The [hard permutation argument](soft_k4.md#the-ten-areas-and-the-soft-extraction) gives the three velocities and the factor two. Equivalently the degree-two term vanishes already in the site sum below. All changes of the reference hard triple are then immaterial at degree three.

To differentiate the other factors keep the weight $w_e=T_e X_e c_e$ from the soft area and column. The cycle equation gives
$$
 \sum_{\substack{e\\\mathrm{edges}}}w_e=0 .
$$
Thus every compensating hard shift, common to all edges, drops out. At the midpoint, the derivative of the time mean injects one half at each endpoint of $e$. After summing with weights $w_e$, the vector source at $v$ is half the sum of incident weights. A particular vector current on $f=(i,j)$ is $\bar\phi_f c_f$, because
$$
 \bar\phi_f c_f=\phi_i c_f+\tfrac12w_f
 =\phi_j c_f-\tfrac12w_f .
$$
The terms proportional to $\phi_v$ cancel by conservation of cycle columns. Projecting off the cycle voltage subtracts $K G^{-1}c_f$. Thus the summed mean derivative of $Y_f$ equals $(\bar\phi_f I-R)c_f$. The starting derivative subtracts $w_f/2$ from this and the ending derivative adds $w_f/2$. At either endpoint $v$ the resulting derivative is $(\phi_v I-R)c_f$. The $X$ components are stationary. This gives $D$ for the vertex derivative. In the column derivative the $\bar\phi_f$ term gives a duplicated column. What remains is precisely the second line of (1).

Finally, a split graph with a distinguished soft vertex is equivalently a three-input graph with a distinguished edge. The stabilizers agree. Orbit-stabilizer therefore gives the divisor in (2) with all edges included. A split violating sparsity gives zero by the [kernel rank bound](reduction.md#removing-the-normal-insertions).

## Two and four loops

The last column and $B_f$ are alternating in their two cycle entries. Hence the column term in (1), after summing the Pfaffian columns, uses only the skew entries of
$$
 \rho\wedge(dG\,R^{\mathsf T}-R\,dG).
$$
Both factors are horizontal in $G$. For the second this is $GR^{\mathsf T}-RG=K-K=0$ and for the first the same cancellation occurs inside $dG\,G^{-1}\wedge dG$. At $n=2$ the symmetric matrices modulo the radial line have dimension two. The displayed three-form vanishes.

At $n=4$ take graph 3 of the [census](../../../../../deepen/o3/higher_orders/four-loop-graphs.json), remove its vertex 8 and use consecutive chain order with $T_e=4(e+1)$ starting from zero. After summing the velocities and Pfaffian columns the ratio of the first term of (1) to the second is
$$
 \frac{23869185822036517780259575107655167}{457622450929749562535092035656960}.
$$
The [replay](soft_sites.py) tests $F(x)=x$ and its first variation by $x^3$ against direct thirteen-edge evaluation. The 200 graph and soft-slot choices give 34 three-input graphs. Of these, 18 admit three insertion edges, four admit six, three admit nine and nine admit twelve. The replay checks the orbit divisors and all 408 sites at fractions $1/4,1/2,3/4$ with six assignments each. The column term for $F(x)=x$ is nonzero on all 34 graphs at these times. The first term of (1) survives on 19 of them. The [recorded integers](soft_sites.log) use the [cleared numerator](soft_core.md#the-remaining-polynomial) including the split factor $T_e$, before automorphism division, with two additional powers of $U$ in the marked column. These tests concern the integrands.

~~~sh
python3 -IB soft_sites.py | cmp - soft_sites.log
~~~
