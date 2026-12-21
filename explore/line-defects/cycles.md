# Cyclic products of the five-dimensional propagator

[Oh and Zhou (38)–(39)](https://arxiv.org/pdf/2103.00963v2#page=16) use points $v_i=(t_i,z_i,w_i)$, differences $t_{ij}=t_i-t_j$ and likewise for the complex coordinates, and $d_{ij}^2=t_{ij}^2+|z_{ij}|^2+|w_{ij}|^2$. Away from coincident endpoints,
$$
 d_{ij}^5P_{ij}=
 \bar z_{ij}\,d\bar w_{ij}\wedge dt_{ij}
 -\bar w_{ij}\,d\bar z_{ij}\wedge dt_{ij}
 +t_{ij}\,d\bar z_{ij}\wedge d\bar w_{ij}.
$$

**[Conjecture (119)](https://arxiv.org/pdf/2103.00963v2#page=30) is false.** On a cycle of distinct vertices the product is nonzero exactly when the edge triples $(t_{ij},\bar z_{ij},\bar w_{ij})$ span $\mathbb C^3$. Thus (117) and (118) hold. Every length from four onwards admits a nonzero product.

## A component of the square

Take
$$
 (v_1,v_2,v_3,v_4)=((1,1,1),(0,1,1),(0,0,1),(0,0,0)).
$$
Use the first three edge differences as coordinates after dividing out translation. The edge $41$ is **minus the sum** of the first three, also for the differentials. Then
$$
 \begin{aligned}
 P_{12}&=d\bar z_{12}\wedge d\bar w_{12},&
 P_{23}&=d\bar w_{23}\wedge dt_{23},&
 P_{34}&=dt_{34}\wedge d\bar z_{34},\\
 9\sqrt3\,P_{41}
 &=-d\bar w_{41}\wedge dt_{41}
 +d\bar z_{41}\wedge dt_{41}
 -d\bar z_{41}\wedge d\bar w_{41}.
 \end{aligned}
$$
After wedging with the first three factors, restrict to $d\bar w_{34}=0$. The only remaining term of $9\sqrt3\,P_{41}$ is $d\bar z_{23}\wedge dt_{12}$. Hence on this restriction
$$
 \boxed{\displaystyle
 P_{12}\wedge P_{23}\wedge P_{34}\wedge P_{41}
 =-\frac{P_{12}\wedge P_{23}\wedge P_{34}\wedge dt_{12}\wedge d\bar z_{23}}{9\sqrt3}
 \ne0 .}
$$

The complete numerator for a general square is minus the determinant of the first three edge triples times the radial contraction of the nine-dimensional coordinate volume. Use successive blocks $dt_{ij}\wedge d\bar z_{ij}\wedge d\bar w_{ij}$ in order $12,23,34$. Indeed at the displayed point all terms containing repeated differentials drop out, leaving the three terms of the radial contraction with the stated sign. Under a common invertible linear change of the three components each numerator acquires one determinant. The nine-volume acquires three determinants and the triple determinant one. This proves the equality at independent triples, hence everywhere by polynomiality of the numerator.

## All lengths

Complexify the configuration tangent space and retain the components dual to $dt,d\bar z,d\bar w$ at each vertex. They vary freely. Write $x_{ij}$ for the edge triple. Each numerator contracts the coordinate volume with $x_{ij}$, so is a nonzero volume on $\mathbb C^3/\mathbb C x_{ij}$. Their product pulls back to a nonzero form precisely when the map onto the direct sum of these two-dimensional quotients is surjective.

Edge variations from vertex variations have sum zero around the cycle. Conversely a tuple with sum zero integrates to vertex variations by successive addition, up to translation. Given one lift of each prescribed quotient variation, its total can be changed by exactly
$$
 \operatorname{span}_{\mathbb C}
 \{x_{12},x_{23},\ldots,x_{n1}\}.
$$
Every total can be killed precisely when this is all of $\mathbb C^3$. For length $n$ the rank of the map is $2n-3$ plus the dimension of this span. The triples themselves sum to zero, proving the two short identities. Inserting distinct intermediate points along an edge of the displayed square preserves the span at each longer length.

The same argument gives a test for graphs with shared edges between cycles. Take the [cycle matrix](README.md) $C$ with one row per independent cycle and one column per oriented edge. The matrix with columns $C_{\cdot e}\otimes x_e$ must have full row rank, three times the cycle count. Indeed changing a lift on edge $e$ changes all cycle totals by a scalar multiple of that column. This test precedes restriction to any defect tangent space.

## One differentiated box

Take the antisymmetric derivative pair in [(40)](https://arxiv.org/pdf/2103.00963v2#page=17) on the incoming and outgoing internal edges, in that order, at each corner. Use the external one-forms $dt_1,dt_2,d\bar z_3,d\bar w_4$, wedged in that order after the four propagators. At
$$
 (v_1,v_2,v_3,v_4)=((1,2,1),(0,1,1),(0,1,0),(0,0,0))
$$
the four numerator forms wedged with these external forms have coefficient $+1$ in the vertex-ordered $dt,d\bar z,d\bar w$ volume. For holomorphic coordinate choices $\mu,\nu$ from $z,w$, use $\partial_{\mu_i}$ for the derivative at vertex $i$. The barred numerator is unaffected, so
$$
 \partial_{\mu_i}\partial_{\nu_j}P_{ij}
 =-\frac{35}{4d_{ij}^4}\bar\mu_{ij}\bar\nu_{ij}\,P_{ij}.
$$
The four ordered $(\bar z,\bar w)$ edge pairs are $(1,0),(0,1),(1,0),(-2,-1)$. Their consecutive determinants starting at corner 1 are $1,1,-1,-1$. The squared distances are $2,1,1,6$. With the holomorphic vertex volumes and coupling factors kept outside, this ordered derivative term has coefficient
$$
 \left(-\frac{35}{4}\right)^4
 \frac{1\cdot1\cdot(-1)\cdot(-1)}{12^{9/2}}
 =\frac{1500625\sqrt3}{31850496}.
$$
This is a pointwise result for the specified routing. A full defect coproduct also requires the allowed attachments, vertex sum, pullbacks, integration and collision terms. Neither (119) nor its failure determines that coproduct.

[Exact replay](cycles.py) · [Output](cycles.log). Run `python3 -IB cycles.py | cmp - cycles.log` here. It expands all nine symbolic coefficients, pulls back from twelve position coordinates, checks 210 cube cycles and 27 rank tests, and differentiates the four kernels independently for all sixteen choices in the ordered derivative pairs.
