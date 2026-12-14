# A Dirichlet law for all the segments of one chain

The [single-edge beta law](../six-loop-source-polynomials/dipole.md#rescaling-a-single-conductance)
can be refined before integrating over any of the exterior resistances.
This works simultaneously for every original current, including currents
on the chain. The [graph 190 calculation](current_190.md) uses it to
detect two changes of sign after five dipole insertions.

## Setting and theorem

Use the [oriented current volume](README.md#current-and-orientation-conventions)
on a purely holomorphic graph with $n>0$ loops, $H$ directions and
$nH+1$ edges. Assume absolute integrability. Pick an oriented chain
with $l$ segments between distinct vertices, all internal vertices
bivalent, and an alternate path between its endpoints. Orient the
segments consecutively, converting back to the original signs at the
end. Fix a resistance outside the chain to set the common scale.

For now suppose one source direction is a unit dipole on the segment
$c$, injecting at its tail and withdrawing at its head. In the
weighted spanning tree law with weight the product of the resistances
**outside** the tree, write $w_0$ for the probability that all
chain segments are in the tree, and $w_j$ for the probability that
segment $j$ is omitted, $1\le j\le l$. No tree can omit two of them.
The current on $c$ in this direction is $\rho=1-w_c$.

**Theorem.** For $l\le H$ the signed volume factors into a measure on
the exterior resistances and an independent Dirichlet law for
$(w_0,w_1,\ldots,w_l)$, with parameters
$$
 a_0=H-l+1,\qquad a_c=n,\qquad a_j=1\quad (1\le j\le l,\ j\ne c).
$$
Here a Dirichlet density on the unit simplex is proportional to
$\prod w_i^{a_i-1}$ with $w_0=1-\sum_{j\ge1}w_j$. The exterior
measure is the marginal, with its original sign. If $l>H$ the
volume vanishes.

Every component of every current is the mixture with weights
$w_0,\ldots,w_l$ of the tree responses conditional on each alternative.
These responses depend only on the exterior resistances. In particular
a word of length $r$ can be expanded in degree-$r$ monomials in
these weights before all chain integrations. For exponents $b_i$
of sum $r$, and any extra dipole power $m\ge0$, the multiplier is
$$
 \int \rho^m \prod w_i^{b_i}\,d\operatorname{Dir}(a)
   =\frac{\prod (a_i)_{b_i}}{(H+n)_r}
      \frac{(H+r-b_c)_m}{(H+n+r)_m}.                         \tag{1}
$$
Each rising factorial means $(s)_b=\prod_{i=0}^{b-1}(s+i)$.
This follows by adding the monomial powers to the Dirichlet parameters
and integrating the sum of the coordinates other than $c$ by the
beta formula. In particular any number of additional dipole powers
uses the same exterior integrals. In graph 190 the parameters are
$(1,1,5,1)$.

## Proof by coordinates on the current volume

We also prove a version for any first source component which can be
routed entirely along the chain, with fixed oriented amounts $p_j$
on its segments and zero elsewhere. The dipole has $p_c=1$ and every
other $p_j=0$. Additional source components are arbitrary. An
invertible constant change of directions contributes only its
determinant to the power $n$.

Let $t_j$ be the chain resistances. With exterior resistances fixed
the Kirchhoff polynomial is
$$
 U=U_0+U_1\sum_j t_j,\qquad
 w_0=U_0/U,\qquad w_j=t_j U_1/U .
$$
Indeed when one segment is omitted the exterior edges must form a tree
on the graph with the chain removed, independent of which segment
is omitted. Trees containing the chain correspond to exterior trees
with the two endpoints identified. Both sums are positive.
The variables $w_1,\ldots,w_l$ range freely over the open simplex
by $t_j=U_0w_j/(U_1 w_0)$, with positive Jacobian.

Write $Y^0$ for the full oriented flow conditioned on inclusion of the
whole chain. This is the zero-chain-resistance solution. The exterior
graph with endpoints identified has a unique electrical solution.
Lifting it to the chain determines the segment currents by conservation.
Equivalently, this is the limit in the tree formula as all $t_j$ tend
to zero. Write $D$ for the circulation equal to one all along the chain,
returning by the exterior electrical flow from the final to the initial
endpoint. The response upon omitting segment $j$ equals
$$
                        Y^0-D Y^0_j.
$$
It has the required divergences, zero current on the missing segment
and zero voltage around every surviving cycle, since these cycles
are exterior. The omitted-tree conditional law gives that very
electrical solution by the spanning tree formula. Thus in particular
$Y^0_j$ in direction one equals $p_j$ and all exterior currents of
$Y^0$ in that direction vanish.

Choose the segment $c$ as one chord and the other $n-1$ chords in
the exterior, by using an exterior tree and all segments except $c$.
Let $y=Y^0_c$ be an $H$-vector, and $v_j=Y^0_j-y$. The $v_j$
are fixed differences of currents, determined entirely by the
internal sources. The actual current $T$ on $c$ and the vector $F^a$
on the other chords in direction $a$ are
$$
 T=w_0 y-\sum_{j=1}^l w_j v_j,\qquad
 F^a=F_0^a+(T^a-y^a)D',
$$
where $F_0^a$ and $D'$ are the restrictions of $Y^0,D$ to those
other chords. All baseline quantities depend only on the exterior.
Set $P=\sum_j p_jw_j$. Since $F^1=-P D'$ and $P=p_c-T^1$,
the change from
$$
 \left(T,D', (F_0^a-y^a D')_{a=2}^H\right)
 \quad\text{to}\quad (T,F^1,\ldots,F^H)
$$
has signed Jacobian $(-P)^{n-1}$ by block triangularity. This is a
polynomial identity even for $P=0$.

In the first set of coordinates only $T$ varies with the weights.
Its differential is
$$
 dT=-\sum_{j=1}^l (y+v_j)dw_j+w_0\,dy .
$$
The top form requires all $l$ independent simplex differentials,
so it vanishes for $l>H$. Otherwise it has multiplier $w_0^{H-l}$
and a remaining coefficient depending only on the exterior resistances.
This proves that in simplex coordinates the whole dependence is
$$
                 w_0^{H-l}\Big(\sum_j p_jw_j\Big)^{n-1}.        \tag{2}
$$
The fixed orientation sign is absorbed in the exterior factor.
For the dipole this proves the theorem. For general $p_j$, the
multinomial expansion of (2) gives a finite signed combination of
Dirichlet densities, without dividing by a possibly vanishing
total mass. Products of currents are bounded by their tree bounds,
so the stated integrations are absolutely convergent.

A further consequence for $n>1$ is complete vanishing if two
independent source directions can both be routed entirely on the
chain. Take them first. Then $F_0^2-y^2 D'=-p_c^{(2)}D'$ is a
constant multiple of another output block of positive dimension,
where $p_c^{(2)}$ is the prescribed flow in direction two.

## Checks

[The exact replay](chain_omissions.py) checks (2) in the original
resistances using grounded current derivatives. Since the Jacobian
from the segment resistances to the simplex is
$U_0 U_1^l/U^{l+1}$, the original density times $U^{n+H}$ must
depend on the chain lengths only through $(\sum_j p_j t_j)^{n-1}$.
The tests include negative and zero values of the linear form.
The [receipt](chain_omissions.json) also records a second-direction
vanishing check.

~~~sh
python3 -B chain_omissions.py | cmp - chain_omissions.json
~~~
