# Independent check of the simultaneous five-current bases

[Main calculation](../../explore/circuit-general/bulk3-angular/share-slots/README.md) ·
[Grounded-potential replay](2026-12-13-share-slots.py) ·
[Receipt](2026-12-13-share-slots.json)

## Two thousand and fifty original networks

I grounded vertex 11 of each original graph. Write $A$ for the
edge-by-vertex incidence matrix with that column deleted and put
$G=\operatorname{diag}(1/t_e)$ for the original conductances.
For the source columns $b$ at vertices $8,9,10$, solve
$$
 y=GA(A^{\mathsf T}GA)^{-1}b .
$$
I verified $A^{\mathsf T}y=b$ at every evaluation. I used the
uncompressed edge coordinates to identify the two core contacts
of each mark and move the corresponding half-segment. The five
points per graph reproduce all 820 signed determinants, both
for the unit frame and after the common rotation. There is no
dependence on the choice of a spanning tree in this check.

These determinants prove rank at a generic shape. Forming
unordered words of exact length $r$ in a basis of affine polynomials
is precisely a change of basis in the degree-$r$ homogeneous
polynomials in five variables. This justifies the all-order count
at a fixed generic shape. No generic inverse is needed at exceptional
shapes for the claim about the span over all shapes.

## A direct exclusion on the first three graphs

Here is a second proof that no single pair of edges carries five
fixed literal components working on every graph. It uses series
and parallel currents throughout. Fix the two tested edges, orient
their segments along the corresponding chains, and write the two
readings in direction $i$ as
$$
                    A_i+B_i s_i+T s_3 .
$$
These are two-component columns. Only source $i$ and sink 3 enter.
For the two doubled directions $i,j$ it suffices to show dependence
of the four readings. In the basis $1,s_i,s_j,s_3$ this is the
vanishing of
$$
 \det(B_i,A_i)\det(B_j,T)-\det(B_i,T)\det(B_j,A_j).
$$
The fifth reading adds at most one dimension.

Two elementary observations apply repeatedly.

* When two marks lie on the same chain, setting their shares
  equal places them at identical effective endpoints. The readings
  for either unit source then agree everywhere except on the middle
  segment. The voltage derivatives with respect to their shares
  agree as well. These assertions follow by replacing the chain
  current by its weighted mean and then restoring the constant jumps.
* When two marks lie on parallel chains with the same orientation,
  moving either changes the effective loading by the unit endpoint
  dipole. The two derivatives agree outside the parallel chains.
  The constant currents at share zero agree there too. For a source
  and a sink on those chains, the corresponding direction vanishes
  outside them when their shares coincide.

**Doubled directions 0 and 1.** Graph 0 has chain $0,8,9,1$ with
middle edge 14. Unless edge 14 is selected the two directions have
the same $A$ and $B$. Graph 1 has the same chain with middle edge
15, forcing that edge also. On graph 2 the two marks occupy
$0,8,1$ and $0,9,1$ in parallel. Edges 14 and 15 are remote from
both, so equality of the columns excludes the last pair.

**Doubled directions $i,2$ with $i=0$ or $1$.** Graph 0 has
chain $6,10,11,7$ with middle edge 15. Away from edge 15 the
direction-2 pair has $A_2=0$ and $B_2=-T$, giving dependence.
If the other edge is 12 or 13, both tested segments belong to
this same chain. Their readings in a given direction differ by
a constant. The four readings therefore lie in the span of one,
one reading in direction $i$ and one in direction 2.

Now suppose edge 15 is paired with any of $0,\ldots,10$.
On graph 1 the parallel chains $6,10,7$ and $6,11,7$ use
edges $11,12,13,14$. Both tested edges are outside them. Once
again $A_2=0$ and $B_2=-T$.

It remains to pair edge 15 with edge 11 or 14. On graph 2 the
parallel chains $6,10,7$ and $6,11,7$ have final segments 14 and 15.
The third edge at 7 is edge 11. The direction-2 currents vanish
on all three at zero shares since the two effective injections
cancel at 6 and both observed chain segments follow their marks.
Thus $A_2=0$. For direction $i$ set $s_3=0$ and vary $s_i$.
There is no interior injection in these two chains apart from
the sink at effective endpoint 6. The final currents are the
potential difference from 6 to 7 times the two parallel
conductances. The third edge at 7 carries their signed sum.
Consequently $A_i$ and $B_i$ are collinear on either tested pair,
so the four readings are dependent.

The replay assigns these arguments to all 360 cases, using
$319+36+5$ exclusions on graphs 0, 1, 2 respectively. The
[tree calculation](../../explore/circuit-general/bulk3-angular/share-slots/README.md#tree-coefficients-for-each-bracket)
chooses graph 0 first wherever its full coefficient test works,
including two choices assigned here to graph 1. Both proofs
exclude either position of the fifth reading.

Run from this directory with Python and python-flint.

~~~sh
python3 -B 2026-12-13-share-slots.py | cmp - 2026-12-13-share-slots.json
~~~
