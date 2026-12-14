# Independent unmarked bilinear test by exterior rank

[Unmarked obstruction](../../explore/twisted-holography-N4/annular-handle/unmarked/README.md) ·
[Incidence and kernel calculation](2026-12-13-annular-unmarked.py) ·
[Receipt](2026-12-13-annular-unmarked.json)

The zero holds for the stated class of homogeneous cyclic graph
amplitudes. I get it already on the product of the edge and flux
tensors, before inserting the two physical arguments.

## Counting levels and available exterior directions

Use $M$ physical slots, $b$ explicit fluxes and $n=2g+b$, with
$g$ the total genus. Write $V,E$ for vertex and edge counts.
Let $G$ be the sum of genera assigned to the individual vertices
and $K_{\rm ext},K_{\rm int}$ the total physical and internal
descendant levels. The fluxes are primary. The sum of the vertex
valences and connectedness give
$$
 2E+M+b=3V+2G+K_{\rm ext}+K_{\rm int},
 \qquad E=g-G+V-1 .
$$
Eliminating the edges gives
$$
 V+4G+K_{\rm ext}+K_{\rm int}=M+n-2 .
$$
In particular for $M=n=2$ there are no intrinsic positive-genus
vertices under this valence rule. No evaluation of a positive-genus
worldsheet coefficient enters the calculation.

At each vertex use the exterior algebra on five polyvectors and
five barred one-forms. Of these ten generators, distinguish the
three normal polyvectors and the two tangent barred forms.
For each distinguished generator its copies at the $V$ vertices
have a basis consisting of one absolute coordinate and $V-1$
differences. The simultaneous contraction is differentiation in
the absolute coordinate. Its kernel consists of elements independent
of that generator, since wedging with a generator and then
contracting it gives the identity on such elements. The joint
kernel therefore has exactly $10V-5$ available exterior generators.

Each flux lies in this kernel. So does each edge tensor by the
paired contraction identity. Form degrees here count both polyvectors
and barred forms and exclude the descendant parameter.
The edge with end levels summing to $K_e$ has exterior degree at
least $8-2K_e$. The product thus needs at least
$$
 8E-2K_{\rm int}+4b
 =10V-4+2(n-M)+2K_{\rm ext}
$$
exterior generators. For $n\ge M$ this exceeds $10V-5$.
The same surplus remains if $d$ additional slots with positive
descendant levels are included. They increase $M$ by $d$ but
also increase $K_{\rm ext}$ by at least $d$.

This proof uses cyclic wedge vertices with the indicated degrees
and common kernel directions. Ordinary differentiation of a
coefficient function never supplies an exterior generator.
At finite regularization no product of singular coefficients
is needed. For a renormalized extension one still needs these
conditions or the corresponding off-shell simultaneous identities.
In particular translation invariance of the coefficient
distributions alone is insufficient.

## Complete placements at second order

The [replay](2026-12-13-annular-unmarked.py) labels the vertices,
both physical slots and both fluxes when present. Edges are
unordered, with their two half-ends recorded for assigning a
descendant level. These counts have no diagram weights.

| Topology | Placements | Candidate minimum-degree products | Surviving |
|---|---:|---:|---:|
| Two fluxes on one quartic | 2 | 18 | 0 |
| Two fluxes and two cubics | 6 | 347,490 | 0 |
| One self-edge on a quartic | 4 | 0 | 0 |
| Self-edge and connecting edge on two cubics | 2 | 0 | 0 |
| Two parallel edges on two cubics | 2 | 82,818,450 | 0 |

For a self-edge the joint kernel has five generators at its sole
vertex. The required degree is at least six even with a level-one
endpoint. For a connecting edge the kernel has fifteen generators.
I allow every element of its degree-eight basis, including terms
beyond the primary relative heat kernel. There are
$\binom{15}{8}=6435$ choices. With two fluxes the six placements
and three angular components per flux give $6\cdot9\cdot6435$
products. The implementation checks each for repeated generators.
With two parallel edges the program counts the disjoint choices
of the second basis element for each first element. There are
$\binom{15-8}{8}=0$ such choices in each case. For a single
quartic with two fluxes the tangent bivector is repeated.

The sharp cubic with $M=2,n=1$ passes the sign check. The two
barred tangent differentials cross the two normal ones with
positive sign. The component of the angular form omitting the
$j$th normal differential has sign $(-1)^{j-1}$ within the
radial contraction. Restoring that differential from the cutoff
gives $(-1)^{3-j}$. Their product is positive in all three cases.
Using the [unit residue](../../explore/twisted-holography-N4/annular-ward/backreaction.md)
therefore gives $(2\pi\mathrm i)^3$ before normalization.

## Restrictions

The graph argument remains valid after restricting to divergence-free
waves, since the internal exterior tensor vanishes before testing
them. For an abstract Ward identity restricted from the outset to
a proper subspace one would instead have to prove that the missing
generator can be inserted there. On the full minimal complex
$r+k\le4$ there is spare rank in at least one slot when $M\ge2$
and the total degree is at most four. The sole saturated case for
one slot requires $r=4,\ q=k=0$, leaving both tangent barred
generators available. The actual graph zero needs no such
extension. It places no constraint on the independently
[marked composite operation](../../explore/twisted-holography-N4/annular-handle/README.md).

~~~sh
python3 -B 2026-12-13-annular-unmarked.py | cmp - 2026-12-13-annular-unmarked.json
~~~
