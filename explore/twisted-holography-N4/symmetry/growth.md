# A sharp growth rate on closed lifts with fewer marked hits

Work in the [punctured local theory](quantum.md), with the
same normalization of the angular form $U$. We now use the
part of the genus-$g$ operation that hits exactly $k$ specified
letters. To remove spectators, apply the successive graded
commutators with their multiplication operators to the unit.
This recipe isolates the order-$k$ coefficient in the **fixed**
normal coordinates, even if there are terms of higher order.

**Theorem.** At every genus $g\ge1$ and every hit number
$2\le k\le g+1$ the full point operation attains minimum length
$2g+k$ at nonzero flux. On closed regular lifts the normal values
span every finite principal part. This holds even if each regular
input must vanish to an arbitrarily prescribed order in the normal
coordinates before lifting. We prove an exact growth rate in the
number of marked derivatives for a restricted family of momenta.
The result is about values of the differential on cochains, leaving
the cohomology of the full point algebra open.

## 1. Angular tests

Use $k$ in place of $g+1$ in the marked superfield test of
[the highest-order calculation](quantum.md#isolating-the-operation).
Specifically take the linear term in the left odd parameter
after applying the operation to
$$
              \frac{Z_\eta^{k-1}\partial_{w_1}^{2m} Z_\eta}{k!},
               \qquad Z_\eta=\phi-\eta\mu^1 .
$$
Thus the $2m$ derivatives act together on one marked end,
averaged over its $k$ choices. At minimum length there is one
flux and no descendant. On the barred-degree-two component
of the answer the common shift turns the flux into one
vector wave with polarization $v_2$ at a vertex denoted by
$B$. The remaining $r=2g+k$ interaction inputs are scalar
waves. Choose real rational covectors $p_i$ with positive
second tangent component and positive $w_1$ component $a_i$.
Require the first $2g$ to be supported on $dx_2,dw_1$.
Write $p_i x$ and $p_i w$ for their evaluations on the
tangent and normal coordinates respectively. For fixed
$d\ge1$ the regular waves before lifting are
$$
        e^{p_i x}\left(e^{p_i w}-
              \sum_{j=0}^{d-1}\frac{(p_i w)^j}{j!}\right).
$$
Only finitely many terms of their Taylor expansions are used
in any measurement. Use the [closed lifts](extension.md#explicit-lift)
and evaluate at zero tangent position. Pair the normal
Dolbeault value with one, normalizing the residue of $U$ to one.
Remove the common nonzero physical genus factor and $N$.
Write $A_m$ for this polarized coefficient.

For a dense open set of choices in this positive region,
$$
 \boxed{\displaystyle
 \lim_{m\to\infty}|A_m|^{1/(2m)}=\sum_{i=1}^{r}a_i.}                   \tag{1}
$$
In fact $A_m$ has the common bare sign for every sufficiently
large $m$. The statement concerns the individual coefficients
of the differentiated mark. There is **no** Taylor divisor for
its derivatives.

## 2. The positive measure

First consider only bare graphs and omit the Taylor subtractions. Integration by parts in
the normal residue puts momentum
$p_B=-\sum_i p_i|_{\rm normal}$ on the vector wave.
Its pairing with $v_2$ is zero. For a choice of marked end
let $u_i$ be the fraction of a source at $i$ exiting through
that end. Equivalently it is the harmonic function with
boundary value one on that end of the split ground and zero
on the others. Use the same definition at $B$. On each graph
the jet multiplier is therefore
$$
                 \left(\sum_i (u_i-u_B)a_i\right)^{2m}.               \tag{2}
$$
In fact the incidence equations are linear in each momentum,
and two holomorphic derivatives have no mutual Gaussian
contractions. This is also the normal integration-by-parts
rule in [the fan](quantum.md#an-exact-family).

Use the [marked square identity](../../iib-bcov/README.md)
before evaluating the length integrals. Its proof applies
with any number of scalar slots consumed at the point, since
all their odd values are zero after the common translation.
Up to the common sign the density is the squared current
cofactor times the grounded voltage at $B$ from sources
$p_i(v_2)$, with positive Gaussian and symmetry weights.
This gives a finite positive measure for each graph, placement
and end. Indeed the voltage is positive whenever deleting
the ground leaves the graph connected. Disconnection gives
independent resistance rescalings and zero cofactor. The
absolute current-Jacobian estimate with bounded currents
applies to the undifferentiated insertion. The new multiplier
is bounded by $(\sum a_i)^{2m}$ by the maximum principle.

### Construction in a restricted momentum family

Require the first $2g$ scalar momenta to lie in the plane
spanned by $dx_2,dw_1$. To attain the upper bound as an
essential supremum, first work in the three-dimensional
quotient by this plane. Start at the square with ground 0
and $B=1$. Perform $k-2$ parallel **three-edge** additions
first on edge $3,0$ and thereafter on the new edge incident to
0. Then perform $g+1-k$ additions between the two new consecutive
scalar sites of the last path, always using the two fresh sites
at the next step. If there was no ground addition, start the
inner additions at $2,3$. Retain each old edge. There are now
$3g+1$ edges and $2g+1$ nonground vertices, including precisely
$k$ ordinary scalar slots and $B$ among the bivalent vertices.

The three-dimensional cofactor is nonzero for generic covectors
and resistances. At the square it is a nonzero three-row
determinant. The initial current on each candidate edge is
independent of its adjacent nonground sources when the three
waves are independent, as follows by taking the weighted mean
of the four partial sums. At a ground addition the nonground
source prescribes one nonzero combination of the two new
wave momenta. At an inner addition both endpoint sources
prescribe independent combinations, with coefficients the two
distinct resistance tails and their complements. Take the
new waves to be a basis of a two-plane containing the
prescribed sources and excluding the old edge current.
The [parallel path identity](../../../PLAN.md#31-established)
then multiplies the cofactor by the nonzero three-volume of the
old current and the new waves, up to nonzero length factors.
The new path currents contain a nonzero multiple of the old
current modulo the two-plane, giving the independence needed
for the next step. Here the old effective resistance is kept
fixed by splitting it into two parallel branches of positive
lengths.

The vector momentum and total momentum are independent on
a nonempty open subset of this locus. By an invertible change
of quotient coordinates put the former along $dw_2$ and the
latter along $dx_1$. This preserves nonvanishing and gives
exactly the required conservation of the two quotient normal
coordinates. Now choose any spanning tree containing the
two edges meeting $B$. Such a tree exists because those two
edges form a forest. Subdivide every edge outside this tree
twice, once for each plane direction. The resulting original
five-dimensional graph has $5g+1$ edges and $4g+1$ cubic
vertices besides the ground. It keeps $B$ adjacent to ground
and remains connected after deleting both $B$ and ground.

At the plane basis directions, subtract adjacent current
columns at each subdivision. The $2g$ differences give two
copies of the cycle minor complementary to the tree, each
of determinant of magnitude one. The remaining block is
exactly the quotient cofactor, with the edge lengths given
by sums on each subdivided edge. The plane parts of the
other waves can be chosen freely subject to zero $dx_2$
component at $B$ and the remaining $dw_1$ conservation there.
Perturb the basis directions inside their plane to make both
specified components strictly positive. This proves nonvanishing
somewhere on the linear family of inputs, with all inequalities
strict. Clearing Kirchhoff denominators gives nonvanishing
as a polynomial in the lengths for generic such inputs.
The same argument implies generic nonvanishing if the plane
condition is dropped, for the bare statement alone.

Choose the ground end over the original edge $3,0$. Keep that spoke, the $B,0$
spoke and the edges internal to the connected remainder at
resistance one. Give $B,2$ and all other ground spokes
resistance $L$. A trial potential zero at $B$ and one on
the remainder has energy at most $k/L$. Hence the actual
harmonic potential has vanishing differences on every fixed
edge as $L\to\infty$. In particular $u_B\to0$ and every
$u_i\to1$. Common rescaling to the projective section
changes none of these probabilities. Every neighborhood
of a finite such configuration contains an open subset of
nonzero cofactor and hence positive mass, even if the
cofactor degenerates in the limit.

For every $b<\sum a_i$ sufficiently close to the sum, the
unsubtracted moment is consequently bounded below in magnitude
by a fixed positive mass times $b^{2m}$ and above by the
total mass times $(\sum a_i)^{2m}$.

## 3. Subtractions and the quantum statement

To implement a Taylor subtraction, multiply the normal
momentum of each subtracted wave by a separate parameter,
including its contribution to $p_B$. Retain the Taylor
coefficients of orders zero through $d-1$ at zero in each
of these parameters. The density without (2) is polynomial
in them of bounded degree, with integrable coefficients by
finite interpolation. The latter assertion can use the
same absolute estimates at finitely many momenta. The
exit probabilities in (2) are independent of the parameters.
Any nonempty set of subtractions therefore has growth rate
at most $\sum a_i-\min a_i$. Indeed each derivative on
(2) costs at most a fixed factor times $2m$ and lowers
the exponent by one, at most $r(d-1)$ times. If all waves
are subtracted these terms vanish for $2m>r(d-1)$. Taking
$b$ strictly between the two rates proves the eventual sign
and (1), with no possibility of cancellation by the removed
terms.

The bare differential polynomial is homogeneous of derivative
degree $10g+1+2m$ by the two cofactors, the voltage and the
marked jets. Keep in the scalar waves just products of
homogeneous Taylor terms of that **total** degree. They give
the same constant residue. At zero tangent position the
number of remaining powers of normal coordinates then equals
the number of derivatives on $U$ in every surviving term.
Thus its class is a multiple of $[U]$ or zero by the normal
commutation relations, with no higher principal parts.
Finite linear combinations therefore give $[U]$. Total
derivatives of the point polynomial give all its normal
derivatives. The two marked coordinates have no background
shifts, and current conservation gives the total derivative
on the whole output including the flux.

### Excluding all positive-genus interactions

Restore the plane condition. The [planar count](../../iib-bcov/README.md#the-fixed-scalar-square-detects-the-threefold-descendant-at-every-genus)
holds for any $k\ge2$. Indeed let the graph have $h$ loops
and vertices with positive genera $s_1,\ldots,s_l$.
As $k\le h+1$ there is at least one graph loop. Each ordinary
cubic bearing an external input is bivalent in the heat graph
unless there is a bridge, which gives zero. For each planar
wave at such a cubic subtract adjacent current columns with
consistent orientation along that chain. The difference has
zero initial entry in the augmented cofactor matrix and lies
in the tensor product of the cycle space with the plane.
The subtractions are independent, since every such chain
can be cut at a nonsuppressed vertex, in particular at the
mark on a polygon. Thus at most $2h$ planar waves can occur
on ordinary cubics.

Each genus-$s$ primary interaction has $2s+3$ slots and
a trace polynomial of positive determinant weight by the
[flat induction](../../iib-bcov/operator/fusion-general/induction.md).
If $2s$ of its external waves lie in the plane, the remaining
three or fewer momenta sum to zero in the three-dimensional
quotient by conservation at this vertex. They cannot span
that quotient. The trace polynomial consequently vanishes.
Thus with even one positive-genus vertex the total number
of planar waves is at most
$$
           2h+\sum_{i=1}^l(2s_i-1)=2g-l<2g .
$$
This remains true throughout the parameter family used for
the Taylor subtractions. The rank test here is on the
conserved momenta at the vertex. Those momenta include the
internal currents, and holomorphic derivatives have no
additional Gaussian contractions. The argument holds even
before the odd translation, because the scalar trace
polynomial does not depend on the polyvector polarizations.

This proves (1) and the entire normal span for the **full**
operation at each $2\le k\le g+1$. The hypothesis $k\ge2$
is needed. A single hit can come from a one-edge graph with
no geometric loops, and the marked scalar coordinate has
different rank constraints. The separate [one-letter computation](../../../notes/reviews/2026-12-14-one-hit.md)
uses the elementary scalar period at every genus from two on.
Its angular test on scalar lifts has sharp common normal order two.

## Reproduction

The [graph replay](growth.py) checks all 55 pairs of genus
and hit number through genus ten. It uses the original
grounded Laplacian and the polygon cycle rows, with both
$B,2$ and the unused ground spokes at large finite resistance.
For every pair the [exact current](growth.json) exceeds
the proper-subset bound, the vector voltage is positive and
the projective cofactor is nonzero. The [independent review](../../../notes/reviews/2026-12-14-flux-hits.md) checks the three-dimensional step separately.

~~~sh
python3 -B growth.py | cmp - growth.json
~~~
