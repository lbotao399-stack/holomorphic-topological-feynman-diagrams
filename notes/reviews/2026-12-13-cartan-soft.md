# Independent review of the trivalent soft support

I obtain the same cut restrictions, orientation, and support ranks
as the [trivalent calculation](../../explore/five-d-cs-costello/order-six/cartan/soft.md).
These are ranks of densities on the individual positive cones.
The argument uses the signed average over transports in the
displayed table. It gives no lower bound on the number of independent
periods after integration.

## The two support tests

For a nonsingleton set away from the root with at most two outgoing
edges, reinserting the soft point on an interior edge increases its
outgoing count by one. Insertion elsewhere leaves that count
unchanged if the new point stays outside. Both violate original
tightness. After suppression there is no self-loop because the
original graph is simple and each soft vertex has distinct neighbors.
In a cubic graph a pair of vertices joined twice would supply such a
forbidden cut. This proves the edge connectivity used in the proof.

Two crossing minimum cuts would have vanishing edges between
diagonally opposite cells by the two applications of the cut
identity. All four cell degrees must be three, so opposite bundle
sizes are equal. The original cuts would then have even size.
For a single proper region, the complement excluding the root is
nonempty. If two cut edges were exterior flags, this complement
would itself have cut size at most two. Thus there is at most one
exterior flag. Three disjoint paths exist from the contracted region
to the root by the unit-capacity argument and have disjoint interiors
by trivalence. Minimizing the squared norm on the electrical flows
with path and region lengths $\delta$ shows that the terminal data
approach the independent external data. More explicitly every edge
outside the chosen paths and region has current norm at most
$\sqrt{C\delta}$ by the trial routing. Along each path conservation
bounds the accumulated error by its number of vertices times
$\sqrt{C\delta}$. This gives the simultaneous generic span by
rationality.

Fix an orthogonal splitting of the cycle rows at one resistance
point. The minimum inner energy is a quadratic form of the balanced
three terminal currents. The three diagonal squares form a basis
there by substituting $s_3=-s_1-s_2$. Scaling all inner resistances
and subtracting the resulting diagonal coefficients from the
available crossing variations therefore fixes every physical flow,
and gives a scale tangent whose metric variation is the inner metric
and zero in every other block. A missing crossing length at an
exterior flag affects only the constant part of the energy.

For any other tangent in the joint kernel of the extended voltage
rows, the mixed metric block is zero if its variation coordinate is
zero. Indeed the differentiated voltage equation on the inner rows
then fixes the inner harmonic extension at both scalar terminal data,
hence throughout the balanced terminal plane. The same argument
applies to general variations when all interior velocities vanish.
When they are parallel to one fixed exterior momentum at this cut,
apply a covector annihilating that momentum. The resulting pair
spans the possible terminal data of outer *cycles*, which is all
that vanishing of the mixed block requires.

On the common kernel the curvature evaluated against the scale
tangent is thus a mixed-block matrix times the single variation
covector. Two independent scale tangents force its exterior
Pfaffian to vanish. In the nested case their inner spaces differ
strictly since the cycle number is $(|V|-1)/2$. In the disjoint
case the two spaces are orthogonal and contraction leaves a cubic
completion on at least four vertices whose root deletion still
has a cycle. Thus both tangents are independent modulo common
scale in either case. For just one tangent the remaining arguments
can all have zero variation coordinate. The mixed pairing removes
one row from each block of the skew matrix and every other pairing
stays within one block. This gives the odd cycle condition. Finally
the equal-column differences of physical momenta are constant. The
tangent changing two corresponding lengths oppositely has zero
metric variation and exactly the claimed voltage difference. This
gives the additional component exclusions for the velocity.

## Sign and exact comparison

The [soft insertion sign](2026-12-13-cartan.md) uses the negative
derivative. On the original split graph an edge permutation changes
both the incidence determinant sign and the orientation of the
projective chart, leaving their product unchanged. A reversal
changes the incidence sign once per **original** segment. The
vertex order contributes the sign of the core permutation and the
sign of the three transported slots followed by the soft slot.
Combining with the signed color archive leaves precisely the
permutation and segment signs in the construction. The momentum
change has determinant one or minus one raised to the sixth power.
The inserted column then transforms by its ordinary inverse.

The [extra replay](2026-12-13-cartan-soft.py) avoids that transport
sign formula. For tags 56, 106 and 2145, find every graph
isomorphism from each qualifying suppressed graph to the supplied
representative directly. Pull back all seven sets of resistances,
splitting the marked edge of total resistance $t$ into $2t/3,t/3$.
Use a cycle basis on the original nineteen edges from a reverse
spanning tree, oriented by its own incidence determinant. Evaluate
the original [exterior kernel](../../explore/five-d-cs-costello/order-six/color-spans/values.cpp)
for each of the six assignments with the selected soft label,
for each detector separately, at the six balanced momentum changes
$\pm1,\pm2,\pm3$. The product is polynomial of degree at most six
in the shift since just one coordinate changes. Its negative
derivative uses the differences at opposite shifts with multipliers
$(-45,9,-1)/60$. Include the absolute chart factor $t$, the
original color chosen by explicit trace words, assignment sign,
and $16/|\operatorname{Aut}|$. The representative denominator
already includes the count of isomorphisms in this comparison
of numerator rows. The full and suppressed metric determinants
are identical by duplication of one cycle column.

The [receipt](2026-12-13-cartan-soft.json) records 13 marked
original graphs, 42 transports and 21,168 shifted density values.
The raw sums give the same seven rank coefficients modulo
$1000000007$ at each of the 21 representative points. This tests
the all-assignment calculation before changing the wave basis.
The separate exhaustive replay of the production table regenerates
the two hashes and both rank histograms, with $1303$ remaining
graphs out of $2148$ and rank sums $2606$ and $4948$. Each lower
bound uses a nonzero minor over the prime field with invertible
denominators. Its matching upper bound uses the rational cut and
component restrictions.

Run from the repository root.

~~~sh
p=explore/five-d-cs-costello/order-six/cartan
r=notes/reviews/2026-12-13-cartan-soft
python3 -B "$p/soft.py" --rows /tmp/cartan-six.jsonl | cmp - "$p/soft.json"
python3 -B "$r.py" /tmp/cartan-six.jsonl | cmp - "$r.json"
~~~
