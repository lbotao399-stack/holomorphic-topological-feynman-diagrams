# The flat vacuum with unrestricted smooth local counterterms

Let the base be a flat coordinate ball in the product of the real line
and complex five-space. Use the
[source interaction and unrooted normalization](../../VERIFY.md)
on the branch with zero one-loop anomaly. Work locally on compactly
supported tests, in formal field series with finitely many jets at
each order. Allow arbitrary smooth position dependence, all the
component fields, and derivatives and contractions in all eleven
directions. No rotation, translation, engineering dimension or
ordinary cochain degree is prescribed for a counterterm.

**Vacuum obstruction.** At nonzero cubic coupling \(g\), no such
local correction of integral loop order preserves the zero-field
vacuum at one loop and solves the master equation through two loops.
In fact it suffices that the coefficient of the top component of
the density \(\nu\) in the one-loop linear functional vanish.
The surviving obstruction, evaluated after the local changes of
representative below, is
\[
                 -\frac{63g}{256\pi^{10}}.                         \tag{1}
\]
The conclusion also holds over power series in \(g\) with vanishing
net coefficient of that linear term. The number in (1) is measured
on the [three-plus-six cycle](../../collaboration/current_complex/README.md#nonzero-integrated-order-g-obstruction-on-the-three-plus-six-cycle)
of a constant-coefficient representative. A variable-coefficient
density need not itself admit evaluation on conserved plane waves.

There is a second conclusion for the fractional powers used in
the [physical calibration](../walker/calibration.md). Give the
loop parameter order three in a common bookkeeping variable and
let the first classical change have order two and class
\(\lambda J\), where \(\lambda\) has order two and \(J\) is the
unit [fourth Chern coupling](../README.md). Assume no order-one
change. Through order six, allowing arbitrary smooth ambiguities
at orders three, four and five and excluding the same tadpole at
order three, the necessary condition remains
\[
          3\,483\,648\,\lambda^3
                   -\frac{63g\hbar^2}{256\pi^{10}}=0.                \tag{2}
\]
This identifies a protected test of the full equation. It does
not assert sufficiency at the calibrated value.

## 1. Linear terms

Integrate derivatives off each lone letter. Coefficients are
smooth forms complementary in the six directions of
\(d'=d_{\mathbb R}+\bar\partial\). Use field coordinates
\(X=\mu/(1-\nu),\ \beta'=\beta+X^i\gamma_i\).
Write \(Q\) for the entire tree differential. Its linear terms
besides \(d'\) are divergence from the vector in the density
equation and the holomorphic gradient of the scalar in the
one-form equation. In particular **no** linear equation contains
\(\nu^{5;1}\), the component with all five antiholomorphic
indices and the real index. Its coefficient in any boundary is
zero. In a closed linear term that coefficient is constant. The
five holomorphic derivatives vanish by testing on the top vector
components, the other six by testing on the next-to-top density
components.

In fact the space of linear parts of even tree cocycles, modulo
linear parts of boundaries, is exactly one-dimensional. To see
this, first compute linear cohomology on smooth coefficients. The
\(d'\) complex contracts to holomorphic degree-zero coefficients
by the interval homotopy and local Dolbeault lemma. Equivalently
one can shrink the ball throughout the argument. These coefficients
pair with the top components. There are only two columns for each
of the remaining holomorphic maps, so the next differential
completes the calculation. Holomorphic top-component representatives
also realize its kernel directly. By parity the possible even
representatives are the constant density term and
\(\int c^i(z)\gamma_i^{5;1}\) with
\(\partial_i c^i=0\). Extend the linear primitives used here by
their full tree boundaries.

The quadratic closure equation rules out the latter candidate.
Take a holomorphic divergence-free bottom vector field \(X\) and
a smooth compactly supported top \(\gamma\). These are linear
solutions, with the vector cut off outside a neighborhood of the
support of the other input. A local linear differential of the
quadratic correction vanishes on this pair. The nonlinear term
of the one-form equation gives
\[
              0=\int c^i(\mathcal L_X\gamma)_i
                 =-\int [X,c]^i\gamma_i .
\]
Use translations to force \(c\) constant and trace-zero linear
fields to force it zero. The remaining line is realized by
\(\int\nu\) since its tree variation is a divergence. Thus this
line alone measures the obstruction to choosing a one-loop
representative with zero linear term. Its bracket shifts the
bottom scalar variation at zero by a constant, as in the
[direct vacuum test](physical.md#vacuum-and-scope).

## 2. Replacing the entire cocycle before forming brackets

Here is the extra step needed to remove symmetry assumptions from
the [odd](../weight-two/README.md) and [even](README.md) theorems.
Every smooth local tree class has a constant-coefficient,
\(SL_5\)-invariant, holomorphic full-wedge representative. Full
wedge means integrating the degree-six part of a product of
superfields with only holomorphic jet derivatives. We explain
why this assertion applies also to nonscalar inputs and arbitrary
orders in the fields.

Resolve the total derivatives on the unrestricted potential
fields as in [smooth component descent](../../collaboration/current_complex/README.md#smooth-representatives-of-one-loop-counterterms-at-the-source-weights).
Adjoin eleven exterior generators and contract them with the sum
of the field-jet total derivative and the derivative on position
coefficients. In every positive polarized arity one free momentum
slot suffices for this resolution. Filter by its degree plus
exterior degree. The leading differential is the usual polynomial
Koszul complex on eleven independent variables, exact above
exterior degree zero. Reducing the filtration terminates on each
polynomial. Polarization symmetry is enforced by averaging. The
linear field differential is compatible with this computation and
the nonlinear terms increase arity. More explicitly the resolution
has just twelve exterior degrees, with an ordinary field grading
for which the tree differential has degree one, so the total
comparison uses a bounded filtration on each diagonal. Work
coefficientwise in the field completion.

Retain **also the entire field-independent row** while performing
the Cartan changes of variables. In the original resolution this
row is a direct summand. Thus a closed positive-arity functional
lifts to a closed element in the extended resolution, and
dropping all constants and taking the density in exterior degree
zero still gives a chain map back. This avoids treating insertion
of a constant vector on a linear field as an endomorphism of the
positive-arity space.

On absolute cochains, before quotienting total derivatives, insert
the negative coordinate vectors into \(X\) and use component interior
products for the other six directions. Their graded commutators
with \(Q\) are the eleven total derivatives on fields. For the
holomorphic directions this follows from
\[
 Q(1-\nu)=-\partial_i((1-\nu)X^i),\qquad
 Q\gamma=\partial\beta'-\mathcal L_X\gamma
\]
in the holomorphic part, together with transport on \(X,\beta'\).
The extra \(g\)-terms there are independent of \(X\).
The six other identities are the ordinary Cartan formula since all
interactions use wedge products. The insertions anticommute and
commute with field translations. Conjugation by the exponential
of the sum of insertions times exterior contractions removes the
field translations. This is finite, of order at most eleven.

The remaining coefficient differential is smooth de Rham in
complementary degree. The ball homotopy leaves precisely constants
in exterior degree eleven, tensored with absolute field cochains.
The absolute field complex reduces to bottom components and their
holomorphic jets. On each letter the six nonholomorphic momenta
and component indices form the polynomial Koszul complex. Its
contraction commutes in the graded sense with the other linear
differential acting on field species and holomorphic jets.
Tensor these contractions before taking graded symmetries. The
bottom inclusion is a subcomplex even for the nonlinear
differential. Successive removal of higher-arity errors proves
the stated reduction in the completion. A Taylor coefficient of
the final density needs at most eleven extra field slots in these
steps.

The action of traceless linear vector fields on this absolute
holomorphic cohomology is trivial. Insert the corresponding linear
field in \(X\), including its first derivative. The commutator
with \(Q\) gives the linear frame action on the jets by the same
transport equations, the divergence term on the volume being zero.
Thus averaging a closed absolute cochain over \(SU(5)\) changes
it by a boundary. Indeed integrate the insertion homotopy along
paths from the identity, using a finite cover with smooth path
choices and a partition of unity. Each arity uses only finite
jet representations, so the resulting invariance complexifies to
\(SL_5\). This averages representatives **within a single class**,
which is essential in a quadratic equation. Merely averaging a
solution of the quadratic equation would be unjustified.

Undo the eleven conjugations and take exterior degree zero. The
top exterior generator is invariant. The five holomorphic
insertions remove five constant vector letters. The six component
contractions select the full wedge by Leibniz, with one common
orientation. This proves the claim without imposing any weight
on the input. By Section 1 the representative has exactly the
same net coefficient of the linear density.

## 3. Canonical changes with component derivatives

The analytic point in using Section 2 is that an arbitrary primitive
can have a divergent one-loop insertion even on flat space. Here is
a direct justification through the orders at issue. We use the local
effective equation of [finite-scale Wick transport](tadpole/finite.md).
Equivalently work with its small-scale germs on compactly supported
tests. The expansion required of a local family is an asymptotic
expansion at \(L=0\) in half-powers with finite logarithmic polynomials
and finitely many negative powers at each fixed order, with
coefficients on the total diagonal, locally smooth finite-jet
densities. Bounds on remainders are in finite test seminorms,
also after adjoining a fixed finite number of derivatives.
All changes below have this locality. Smooth coefficients may
be cut off outside a larger ball for each local comparison.
A connected heat graph reaching that cutoff from a smaller compact
set gains every power of \(L\) by Gaussian decay. We use scale
transport on germs modulo such errors. As usual, field-independent
terms do not enter the equation on positive arities.

Write \(s\) for the common parameter, \(\hbar=s^3\) times a
constant. A generator \(H\) first inserted at \(s^k\), \(k\ge2\),
requires at most one loop on its own graphs through order six.
It is odd and local. The infinitesimal change of an effective
interaction \(I[L]\) is
\[
 \dot I[L]=d'H[L]+\{I[L],H[L]\}_L+\hbar\Delta_L H[L].              \tag{3}
\]
Here \(H[L]\) is the connected propagation of one distinguished
insertion, with the indicated power of \(s\) included. It must
transport by the derivative of the connected Wick map at the
current interaction. Equation (3) preserves the master equation
and scale law. Indeed on the exponential the variation is
\((d'+\hbar\Delta_L)(H[L]e^{I[L]/\hbar})/\hbar\)
when the master equation holds. Use square zero and the
[Wick intertwining identity](tadpole/finite.md#master-equation-and-scale-compatibility).
To work modulo a given power of \(s\), expand the connected
formula (3), or subtract the term with \(H[L]\) times the
master defect before dividing the exponential. The change in
the first affected local coefficient is \(QH\), because tree
propagation starts with the given local functional and the
heat bracket tends to the ordinary bracket. The \(\hbar\Delta_L\)
term first enters three orders later. Flow to time one is
recursive in positive \(s\)-degree.

We give details of the two analytic facts used here.

**Uniqueness through a fixed order.** Compare two local scale
families through the first order where they differ, with the same
order-zero interaction. Their difference at that order transports
by the linearized **tree** map. On scales \(L,2L\) every nonidentity
tree in that map gains at least \(\sqrt L\) on tests. Indeed every
propagator is a first derivative of the eleven-dimensional heat
Gaussian integrated in time. Root the tree at the difference
vertex. At every other vertex transfer extra derivatives off the
parent edge by integration by parts to the descendant tests and
smooth coefficients. The one original derivative has absolute
integral bounded by a constant times \(t^{-1/2}\) at time \(t\).
Derivatives on a rooted branch are simultaneous translations and
obey the same estimate. The ordinary order-zero effective trees
admit this argument after expanding them into bare trees. Thus the
tests fed to each slot of the difference, in any prescribed finite
seminorm, have the same gain. At fixed field and parameter order
all these expansions are finite, since the only order-zero
quadratic vertex is the holomorphic divergence coupling and two
such vertices cannot pair.

Suppose the first nonzero asymptotic term of the difference is
\(L^a P(\log L)\). Comparing with the identical term at \(2L\)
forces \(2^aP(x+\log 2)=P(x)\). Hence \(a=0\) and the polynomial
is constant. A difference with zero local limit is consequently
zero as a germ to every asymptotic order. The same tree estimate
with one bracket uses a heat kernel of mass one in place of
one propagator, and its local limit is the ordinary bracket with
the bare vertex. In particular the difference in the master
defect at that order tends to the tree differential of the
local difference. Lower flat errors stay flat, since contraction
at a fixed ratio of scales costs at most a fixed polynomial in
\(L^{-1}\) in every finite derivative seminorm.

**Construction of the insertion.** Only orders through \(6-k\le4\)
of the current interaction are needed in its transport. At those
orders the connected expansion from the bare tree, order-two,
order-three and order-four local limits exists directly. Its only
loop contribution is the ordinary one-loop graph on undeformed
vertices, convergent with positive small-scale order by the
[unmarked estimate](tadpole/finite.md#effective-vertices).
Positive-order vertices at tree level can have arbitrary component
derivatives by the rooted bound just given. The uniqueness argument
identifies the lower family with this expansion successively,
also proving existence of its local coefficients by comparison
with zero additional vertex at each new order.

Compute the distinguished transport with lower cutoff
\(\epsilon\). The only insertion graphs requiring a new
subtraction have one cycle with \(H\) on that cycle. A second
positive-order vertex on a loop would cost at least \(2+2+3>6\).
If \(H\) lies off the cycle, its branch is a smooth input into an
ordinary loop. For a cycle through \(H\) let \(n\) be its number
of edges, \(T\) the largest time. Cut that largest edge and
rescale relative positions by \(\sqrt T\), the other times by
\(T\). Strip off its explicit scale. The cut leaves a tree of
\(n-1\) Gaussian kernels. Move **all** derivatives on these kernels
to the cut Gaussian and to the smooth inputs, using the independent
tree differences as relative coordinates. Their rescaled Gaussian
masses are one, uniformly for the remaining time ratios in
\([\epsilon/T,1]\), and all rescaled polynomial moments are bounded.
The cut Gaussian now has time one. This proves integrated bounds
even at simultaneous endpoints of the ratios. The same argument
works for a loop on one vertex with no tree edges.

For clarity, if \(d\) additional derivatives fall on cycle
kernels, the common power before testing is
\[
       T^{n-1+11(n-1)/2-6n-d/2}\,dT
              = T^{(n-13-d)/2}\,dT .
\]
Here the first factor includes the time Jacobian. One can first
Taylor-expand the inputs in the rescaled coordinates, then do the
derivative transfers. Differentiating a Taylor remainder in these
coordinates preserves its assigned order by the chain rule and
Taylor's integral formula. Terms above the integrability threshold
therefore converge uniformly on bounded test sets. All terms at
or below the threshold are local jets at the common center.
Subtract their integrals for \(\epsilon\le T\le T_0\), for a fixed
positive reference time \(T_0\), as one local insertion at order
\(k+3\). This prescription uses the very same lower bound
\(\epsilon/T\) on the ratios. For \(L<T_0\) the difference of the
two Taylor integrals is the negative of the integral from \(L\)
to \(T_0\), where the lower ratio bound tends to zero. It has the
required power and logarithm expansion. Taylor expansion to any
higher order gives the full remainder estimates.

This subtraction is performed on the cycle with all other slots
left open. At finite cutoff, attaching the exterior trees on
those slots is identical to attaching them on the subtracted local
vertex, including derivatives of the branches. The cycle with its
distinguished insertion is unique in a one-loop graph. Labelling
slots first and then dividing by permutations gives the same
factor in both descriptions. Thus no overlapping subtractions
occur. The subtraction is independent of the final scale and so
commutes with transport to a larger scale by connected Wick
composition. Fixed positive-time extra edges are smooth test
kernels in the estimates, which justifies passing to the limit.
This constructs \(H[L]\) with the required law. Together the two
facts justify (3) even for derivatives outside the holomorphic
directions.

## 4. The two-loop test

After the allowed changes one has the prescribed order-two
representative, if present, and an order-three representative
\(A\) of Section 2. The one-loop defect of the bare interaction
vanishes by real reflection. At order four the particular solution
is \(\lambda^2 K\) from the
[second-order equation](../second-order/README.md). Its ambiguity
is a tree cocycle. Use Section 2 also on that ambiguity.
An arbitrary
order-five vertex has no loop or positive-order partner entering
order six, and its tree propagation is convergent. With only
integral loop powers take all terms at orders two, four and five
to be zero.

Use the resulting
vertices and zero additional order-six vertex to build a reference
effective family by Wick expansion. Through order six it has
only full-wedge holomorphic vertices on graphs with loops. The
[marked limit](tadpole/finite.md#marked-graphs) applies to all
of those graphs. The preceding uniqueness argument identifies
the lower coefficients with those of the proposed solution.
A possible smooth order-six difference therefore changes the
local defect only by a tree boundary.

The single-insertion one-loop term vanishes by reflection.
The contribution \(\{A,A\}/2\) pairs to zero by the
[even-weight](README.md) and [odd-weight](../weight-two/README.md)
calculations, including mixed terms of different characters.
The same statements apply at fixed \(g\ne0\). Indeed a cocycle
at \(g_0\ne0\) splits by parity of potential count. In parity
\(e=0,1\) multiply its term of count \(w\) by
\((g/g_0)^{(w-e)/2}\). This restores formal closure since the
cubic differential raises count by two. All tests at a given
external count involve only finitely many powers, and at
\(g=g_0\) recover the original coefficients.

To pair the order-four ambiguity with \(J\), only a term of
potential count one, ordinary degree seven and determinant exponent
two can enter. Its class vanishes by the
[degree-seven rank calculation](../weight-two/README.md).
In fact the two-potential sum before sewing must be two, and \(J\)
has odd potential count starting at one. Exact changes within that
one-potential sector pair to zero by the derivation identity.

Finally the detector annihilates smooth tree boundaries of the
remaining invariant full-wedge expression. One may see this by
the [top translation component](../../collaboration/current_complex/README.md#smooth-component-counterterms-on-a-flat-chart-at-fixed-lower-genus).
On the strict one-potential test the invariant absolute
arity-ten part has zero cohomology at exponent three, by
the marked-momentum Koszul calculation there. Among intermediate
holomorphic translation degrees only zero and five can be
invariant, since the traceless linear action on absolute
cohomology is trivial. The full-wedge inclusion appends the
other six exterior generators. Smooth position coefficients
retain the resulting degree-eleven class. Consequently exactness
with smooth coefficients would already force zero pairing.
This argument applies to the sum, with no assumption of closure
on its individual non-invariant pieces. The established
[graph value](../../collaboration/current_complex/README.md#nonzero-integrated-order-g-obstruction-on-the-three-plus-six-cycle)
and [curvature value](../third-order/README.md) now give (1) and
(2), respectively.

## 5. Component and subtraction calculations

Use polynomial coefficient forms and divided powers in the eleven
coordinates. Up to constant signs on species, the linear map is
\(d'\) on every coefficient and, on complementary form degree \(r\),
\((-1)^r\) times the holomorphic gradient from density to vector
and divergence from one-form to scalar. For each homogeneous
degree the [exact calculation](components.py) tests its square
and reduces both parity matrices by integer unit pivots.

| Coefficient degree | Even source rank | Odd source rank |
|---:|---:|---:|
| 0 | 0 | 0 |
| 1 | 384 | 378 |
| 2 | 3,836 | 3,816 |
| 3 | 21,488 | 21,438 |

Thus subtracting the even outgoing and odd incoming ranks from
\(384\binom{10+j}{10}\) gives \(6,24,70\) even linear classes at
\(j=0,1,2\). These are exactly the constant density at \(j=0\)
plus the divergence-free holomorphic coefficients of dimensions
\(5\binom{4+j}{4}-\binom{3+j}{4}\). As a separate check the
trace-zero linear tests alone eliminate the latter through
\(j=11\). Four coefficients still pass the diagonal tests at
each of \(j=1,6,11\), but none pass all shears.

For an explicit check on the exceptional cycle of Section 3, take
the real derivative factors of two heat edges, with both
differences measured in the same direction. Use
\(G_t(x)=(4\pi t)^{-11/2}\exp(-|x|^2/(4t))\). The even Taylor
test in the real coordinate \(x_0\) gives
\[
 \int_{\mathbb R^{11}}x_0^{2j}
        \partial_0 G_t(x)\partial_0 G_u(x)\,dx
 =\frac{2^{j-1}(2j+1)!!}{(4\pi)^{11/2}}
      \frac{(tu)^j}{(t+u)^{13/2+j}} .
\]
Here the double factorial multiplies the odd integers up through
\(2j+1\). These are individual component integrals before any
wedge or field cancellation. The moment follows from a one-variable
Gaussian of variance \(2tu/(t+u)\). On the time square
\([\epsilon,L]^2\) the divergent part for \(0\le j\le4\) is
\[
 \frac{\epsilon^{j-9/2}}{\sqrt2(4\pi)^{11/2}}
 \left(
  \frac1{792},\ \frac{45}{8008},\ \frac{263}{5720},\
  \frac{12369}{19448},\ \frac{7640703}{369512}
 \right)_j .
\]
Indeed order the times, take their ratio \(x\in(0,1)\) and
integrate the larger time from \(\epsilon/x\) to \(L\). In the
lower endpoint coefficient one may extend the ratio from
\(\epsilon/L\) to zero since the omitted integral after scaling
is \(O(\epsilon^{j+1})\) at fixed \(L\). The remaining integral
by \(z=x/(1+x)\) is
\[
             \int_0^{1/2} z^{9/2}(1-z)^j\,dz .
\]
Expansion and an integration-by-parts recursion independently
give the five rational entries in the [receipt](components.json).
All higher moments are convergent.

~~~sh
python3 -B components.py | cmp - components.json
~~~
