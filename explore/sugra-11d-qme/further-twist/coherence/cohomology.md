# Integrated field strengths on the puncture

Use the ten [coordinate opens](../puncture.md) in the constant
two-form $f=F_0\ne0$. Invert just the indicated coordinates on
each intersection. Keep the [density completion](../README.md#4-restore-the-density-and-bound-the-cost-in-jets)
and $g\ne0$. Write $X=\mu/(1-\nu)$, with density fluctuation
$\nu$, and $F=\partial\gamma$, with potential $\gamma$. Require at
least one derivative on each $X$. Allow all jets of $F,\nu$,
with $\partial F=0$. Use the quotient by total derivatives within
these same jets. A simplex form of degree $p$ adds $p$ to signed
arity $D$ and leaves principal weight $W$ unchanged. Write $d=D+p$.
For the linear calculation one can equally use alternating Čech
degree $p$ by [simplex integration](README.md#the-compatible-equation).

Let $\mathbb H^d$ be cohomology for the sum of the Čech differential
and $(-1)^pQ_g$ on these integrated cochains. For integer $k\ge2$,
$$
 \boxed{\begin{aligned}
 (\mathbb H^{4+2k})_{10k-5}&=0,\\
 \dim(\mathbb H^{3+2k})_{10k-5}
  &=\begin{cases}1&k=5,\\0&k\ne5.\end{cases}
 \end{aligned}}                                                   \tag{1}
$$
The surviving class has zero restriction on each single chart.
It cannot be represented by a polynomial interaction. The first
equation concerns obstructions, the second concerns differences
of solutions at a fixed order.

## Removing translations

Write $A^+$ for the unintegrated jets with differentiated vectors
as above, and $A=\Lambda(X_0)\otimes A^+$ when the five undifferentiated
vectors are allowed. Raw cost means $D+W$ on jets, before counting
Koszul generators or simplex forms. On Taylor terms $X_j,F_j,\nu_j$
the raw costs are $2j-1,2j,2j$. A total derivative costs two.

First resolve total derivatives on $A^+$. At positive Koszul degree
$i$ the homology has raw cost at most $10-2i$. To prove this fix the
density count and filter by the number of letters other than $f$.
The first differential treats the Laurent coefficients as constants.
Polarize the slots with independent momenta. A density slot is free
over its momentum ring and kills positive homology. A differentiated
vector slot is the momentum ideal times the vector fibre. Its
inclusion in the free slot, with constant quotient, shifts homology
index up one at unchanged internal degree, counting both derivatives
and exterior labels. For a differentiated form use the
[two shifts for closed forms](../puncture.md#1-total-derivatives-on-the-puncture).
The unrestricted route would leave one fewer derivative than the
minimum. Thus $v$ differentiated vectors and $n$ differentiated
forms require
$$
 i+v+n\le5,\qquad
 \text{internal degree}=i+v+n,\qquad
 \text{raw cost}=v+2n\le10-2i .
$$
Each filtration at fixed density count is finite. The bound also
holds on polynomials and on the all-negative Laurent quotient.

In raw cost $C\ge10$ the integrated inclusion into unrestricted
vectors is injective. Indeed suppose a divergence primitive in $A$
uses at most $s$ undifferentiated vectors with $s\ge1$. Its top
coefficient is a degree-one Koszul cycle in $A^+$ of raw cost
$C-2+s>8$. Subtract a full Koszul boundary using a degree-two
primitive for that coefficient. Iterating removes every bare vector.

Write $D_a$ for the total derivative, with $a$ an abstract slot.
On $A^+$ separate
$$
 Q_g=-X_0^aD_a+Q',\qquad
 qL=Q'L+(D_a X^a)L .
$$
Integration by parts gives the second expression for $Q_g$ on the
quotient. Indeed
$$
 q(D_iB)=D_i(qB)-D_a((D_iX^a)B)
$$
for a coordinate derivative $D_i$. In volume order put
$X_0^1\cdots X_0^5$ first and let $\pi$ extract its coefficient
modulo total derivatives. Acting on that product supplies minus
the divergence in the top coefficient. The contributions from
four translations are total derivatives. Consequently
$$
 \pi Q_g=-q\pi,\qquad q^2=0 .
$$
With simplex coefficients first, send $\alpha P$ to
$(-1)^p\alpha\pi(P)$ for a form $\alpha$ of degree $p$. The map
anticommutes with the total differential as well.

Filter the absolute complex by ordinary arity minus the number
$s$ of translations. The leading differential is transport,
$-X_0^aD_a$, the Koszul differential on $A^+$ in complementary
degree $i=5-s$. Corresponding to degree $d$ and weight $W$ after
projection, the raw cost on $A^+$ is
$$
 d+W-5-p+s\ge8+s\qquad(k\ge2,\ 0\le p\le9)
$$
in the smaller degree of (1). For $s<5$ this exceeds $2s=10-2i$
even in the adjacent lower degree. Only the integrated top
coefficient remains. The bounded filtration and the projection
therefore give
$$
 (\mathbb H^d)_W\ \cong\
 (\mathbb H^{d+5}_{\rm abs})_{W-10}.                            \tag{2}
$$
The absolute side uses all jets before integration. The
[density pairs](../README.md#4-restore-the-density-and-bound-the-cost-in-jets)
contract there on each intersection with the same homotopy,
leaving $\nu=0$ and $\operatorname{div}X=0$ with their derivatives.

At the exceptional degree the class also survives allowing
undifferentiated vectors **in the integrated field-strength complex**.
Resolve the unrestricted quotient by five exterior generators.
The horizontal bound gives exactness in positive degrees here,
even at $p=9$. The [translation exponential](../README.md#1-the-two-gradings-and-the-descent)
splits the total complex into absolute summands. The summand with
all five exterior generators maps precisely by the five insertions
of (2), up to the orientation sign. This proves the injection on
cohomology. It imposes no vanishing on the other summands.

## The orbit and the planar degrees

In strict absolute jets filter by the number of letters other than
$f$, plus Čech degree, plus total auxiliary degree. The four shifts
are zero through three. Use the
[chart reductions](../README.md#2-restriction-to-the-rank-two-background)
and the [changes of frame](../../curvature-coupling/second-order/README.md#the-induced-differential-and-the-changes-of-frame).

* The leading Koszul differential replaces a translation by the
  vector dual to $g f\wedge f/2$. Three regular transverse equations
  impose rank two. Two planar translations survive.
* The linear action of $f$ on the positive jets leaves all planar
  Hamiltonian fields, including the linear fields, and the seven
  tangent directions to the rank-two orbit $U$.
* In a determinant-one frame $G$ taking the reference form to $f$,
  the substitution for the remaining differential is
  $$
     F(z)=f,\qquad X(z)=(dG)G^{-1}z+Gx(G^{-1}z).
  $$
  Here $x$ is the universal planar Hamiltonian field, extended by
  zero on the other coordinates. The differential on this page is
  locally the planar Lie algebra differential plus de Rham and
  Čech differentials.

Filter this last page by base form degree plus Čech degree, denoted
$q$. The stabilizer acts through the planar $SL_2$ on vertical
cohomology. Its action there is trivial by insertion of linear
fields and connectedness. This gives the page
$$
 H^q_{\rm dR}(U)\otimes H^n(\mathfrak{ham}_2)_r
$$
with higher differentials of bidegree $(l,1-l)$ for $l\ge2$.
Frame changes can mix base and linear letters. In particular
one must still test these differentials.

The orbit is the punctured Plücker line over $\operatorname{Gr}(2,5)$.
Even Betti numbers on the Grassmannian count partitions in a
two-by-three rectangle, giving $(1,1,2,2,2,1,1)$. Multiplication
by the hyperplane class adds one box, with successive ranks
$(1,1,2,2,1,1,0)$. By the circle bundle sequence the cokernels
give the even cohomology of $U$ and the kernels give the odd
cohomology one degree higher. Thus
$$
 H^q_{\rm dR}(U)=\mathbb C\quad(q=0,4,9,13),
 \qquad H^q_{\rm dR}(U)=0\quad\text{otherwise}.
$$

The integer $r$ counts $j-1$ per order-$j$ planar vector. Euler
contraction of scaling on the orbit eliminates nonzero base
characters. For $f\mapsto t^{-1}f$ compensate by the inverse of
$\operatorname{diag}(t^{1/2}I_2,t^{-1/3}I_3)$ as in the cited
comparison. The order-$j$ field then contributes
$2j-2+(j-1)/2$. Each base differential counts one in auxiliary
degree. Hence
$$
 W-10=\tfrac52r,\qquad r=4k-6,\qquad
 n+2r+q=d+W-5,\qquad n+q=d+2k+2 .                              \tag{3}
$$
These identities also exclude later differentials of the original
jet filtration. On the surviving entries the count other than
$f$, including Čech degree, is $n+q$. It increases by exactly
one per total degree at fixed weight. The remaining differentials
would increase it by at least two.

## The surviving entry

At $k=2,3,4$ the planar weights $2,6,10$ have zero cohomology
by [absolute](../orders.log) and [relative](planar.md)
elimination. At $k=5$ the only planar degrees are $9,12$ at
weight fourteen. The action and defect require respectively
$n+q=25,26$. Only $(q,n)=(13,12)$ occurs, for the action.
No incoming differential has a source since it would require
$n=11+l\ge13$. No outgoing target exists above $q=13$.
A single chart has base cohomology only in degrees zero and one.

For $k\ge6$ equation (3) requires $n\ge4k-8$ for the action,
one more for the defect. Orders zero through three have exterior
capacities $2,3,4,5$. Thus
$$
 4k-6=r\ge3n-4\cdot2-3\cdot3-2\cdot4-5=3n-30 .
$$
This excludes $k>6$ and every defect. The only remaining case
$k=6,n=16$ vanishes by the [last wedge](planar.md#exterior-chains).
This proves (1).

## The frame test

Pull back to the full frame $G\in SL_5$ by the displayed moving
frame substitution. Its target is the de Rham complex of $SL_5$
with fixed planar cochains, using the induced cover. This is a
filtered chain map already before the two jet reductions. In
a local section write $G=\sigma(f)h$. After the two reductions
the stabilizer matrix $h$ contributes just its planar block
$A\in SL_2$, by
$$
 x(z)\ \longmapsto\ (dA)A^{-1}z+A x(A^{-1}z).
$$
The other block and the shear disappear in the linear quotient.
Thus on this page the map factors through the planar frame bundle
$P$ over $U$.

Let $M$ be the linear planar jet and let $A_9$ be the
[degree-nine functional](planar.md#a-representative-with-one-list-of-polynomial-degrees).
It contains both translations. The curvature $dM-M^2$ in the
planar differential contains a translation in each term, so
$(dM-M^2)A_9=0$. In particular $\operatorname{tr}(M^3)A_9$ is
closed and represents the scalar degree-three factor times the
relative class. Pair the fixed planar cochains with a nine-cycle
detecting $A_9$, which exists by the absolute calculation.
The term with three vertical differentials gives
$$
 \operatorname{tr}\!\left(((dA)A^{-1})^3\right)
 \langle A_9,\text{cycle}\rangle .
$$
The trace represents the nonzero degree-three class on $SL_2$
by restriction to $SU(2)$. Lower numbers of linear slots cannot
supply three vertical differentials. For $P\to U$, the resulting
bidegree $(13,3)$ survives as the top class in $H^{16}(P)$.
On compact retracts the map from the full frame is
$SU(5)\to SU(5)/SU(3)$. The primitive classes of degrees three
and five restrict to generators on $SU(3)$, so Leray–Hirsch
gives injectivity of the pullback. The fixed-frame target has
differential of pure count shift one. The nonzero image survives
the jet filtration.

A polynomial absolute class at weight $35$ could be averaged
over $SU(5)$ by linear insertion **before** localization.
For a term on the frame with $w\ge0$ background forms, its
planar order sum must obey $2r-w=35$. In the transported frame
assign covectors weights $3$ in the plane and $-2$ transversely.
The planar letters and the background have weight
$$
 3r+6w=\tfrac{105}{2}+\tfrac{15}{2}w>30 .
$$
The linear frame form has just six negative directions of
weight $-5$, each exterior. No invariant term can remain.
This contradicts the frame test. The polynomial comparison (2)
uses the same positive horizontal bound, so it also excludes
an integrated polynomial representative.

Finally take Čech cohomology first in the linear difference
problem at $d=13,W=45$. As in the
[two-row calculation](../puncture.md#1-total-derivatives-on-the-puncture),
the only possible degrees after integration are zero and nine.
Indeed at ordinary arity $D=13-p$ even the lowest resolution
cost $D+45-5$ exceeds nine. The horizontal proof above works
on both the polynomial and the all-negative rows. If the
degree-nine component were Čech exact one could subtract a
total boundary and then remove degrees eight through one in
succession. The result would be polynomial, already excluded.
Thus this ambiguity needs the tenfold intersection in the
alternating Čech complex. The assertion is about a closed
difference at first unequal order, after simplex integration.

[Orbit, Pieri and degree replay](verify/check_orbit.py) ·
[output](verify/check_orbit.log) · [planar ranks](planar.log).
