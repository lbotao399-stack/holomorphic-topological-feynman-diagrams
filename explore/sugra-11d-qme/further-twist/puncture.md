# The obstruction to gluing the eleven-dimensional counterterms

Use the [two-loop sum and differential](README.md) on the branch
with vanishing one-loop defect. Keep the ten independent coordinates
of the undifferentiated field strength $f=F_0$. Work on their punctured
affine space, covered by the ten opens on which a single coordinate
is invertible. On intersections allow Laurent denominators in the
specified coordinates. Local functionals are translation-invariant
jet densities modulo total derivatives. Allow formal density fluctuations
as in the original calculation.

* **Ordinary gluing fails.** At $g\ne0$ one cannot choose the ten
  counterterms to agree on overlaps even modulo total derivatives.
* **Gluing up to $Q_g$ boundaries holds**, with higher overlap terms
  through Čech degree nine. The last term is necessary. Its strict
  residue involves at most second derivatives in constant two-form
  space. The resulting counterterms on each chart can be chosen with
  coupling powers **$-2$ through $5$**.
* In the complex including all overlaps, over the polynomial ring in
  $g$, the reduced defect $\mathcal O_g/g$ has a nonzero class already
  modulo $g$. Its class over the ring is killed by $g^3$.

All assertions concern holomorphic full-wedge functionals. The last
bound here is preliminary. The [projected minors](coupling/)
improve the powers to **zero through five** on charts and give
annihilator $(g)$ for the reduced defect, including in potentials.

## 1. Total derivatives on the puncture

For the obstruction to ordinary gluing it suffices to set $\nu=0$,
$\operatorname{div}X=0$ and all their derivatives to zero. This
restriction is a chain map commuting with total derivatives.
Give $X_j,F_j$ auxiliary costs $2j-1,2j$, and each of the five
exterior generators resolving total derivatives cost one. Write $i$
for exterior degree. The [Koszul differential](README.md#1-the-two-gradings-and-the-descent)
$d_K$ raises the auxiliary degree by one. The following bound applies
on each intersection, on polynomials, and with coefficients on the
all-negative Laurent row, meaning the quotient by the monomials with
at least one nonnegative exponent.

**Horizontal bound.** Positive $d_K$ homology is zero in auxiliary
degree greater than nine.

Filter by the number of letters other than $f$. This filtration is
bounded in each auxiliary degree, since just the five translations
have negative cost and all other counted letters cost at least one.
The first differential treats the coefficient in $f$ as constant.
Indeed differentiating that coefficient introduces $F_1$. The same
statement holds for the Laurent quotient, since differentiation
preserves the subspace with some nonnegative exponent.

Polarize the remaining $v$ vectors and $n$ differentiated forms.
Give each exterior generator and each spacetime derivative degree
one in a separate internal grading. The first differential is now
the homological Koszul differential of the total momentum, of
internal degree zero. For $i>0$ a nonzero homology group requires
$$
 i+4v+n\le5,\qquad
 \text{internal degree}=i+n.                                  \tag{1}
$$

Here is the degree calculation. On an independent momentum $p$ let
$P$ be its polynomial ring. A free slot makes the whole product
free over the total momentum ring by changing variables. Use the
following three dimension shifts from the
[polynomial momentum resolution](../curvature-coupling/third-order/uniqueness/README.md#a-momentum-vanishing-lemma).
All exact sequences are tensored over the ground field with the
other independent slots.

1. For the vector module $P^5/pP$, wedge with $p$ into the exterior
   square and continue through exterior degree five to $P/(p)$.
   The four intervening free terms increase the homology index by
   four and the internal degree by four on passing to the remaining
   slots. Each map to the next image multiplies by one momentum.
2. For unrestricted closed two-forms, the embedding into potential
   coefficients sends a two-form to a symbol of one higher order.
   The next map from the five potential coefficients to $P$ is
   contraction with momentum, also of degree one, with image
   the momentum ideal and quotient $P/(p)$. Thus the index and
   the internal degree both increase by two.
3. For forms of order at least one, take the exact sequence into
   unrestricted forms with quotient the constant forms. The long
   exact sequence gives two possible contributions. With $n$
   differentiated slots the unrestricted route in step 2 would
   require only $n-1$ derivatives by induction, impossible in
   the original module. The constant quotient increases the
   index by one with no change in internal degree. It therefore
   requires $n$ derivatives.

With no slots left the differential is zero, the index is at most
five and equals the internal degree. This proves (1) by induction.
Taking slot symmetries preserves the bound. The ordinary spacetime
derivative count is therefore $n$. The auxiliary degree satisfies
$$
 2n-v+i\le 10-i-9v\le9 .
$$
This proves the bound by the finite filtration.

Now fix principal weight 25. An integrated term of signed arity $l$
has auxiliary degree $l+25$. In the Koszul resolution its degree-$i$
representatives have ordinary signed arity $l$ and principal
weight $25-2i$ on the jets. At these weights the Čech cohomology
of integrated symbols, in the range $0\le l\le10$, has just two
possible rows,
$$
 \begin{array}{c|c}
 0 & \text{polynomial densities modulo derivatives}\\
 9 & \text{all-negative Laurent densities modulo derivatives}.
 \end{array}                                                    \tag{2}
$$
To see this, first take Koszul homology on each intersection. Every
degree used, including neighbors for boundaries, is above nine.
For instance at fixed $l$ the term of exterior degree $i$ has
auxiliary degree $l+25-i$ including those exterior generators.
Only the integrated quotient survives. In the other order separate
Laurent monomials by their set of negative coordinates. Removing
the least coordinate outside that set with the exterior sign
contracts the augmented Čech complex unless all ten are negative.
The unaugmented rows are precisely polynomial and all-negative
coefficients. Apply the horizontal bound to both. This proves (2)
and identifies the degree-zero map with ordinary restriction.

In particular a compatible family of primitives would extend as an
integrated polynomial primitive at $l=9$. Its equation would extend
at $l=10$. Taking the homogeneous component suffices even for an
inhomogeneous family. This contradicts the
[three-plus-six pairing](../collaboration/current_complex/README.md#nonzero-integrated-order-g-obstruction-on-the-three-plus-six-cycle)
$$
 \langle\mathcal O_g\rangle=-\frac{63g}{256\pi^{10}} .
$$
The passage through (2) matters because representatives of equal
functionals can differ on every overlap.

## 2. The residue and its order

Use first $g=1$. Denote absolute polynomial cochains by $A$ and
their all-negative Laurent row by $T$. In the strict theory the
graph is annihilated by insertion of constant vectors and constant
two-forms. Closure then gives the ten Ward equations. The
[comparison with constant-vector insertion zero](../curvature-coupling/third-order/constant-forms/tower/translation.md)
at $n=10,D=5$ identifies its integrated class with the descent
of an absolute class of arity fifteen and principal weight fifteen.
There is no second component of arity ten. The same assertion holds
for the [strict mixed bracket](../curvature-coupling/third-order/constant-forms/README.md#application-to-the-graph).

The [punctured calculation](../curvature-coupling/third-order/uniqueness/README.md#the-puncture-with-translations)
gives the connecting isomorphism
$$
 d_{10}: H^5(T)_{15}\longrightarrow H^{15}(A)_{15} .
$$
Thus the graph has a unique preimage as a **class** in this group.
It is nonzero. We may choose a representative invariant under
$SL_5$ and with no linear vector jets. Indeed the
[relative calculation](../curvature-coupling/third-order/uniqueness/README.md#comparing-absolute-and-relative-complexes-at-the-origin)
gives relative cohomology of $T$ zero below degree three, by the
shift by ten. Filter the absolute row by non-linear-slot degree
(count the signed coefficient degree too). Linear Lie algebra
cohomology gives the relative groups tensored with scalar
$\mathfrak{sl}_5$ cohomology after the next differential.
The coefficient modules are finite-dimensional in each bidegree,
and the filtration ranges over at most 24 linear slots. The first
positive scalar degree is three. Thus in total degree five only
the scalar degree zero row remains, and no higher differential
can reach or leave it. This proves the claim by inclusion.

Let $s$ count translations, $m$ positive jets and $-10-b$ the
Laurent degree, $b\ge0$. The positive jets are $X_j$ for $j\ge2$
and $F_j$ for $j\ge1$. They have principal weights $2j-2$ and
$2j-1$. If $x$ counts the positive vector jets, the two degrees give
$$
 m=15+b-s,\qquad m+x\le 5+2s-b,\qquad
 10+2b+x\le 3s .
$$
Hence $s=4,5$, $b\le2$, $s+x\le10$. Pair a Laurent monomial
$\prod_i f_i^{-1-\alpha_i}$ with a polynomial by taking the
coefficient of $\prod_i f_i^{-1}$ in the product. This reads
$\partial^\alpha/\alpha!$ at zero in the ten coordinates, with
$|\alpha|=b$. In particular only $1,10,55$ possible coefficient
functionals occur at the three successive orders. This bounds
the order of the residue, without identifying the graph with
every class allowed by the bound.

## 3. Descending from the tenfold intersection

Use the total differential $\delta+(-1)^p Q$ at Čech degree $p$,
where $\delta$ is the alternating restriction map. Lift the chosen
class to an all-negative Laurent representative $P_9$ on the
tenfold intersection. Now $QP_9$ has zero all-negative part. Solve
$$
 \delta P_{p-1}=(-1)^{p+1} Q P_p,\qquad 9\ge p\ge1 .
$$
For $p=9$ use the vanishing just noted. Each further right side
is closed under $\delta$ by $Q^2=0$ and the preceding equation.
Use the deletion homotopy of §1 at every step. Then $QP_0$
is polynomial and represents $d_{10}[P_9]$ in this sign convention.

The same construction works before strict restriction. Use the
[pair of the density and its variation](README.md#4-restore-the-density-and-bound-the-cost-in-jets)
on $T$ first. Lift the strict cocycle, then at each positive pair
count correct its $Q$ error by replacing one $Q\nu$ jet with the
matching $\nu$ jet and dividing by the pair count, with negative
sign. The free pair contraction works on $T$ because it does not
act on $f$. The differential increases vector count by at most one
and the contraction decreases it by one. The coordinate change
between trace jets and $Q\nu$ jets preserves vector count. Thus
$P_9$ still uses at most ten vector letters. The corrections converge
in the density completion. The remaining nine Čech steps each
introduce at most one vector letter.

To identify the resulting functional, apply the
[translation exponential](README.md#1-the-two-gradings-and-the-descent)
to $P_p\tau_1\cdots\tau_5$ and take exterior degree zero.
This inserts five translations, commutes with $Q$ modulo total
derivatives and commutes with restriction. The remaining polynomial
discrepancy at degree zero is an integrated $Q$ boundary. Indeed
the polynomial translation lift of the graph has just the stated
absolute class after strict restriction, and the free pair
contraction gives the same comparison on polynomial absolute
cochains before restriction. The discrepancy can therefore be
removed by a **polynomial** change of the chart primitives, the
same on every chart, allowing the density completion.

Write $B_p$ for the integrated terms. Their signed arity is $9-p$
and their principal weight 25. They obey
$$
 Q B_0=\mathcal O_1,\qquad
 \delta B_{p-1}=(-1)^{p+1} Q B_p .
$$
Here $\mathcal O_1$ denotes the whole sum evaluated at $g=1$.
If $B_9$ had zero Čech class modulo derivatives, subtract a total
boundary to eliminate it. By (2) one could then eliminate degrees
eight through one, contradicting §1. This also excludes $B_9$
being a $Q$ boundary on the last Čech row. In particular the
five-translation part of the strict residue survives integration.
At $s=5$ it has the following possibilities before taking
cohomology.

| Extra poles $b$ | Positive jets $m$ | Positive vectors $x$ | Maximal orders of $X,F$ |
|---:|---:|---:|---:|
| 0 | 10 | 1, 3, 5 | 4, 3 |
| 1 | 11 | 1, 3 | 3, 2 |
| 2 | 12 | 1 | 2, 1 |

Indeed the excess principal weight beyond the minimum of one
per positive jet is $5-2b$. These bounds concern the last
overlap term, not the derivatives of the single-chart density.

## 4. The coupling

Restore $g$ by replacing every $F$ by $\sqrt g F$ and multiplying
by $\sqrt g$, as in the [single-chart construction](README.md#4-restore-the-density-and-bound-the-cost-in-jets).
At degree $p$ the bound on vector count $v$ and the power of $g$ are
$$
 v\le10+(9-p)-5=14-p,\qquad
 \frac{10-p-v}{2}\ge-2 .
$$
The polynomial change obeys the same inequality. The power is
integral since the signed form count $9-p-v$ is odd by the
principal weight. At $p=0$ the largest possible exponent is five.
Thus the reduced defect $\mathcal O_g/g$ becomes exact upon
multiplication by $g^3$ in the complex over polynomial couplings.

At $g=0$ the differential preserves the number of forms.
The specialization of the reduced defect has one form. A primitive
for it can be projected to that count. But its last overlap would
have signed arity zero and one form, requiring **minus one vector**.
Therefore the last term vanishes. Equation (2) again reduces the
primitive to a polynomial one on the full affine space, excluded
by the same pairing now equal to $-63/(256\pi^{10})$. Thus the
class is nonzero even after specialization. The smallest power
of $g$ killing it lies between one and three. The [sharp calculation](coupling/) attains one.

Run `python puncture.py | diff - puncture.log`.
The [integer replay](puncture.py) checks all 59,049 negative-support
and intersection pairs, the signs of the ten connecting steps on
the exterior Koszul model, the horizontal degree shifts, and the
[residue profiles](puncture.log). The physical input is the
[separate graph replay](pairing.py). The [mixed comparison](../curvature-coupling/third-order/comparison.md)
determines cancellation of the entire residue.
