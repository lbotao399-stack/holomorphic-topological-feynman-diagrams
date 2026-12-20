# Where the two-loop supergravity anomaly becomes exact

Take the flat minimal twist on $\mathbb C^5\times\mathbb R$.
Use the [two-loop graph](../collaboration/current_complex/README.md#nonzero-integrated-order-g-obstruction-on-the-three-plus-six-cycle)
on the branch with vanishing one-loop defect, so that its consistency
equation is the closedness of the integrated sum. Denote this sum by
$\mathcal O_g$ in the unrooted convention, with $g\ne0$ the cubic coupling.
The further twist of [Raghavendran, Saberi and Williams, §4](https://arxiv.org/abs/2111.03049)
sets the background field strength to $dz_1\wedge dz_2$.

**Result.** In the translation-invariant holomorphic jet algebra,
including the density and divergence fields, there is a counterterm $B$
of even parity with
$$
 \boxed{\quad Q_g B=\mathcal O_g
       \pmod{\text{total derivatives}}\quad\text{on }F_{12}\ne0 .\quad}
$$
Here $F=\partial\gamma$ is the **total** field strength. One may use
polynomials in differentiated fields with $F_{12}^{-1}$ adjoined,
and the usual formal dependence on the density fluctuation $\nu$.
One may instead use the [explicit recursion](recursion.md) in fluctuations
at $F=dz_1\wedge dz_2$. Both versions use at most 20 derivatives
on any vector field and 19 on any field strength or density. There
are no inverse spacetime derivatives. With this sign, subtract $B$
at the order of the defect.

The bare anomaly has **no** such primitive polynomial in all field
strengths, even allowing power series in $\nu$. At $\nu=0$ the
[three-plus-six cycle](../collaboration/current_complex/README.md#nonzero-integrated-order-g-obstruction-on-the-three-plus-six-cycle)
would then give
$$
 0=\langle Q_g B\rangle=-\frac{63g}{256\pi^{10}} .
$$
A finite polynomial in the shifted fields would give a polynomial
before the shift by the inverse affine substitution. This also
rules out that form of the counterterm.

The arguments are for the holomorphic full-wedge local functional.
They identify the image of the obstruction after further twisting.
The [global calculation](puncture.md) proves that the primitives
cannot agree modulo total derivatives on the puncture. They can
be chosen to agree up to $Q_g$ boundaries with higher overlap
terms. The [two projected ranks](coupling/) give a **polynomial**
primitive in the cubic coupling, of degree at most five. The
class after dividing the graph by $g$ is killed precisely by $(g)$.
The [calibrated graph plus curvature bracket](../curvature-coupling/third-order/comparison.md)
admits a primitive at the origin polynomial in $g$. The bare graph still needs
field-strength denominators.

**All orders.** On this chart the [local master equation](orders.md)
has a solution for independent curvature and loop parameters, with
the vacuum fixed. The [vanishing proof](rigidity.md) also controls
equivalence of solutions in the specified degrees.
[Integer planar differentials](orders.log).

On all ten charts the [compatible quantum equation](coherence/)
extends to every order. In differentiated vectors and field strengths
the [curvature term](coherence/low.md) is globally nontrivial.
After adjoining potential generators it is exact at first order.
A [fifth-order class](coherence/potentials.md) survives even in
potentials and restricts to zero on every individual chart.
[Planar representative and ranks](coherence/planar.md).
Keeping the scalar and one-form potentials gives an additional
[third-order choice](coherence/scalar.md). Its coefficient in
the two-loop correction is fixed by [preservation of the volume
observable](coherence/quantum.md#the-volume-test).
Dropping the derivative restriction on vectors adds precisely
[two fourth-order choices](coherence/translations/). A quantum
homotopy for any nonzero holomorphic translation fixes both.
They admit [space-dependent sources](coherence/translations/profiles.md).
The [order-six symmetry](coherence/translations/stabilizer.md)
acts nontrivially on translation homotopies at $\lambda=0$.

## 1. The two gradings and the descent

Write $\rho=1-\nu$ and $X^a=\mu^a/\rho$ with $a$ a vector slot.
Use $D_a$ for the total derivative. The source volume identifies
a four-form with a vector by contraction, indicated by $\sharp$.
The [tree differential](../curvature-coupling/density.md) on this
subalgebra is
$$
 Q_g X^a=-X^bD_bX^a+\frac{g}{2\rho}(F\wedge F)^{\sharp a},
 \qquad Q_g F=-\mathcal L_XF,\qquad Q_g\rho=-D_a(\rho X^a).
$$
The components of $X$ anticommute. Those of $F,\nu$ commute.
Write $X_j,F_j,\nu_j$ for their order-$j$ Taylor terms.
Count each $X,F$ once for the arity, ignoring $\nu$. The principal
weights are $2j-2,2j-1,2j$ respectively. Thus $Q_g$ increases
arity by one and preserves principal weight. Call their sum the
auxiliary degree, as in the
[puncture calculation](../curvature-coupling/second-order/README.md).
The costs are $2j-1,2j,2j$. A total derivative raises the cost by two.

With $m$ cubic form vertices the graph uses $11-2m$ vectors
and $2m-1$ field strengths. By the [individual Ward identities](../collaboration/gamma_ward.md)
there is one exterior derivative on every external potential, also
in the presence of arbitrary density jets. The ten momentum columns
and the remaining $13-m$ vertex derivatives give
$$
 \begin{aligned}
 \text{arity}&=11-2m+2m-1=10,\\
 \text{principal weight}&=2(23-m)-2(11-2m)-(2m-1)=25,\\
 \text{auxiliary degree}&=35 .
 \end{aligned}
$$
Replacing $\mu$ by $\rho X$ preserves these counts. The ten
momentum columns use the total momentum of each site, including
all its external $\nu$ insertions. There is no restriction to
zero density momentum.

Resolve the five total derivatives by exterior generators $\tau_i$
of arity $-1$ and principal weight two. Their Koszul differential is
$$
 d_K=\sum_{\substack{i=1\\\mathrm{coordinate\ derivatives}}}^5
 D_i\,\partial_{\tau_i}.
$$
The generator $\tau_i$ transforms as the derivative $D_i$.
Equivalently this is the canonical pairing of the derivative
with the odd derivative on the exterior algebra.
The [momentum lemma](../collaboration/current_complex/README.md#translation-descent-for-the-field-strength-cochain)
applies before any localization. To recall the argument, each
polarized slot is a module over its momentum coordinates. A closed
form slot embeds in the free potential module by the exterior
derivative, with quotient the momentum ideal. All unrestricted
vector and density slots are free. A divergence-free vector
coefficient modulo its momentum line embeds in the exterior square
by wedging with that momentum. The nonfree modules are torsion-free
and free off the zero momentum of that slot. With at least five
slots the five total momenta form a regular sequence. Away from
the joint origin use the free slot to change variables. At the
origin the depth is at least the number of slots by using one
coordinate from each slot, so the origin cannot become associated
before the fifth step. This also applies to the momentum ideal.
Consequently successive inclusions into potential slots stay injective
after balancing, by the long exact Koszul sequence. Taking polarization
symmetries and $SL_5$ invariants is exact degree by degree. This
justifies reading the consistency equation in field strengths.

Choose $\xi_0$ representing $\mathcal O_g$ and recursively solve
$$
 d_K\xi_{j+1}=-Q_g\xi_j,\qquad 0\le j<5 .
$$
At the first step this is integrated closedness. At each next step
the right side is a cycle and positive Koszul homology vanishes.
In exterior degree five this gives $Q_g\xi_5=0$. Each lift can be
chosen invariant, with arity $10+j$ and weight $25-2j$ in the
ordinary fields. In the presence of formal $\nu$ take coefficients
by density count in the Koszul equation, which preserves that count.
All equations at a fixed count are finite rational linear systems
on the tensor coefficients of the graph.

Let $\iota_i$ insert the constant vector $\partial_{z_i}$, that is,
differentiate in the corresponding odd $X_0$ coordinate. Define
$$
 I=\sum_{\substack{i=1\\\mathrm{translation\ generators}}}^5
 \iota_i\partial_{\tau_i}.
$$
Odd derivatives on different factors anticommute. On the displayed
generators $\{Q_g,\iota_i\}=-D_i$. Therefore
$$
 [Q_g,I]=-d_K,\qquad [d_K,I]=0,\qquad
 e^{-I}(Q_g+d_K)e^I=Q_g .
$$
The exponential ends at the fifth power. In particular
$$
 A=e^{-I}(\xi_0+\cdots+\xi_5),\qquad Q_g A=0 .
$$
The component of $A$ of exterior degree $j$ still has ordinary
arity $10+j$ and weight $25-2j$, with the $j$ exterior labels
retained. **It suffices to solve $Q_g P=A$ on absolute jets**.
Then $B=[e^I P]_{\tau=0}$ has the required variation. This
direction uses no Koszul exactness for localized or shifted coefficients.

## 2. Restriction to the rank-two background

First set $\nu=0$ and $\operatorname{div}X=0$, with all their
derivatives. This commutes with the differential. Write $f=F_0$,
$t=f_{12}$ and work over the ring with $t$ inverted.
The following restriction on absolute strict cochains is a
quasi-isomorphism, namely a map inducing an isomorphism on
cohomology. It retains the de Rham forms on the nonzero $t$ line
and the ordinary cochains of **all** planar Hamiltonian fields,
including the constant vector fields. Explicitly, let $x$ denote
the odd universal planar Hamiltonian field, extended by zero on
the other coordinates. Put
$$
 G=\operatorname{diag}(t^{-1},1,t,1,1),\qquad
 F(z)=t\,dz_1\wedge dz_2,\qquad
 X(z)=(dG)G^{-1}z+Gx(G^{-1}z).
$$
Here $d$ acts on base variables and the differential on $x$
is $-x\cdot\partial x$. In particular the first term of $X$
retains the $dt/t$ test.

**Proof of the comparison.** Use the chart argument of
[the second-order calculation §1](../curvature-coupling/second-order/README.md#1-puncture-the-ten-dimensional-space-of-constant-two-forms)
on just this one chart. The following details specify the
comparison including its coefficient ring. Write uniquely
$$
 f=t(dz_1+u)\wedge(dz_2+v)+b ,
$$
where $u,v$ are transverse covectors and $b$ a transverse two-form,
all expressed in directions $3,4,5$. This follows by reading
$u_i=-f_{2i}/t$, $v_i=f_{1i}/t$ and subtracting.
Count all letters other than $f$, including $X_0$. Filter by
this count plus auxiliary degree. In each degree the filtration
is bounded since $X_0$ is exterior with five components, and
all other counted jets cost at least one. On the target count
planar letters and base differential forms.

1. The leading differential replaces $X_0$ by $g(f\wedge f)^\sharp/2$.
   Its three transverse components are
   $gt(b_{45},-b_{35},b_{34})$. The other two are linear combinations
   by contraction with $dz_1+u,dz_2+v$. These three independent
   coordinates form a regular sequence. Koszul contraction sets
   $b=0$, leaving two translation letters.

2. The next differential is the action of $f$ on the positive
   jets. In a frame with $f=dz_1\wedge dz_2$ the maps on fields
   are $X_{j+1}\mapsto-d\iota_X f$ and
   $F_j\mapsto g(f\wedge F_j)^\sharp$, $j\ge1$, with $d$ here
   the spacetime exterior derivative. A closed vector has
   planar part Hamiltonian and independent of transverse position.
   Its remaining transversely divergence-free part is a boundary.
   Indeed contract it with the transverse volume, take the transverse
   polynomial Poincaré primitive and apply the full exterior derivative
   to that one-form. Divide by $g$ to give the required two-form.
   A closed two-form in the kernel has no two-transverse component.
   Take a primitive and subtract an exact form to remove its
   transversely closed transverse part. The remaining planar one-form
   gives a vector by contraction with $f$. Correct its divergence
   by integrating in a transverse coordinate. These homogeneous
   polynomial operations dualize at each Taylor order. At order
   one in $X$ the target $F_0$ was excluded, so in addition to
   $\mathfrak{sl}_2$ the seven tangent directions to the orbit
   remain. Equivalently they are the image of
   $\mathfrak{sl}_5\to\Lambda^2$ at $f$.

3. On $b=0$ extend the matrix $G$ to the chart by taking the
   rows of $G^{-1}$ to be $t(dz_1+u),dz_2+v,t^{-1}dz_3,dz_4,dz_5$.
   It has determinant one. Substitute $F(z)=f$ and the same formula
   for $X(z)$, now with all seven base differentials.
   This is an actual chain map. For $M=(dG)G^{-1}$,
   $dM=M\wedge M$ and $df=-M^{\mathsf T}f-fM$. Differentiating
   the transported planar field gives the mixed vector brackets,
   and $f\wedge f=0$. On the preceding page this map sends the
   seven tangent letters isomorphically to the seven base
   differentials, and restricts the remaining letters to the planar
   fields. The frame and its inverse have only Laurent denominators
   in $t$. The linear contractions are over this chart since the
   frame trivializes the constant-rank maps. Thus the filtered
   comparison is an isomorphism on cohomology.

4. Contract the six affine coordinates $u,v$ in the target
   by their Euler field, dividing the contraction on each positive
   homogeneous piece by its degree, counting their differentials.
   This homotopy anticommutes with the planar differential.
   It leaves the stated one-parameter restriction. In particular
   it does not discard the degree-one cohomology of the punctured
   line.

## 3. The restriction of every descent term is zero

Test the $SL_5$ action that gives covectors in the plane weight
$3$ and transverse covectors weight $-2$. A planar order-$l$
vector contributes $3(l-1)$, a diagonal linear field contributes
zero and each background form contributes six. In exterior degree
$j$ consider a monomial in the restricted strict cochain with
$k$ background forms. The vector orders, including diagonal
linear slots, satisfy
$$
 2\sum_{\substack{l\\\mathrm{vector\ slots}}}(l-1)-k=25-2j .
$$
The total weight, including the possible negative exterior labels,
is at least
$$
 3\,\frac{25-2j+5k}{2}-2j
 \ \ge\ \frac{25}{2}>0
 \qquad(0\le j\le5).
$$
An invariant cochain vanishes on every such tuple. This tests
the $dt/t$ term as well. No exactness of the planar Hamiltonian
cohomology is needed. Since restriction is a quasi-isomorphism,
each coefficient of $A$ is a boundary over the Laurent chart.
The argument tests the **whole translation descent**. Testing
only $\xi_0$ would omit possible obstructions.

## 4. Restore the density and bound the cost in jets

On absolute cochains replace the trace jets of $X$ by the jets
of $Q_g\nu=\rho\operatorname{div}X-X^aD_a\nu$. At each order this
is invertible in the density completion. Equivalently solve
$\operatorname{div}X=(Q_g\nu+X^aD_a\nu)/\rho$ and differentiate.
Use any trace-free splitting of the remaining vector jets.
The kernel of restriction is the ideal generated by the jets
of $\nu,Q_g\nu$. In each positive power of this ideal modulo
the next, the differential is the strict one plus the free pair
differential $\nu\mapsto Q_g\nu\mapsto0$, including all jets.
Replace one $Q_g\nu$ by $\nu$ as an odd derivation and divide by
the pair count. Its anticommutator with the differential is one.
An arbitrary lift of a strict primitive can therefore be corrected
successively in this ideal. At fixed auxiliary degree only $\nu_0$
can contribute arbitrarily many pair letters, so this is exactly
the allowed completion. No new field-strength denominator is needed.

The two gradings of §1 extend to the Laurent ring. Projecting
to the required homogeneous component of the primitive, then
undoing the descent, gives arity nine, weight 25 and auxiliary
degree 34. Write $v$ for the total number of odd vector jets.
At most five have cost $-1$, at most 24 have cost one on the
strict locus and at most 25 have cost one with the trace restored.
All higher vector jets cost at least three. Since $v$ is even,
$$
 v\le34,\qquad
 2\,(\text{total number of derivatives})=34+v\le68.
$$
Indeed $v\ge36$ would cost at least $-5+25+3(36-30)=38$.
A single vector jet must obey $2j-1\le34+5$ and a single even
jet $2j\le34+5$. The respective maxima are 20 and 19.
Differentiating an inverse field component uses the chain rule,
with the same cost. Substitution $F=\partial\gamma$ thus uses
potential jets of order at most 20. This is uniform in fluctuation
order.

At $g=1$ denote the resulting primitive by $B_1$. The graph has
$2m-1$ form slots at coupling order $m$. For $g\ne0$ set
$$
 B_g(X,F,\nu)=\sqrt g\,B_1(X,\sqrt g F,\nu).
$$
The differential intertwines this substitution by its displayed
formula. In a term of vector count $v$ the signed number of
form letters is $9-v$, giving the integer exponent $(10-v)/2$.
There is no square-root choice in the answer. This gives a
Laurent bound from $-12$ through $5$, without claiming those
extremes occur. The [overlap construction](puncture.md#4-the-coupling)
first improves the lower bound to $-2$. The [coupled calculation](coupling/)
raises it to zero for a suitable choice.

## Exact checks

From this directory with Python and SymPy,

```sh
python jets.py | diff - jets.log
python nonlinear.py | diff - nonlinear.log
```

[Linear homotopy](jets.py) · [ranks](jets.log) ·
[nonlinear signs, chart and translations](nonlinear.py) · [log](nonlinear.log).
These checks use the derivative variables themselves, with an
independent exterior-algebra expansion for the nonlinear identities.
The [recursion](recursion.md) gives the formal primitive at the
specified background without a search in localized cohomology.
