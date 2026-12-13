# Central multiplication through the decomposable cone

At unit coupling write $Q$ for the field-strength differential and
$X_j,F_j$ for Taylor terms of order $j$, with the notation of the
[volume criterion](volume.md). Write $q$ for ordinary cochain degree
and $w$ for **principal weight** here. Use all linear vector fields of
trace zero until explicitly passing to the relative complex.

There is a small test for central multiplication in weight fifteen.
Only the origin of the cone of decomposable constant two-forms can
contribute to it. The calculation below gives the test, including
the cohomological shift by seven and all linear-vector slots.

## Eliminate translations

Let $S$ be the polynomial ring on the ten coefficients of $F_0$.
With the fixed volume identifying four-forms with vectors, let
$v=*(F_0\wedge F_0)/2$, and put
$$
 R=S/(v^1,\ldots,v^5),\qquad
 \mathcal B=C^\bullet_{\rm GF}(E)/(X_0,v).
$$
This is a differential quotient since $QX_0=v$ modulo $X_0$ and
$QF_0$ modulo $X_0$ is the infinitesimal linear action, preserving
the ideal. As a module, $\mathcal B$ is $R$ tensored with the free
graded-commutative jet cochains of positive Taylor order, imposing
divergence zero and closedness on their letters.

**Lemma.** For any closed field-strength cochain $A$ whose image in
$\mathcal B$ is exact, $\kappa A$ is exact, where
$\kappa=F_{0,ab} X_0^a X_0^b/2$.

Subtract the differential of a lift of the primitive. The part with
zero translations then lies in the ideal of $v$, say $\sum_i v^i P_i$.
Subtract $Q(\sum_i X_0^i P_i)$ as well. This leaves at least one
translation in every monomial of $A$, hence at least three in the
closed product. The part of $Q$ lowering translation number by one
is precisely
$$
 \delta=\sum_i v^i\,\frac{\partial}{\partial X_0^i}.
$$
There is no lower part. This Koszul differential has zero homology
in translation numbers at least three. Indeed assign weights
$(1,0,0,1,0,2,2,2,0,0)$ to the ten entries $12,13,\ldots,45$ in
lexicographic order. The leading terms of $v^3,v^4,v^5$ up to sign
are $15\cdot24,\ 13\cdot25,\ 12\cdot34$, using the pairs as entry
labels. They are pairwise coprime, so every initial segment is a
Gröbner basis and the sequence is regular. Explicitly, a nonzero
remainder modulo an initial segment has leading term still outside
its leading ideal after multiplication by the next leading term.
Resolving these three equations first leaves a Koszul complex of
length two. The extra jet variables just tensor this calculation
with a vector space.

The lowest translation term of the product is $\delta$-closed. Remove
it by subtracting the full $Q$ of a primitive with one more translation.
Iterate up to translation number five. This proves the lemma, since
the changes to $A$ also changed the product only by boundaries. All
lifts can be taken at the required gradings and invariant when the
input is invariant, by complete reducibility in the finite jet
spaces at fixed degree and weight.

## Puncture the cone

Let $U=\operatorname{Spec} R-\{0\}$. The five equations say that the
two-form has rank at most two. On $U$ the rank is two, a single
$SL_5$ orbit of dimension seven. Use the Čech cover by the ten
nonvanishing entries. The Pfaffian resolution, with shifts in the
polynomial degree of $F_0$, is
$$
 0\to S(-5)\xrightarrow{v}S(-3)^5
 \xrightarrow{F_0}S(-2)^5\xrightarrow{v^{\mathsf T}}S\to R\to0 .
$$
The compositions vanish by $F_0v=0$. On each patch a change of frame
splits off an invertible skew block of size two. The remaining skew
block of size three has three independent entries, obtained from
the original ones by shifts using the other coordinates. In that
frame the complex is an isomorphism on the size-two summand and
the Koszul resolution in those three entries, up to units. Thus
positive homology is supported at the origin. Starting from the left,
each successive cokernel already resolved has depth at least $10-i$
at the origin after $i$ free steps by the depth lemma. Hence it has
no nonzero finite-length submodule. Induction removes every possible
positive homology group.

On punctured affine ten-space the only positive Čech cohomology of
the polynomial ring is in degree nine. Indeed each Laurent monomial
with some but not all exponents negative has a contractible subcomplex
by adjoining or deleting a fixed index of nonnegative exponent.
All-negative exponents contribute in degree nine. In polynomial degree
$-10-b$ these monomials give $S_b^\vee$ by the coefficient of the
inverse product of all variables, equivariantly for $SL_5$.
Apply this calculation to the displayed resolution. The degree-nine
row is the dual resolution read backwards by the symmetry of its
shifts and maps. Thus
$$
 H^0(U,\mathcal O)=R,\qquad
 H^6(U,\mathcal O)_{-5-b}=R_b^\vee\quad(b\ge0)
$$
with no other groups or twists. On the latter row, each $F_0$
coordinate acts by the transpose of polynomial multiplication.

The derivation $Q$ extends to each localization by the quotient rule.
To keep all filtrations bounded, use auxiliary degree $q+w$. An
$F_0$ coordinate has degree zero, an $X_j$ has degree $2j-1$ and an
$F_j$ has degree $2j$ for $j\ge1$. The differential raises this
degree by one. At fixed auxiliary degree there are only finitely many
positive-jet monomials. Grade by $w$ on the stable patches, including
the negative powers of $F_0$. At fixed $w$ this computes the ordinary
complex with localized coefficient degree included in $q$.

Consequently the Čech-first calculation has just the rows
$\mathcal B$ and
$$
 T=H^6(U,\mathcal O)\otimes
   \{\text{positive-order jet cochains}\}.
$$
Here $Q$ includes the infinitesimal linear action on the coefficient
dual. The only possible differential between the rows after their
cohomology is taken is
$$
 d_7\colon H^{q-7}(T)_w\longrightarrow H^q(\mathcal B)_w .
$$

## Vanishing over the punctured cone at weight fifteen

We compute the same Čech total complex by first fixing the constant
two-form $f\in U$. The ordinary de Rham algebra on $U$ embeds into
the jet complex via $df\mapsto Qf$, with the entries understood
coordinate by coordinate. Indeed $Qf$ uses only $X_1$, and its
linear map onto the tangent space is surjective by transitivity.
The exterior ideal $J$ generated by these seven independent
one-forms is differential and $J^8=0$.

Filter by degree in $J$ plus Čech degree. The first differential is
vertical, setting $Qf=0$ so the allowed linear fields are exactly
the stabilizer of $f$. Its action is linear over the base. The
associated graded in horizontal degree $i$ is the vertical complex
tensored with $\Omega^i_U$. In each auxiliary degree these are
vector bundles with differentials of constant rank by equivariance.
Thus on the affine intersections taking cohomology commutes with
sections, and it suffices to compute the vertical fibre.

Choose $f=dp\wedge dq'$ on a plane $P$ and let $K$ be the transverse
three-space. The symbol $q'$ here denotes the second planar coordinate.
At the linear level on inputs we have, up to signs,
$$
 X_{j+1}\longrightarrow F_j\longrightarrow X_j,\qquad
 X\longmapsto d\iota_X f,\qquad F\longmapsto *(f\wedge F)
 \qquad(j\ge1).
$$
The kernel on vectors consists of a planar Hamiltonian vector field
depending only on the plane and a transverse vector field divergence
free in $K$ with polynomial dependence on $P$. Every transverse part
is in the image. Its contraction with the transverse volume is a
transversely closed two-form. Take a primitive by the polynomial
Euler homotopy in $K$, then its full exterior derivative as $F_j$.
Conversely a closed two-form in the kernel has zero two-transverse
component. Take a homogeneous primitive and subtract an exact
one-form to remove its transversely closed transverse part. The
remaining one-form equals $\iota_X f$ for a planar-valued vector.
Complete it to a divergence-free field by integrating minus its
divergence in one transverse coordinate. Both constructions preserve
the asserted orders. For $j=1$ the linear fields are restricted to
the stabilizer, exactly the kernel on vectors in that order.

Hence the subalgebra of planar Hamiltonian fields vanishing at the
origin, including the linear $\mathfrak{sl}_2$, induces an isomorphism
on linear homology. It is closed under the bracket. Restriction
therefore induces an isomorphism on vertical cohomology as well.
Indeed filter the cochains by the number of positive-order letters.
The linear part preserves the number and the bracket part increases
it. At each auxiliary degree the filtration is finite and the linear
comparison is an isomorphism on cohomology of free cochains by the
tensor product rule.

The stabilizer $(SL(P)\times SL(K))\ltimes\operatorname{Hom}(P,K)$
is connected. Its infinitesimal action on vertical cohomology is
zero by Cartan insertion of its linear vector fields. Thus the
equivariant cohomology bundle is canonically constant after
identifying one fibre. The next differential is ordinary de Rham
on this constant bundle, together with the Čech differential.
To see the connection directly, contract the one-horizontal part
of $Q$ with any fixed linear field of trace zero. On a vertical
cocycle its class is the infinitesimal action by the Cartan identity,
since the extra term is a vertical boundary. This kills equivariantly
constant sections and the tangent vectors so obtained span at
every point. The Leibniz rule gives the asserted differential
on all forms.

On this page of cohomology the de Rham factor has only weight zero.
Contraction by the Euler vector field on the cone gives a homotopy
on every nonzero weight, with the usual total complex sign on Čech
degrees. It commutes with restriction on these dilation-stable patches.
To compute the fibre character under principal scaling $t$, send
$f$ to $t^{-1}f$ by
$$
 g_t=\operatorname{diag}(t^{1/2}I_P,t^{-1/3}I_K)\in SL_5
$$
on a sixth-root cover. Returning the scaled planar order-$j$ input
to the chosen fibre by $g_t^{-1}$ gives the factor
$t^{2j-2+(j-1)/2}=t^{5(j-1)/2}$. Thus weight fifteen requires
$\sum(j-1)=6$ on planar inputs.

For the linear $\mathfrak{sl}_2$ relative complex, an order-$j$
planar field is a binary form of degree $j+1$, with $j\ge2$.
The invariant multiplicities are the weight-zero minus weight-two
coefficients of
$$
 \prod_{j=2}^7\prod_{a=0}^{j+1}
 (1+u_j z^{2a-j-1}).
$$
At the required total $\sum(j-1)$, only $u_4^2$ and $u_2u_3u_4$
survive, with multiplicities $3-2=1$ and $18-17=1$. The alternating
pairing on quintics has nonzero differential. On
$p^3,p^3q',(q')^5$ only the bracket of the first two can yield
two quintics, and that bracket is $3p^5$. Pairing with $(q')^5$
is nonzero. This proves relative acyclicity. Including the linear
letters gives the same vanishing by filtering by the number of
nonlinear inputs and taking $\mathfrak{sl}_2$ cohomology first.
Thus the whole punctured Čech total complex is acyclic in weight
fifteen. Both filtrations used here have finite horizontal and
Čech ranges.

## The remaining finite support calculation

The two rows now give actual isomorphisms
$$
 H^q(\mathcal B)_{15}\ \cong\ H^{q-7}(T)_{15}.
$$
For the product test one needs $q=15$. In $T$, filter by the
ordinary degree excluding $X_1$ letters, including the negative
coefficient degree. The part preserving that degree is exactly the
$\mathfrak{sl}_5$ differential with its module action. On the
first cohomology page one obtains the scalar cohomology of
$\mathfrak{sl}_5$ tensored with the invariant cochains without
$X_1$. Indeed the nontrivial irreducible summands give zero
cohomology by the quadratic Casimir homotopy. The next differential
is the relative one. The curvature term from $QX_1$ involving
$F_0,F_1$ raises the filtration by two, so does not enter this
differential. In particular the relative differential squares to
zero on the invariants.

In relative degree $r$ and coefficient $R_b^\vee$ there are
$r+5+b$ inputs from $X_{j\ge2},F_{j\ge1}$ of total principal
weight $10-b$. In particular $0\le b\le10$ and $r\le5$.
The component independent of $F_0$ is the usual bracket differential
on those inputs. Each occurrence of $F_0$ lowers $b$ by one by
dual multiplication. This is the full finite calculation required
at the origin. Vanishing of the relative groups in degrees
$8-a$ for scalar linear cohomology degrees $a$ implies
$H^8(T)_{15}=0$, hence the translation lemma applies to **every**
degree-fifteen weight-fifteen class.

[Integer checks](cone.py) · [Receipt](cone.json)

~~~sh
python -B cone.py | cmp - cone.json
~~~

## Consequences for the entire degree-ten graph class

The [origin calculation](support/README.md) gives zero relative
cohomology in **all** degrees. On 1,448 invariant cochains the
incoming ranks for $r=-7,\ldots,5$ are
$$
 0,2,7,16,40,83,115,144,149,101,47,17,3.
$$
They total 724 and account for the full complex with the outgoing
ranks. Hence $T$ and $\mathcal B$ are acyclic in weight fifteen.
The lemma proves
$$
 \kappa\cdot H^q_{\rm GF}(E)_{15}=0
 \qquad\text{for every ordinary degree }q.
$$
In particular the kernel in the [volume criterion](volume.md)
is the entire domain. The order-one pairing is adjustable when
both the linear density and its degree-twelve partner are admitted.

In fact the mixed bracket can reproduce the full degree-ten graph
class, modulo tree boundaries, at every coupling power. We spell out
the additional step because matching a single cycle would not
establish it. From here on $w$ denotes **potential count** as in
[the even-weight theorem](README.md).

First the strict absolute **potential** cohomology in ordinary
degree ten and principal weight 25 vanishes. Use the filtration
by $w$, necessarily odd since $10k-5w=25$. On its first differential
$Q_0$ further filter by the number $b$ of scalar slots $\beta'$
in the coordinates $\beta'=\beta+X^a\gamma_a$. The only term
changing this count on a potential is $\gamma\mapsto\partial\beta'$,
increasing it. The diagonal terms act by the vector differential
and Lie derivatives on marked inputs.

Polarize the $w$ potentials of their specified types and distinguish
any one of them. Symmetries of equal-type slots can be restored
by averaging after this calculation. For the distinguished momentum
$p$, filter by ordinary degree minus its polynomial order. The
preserving term is multiplication by $-X_0^i p_i$ from transport of
that slot. Each of the other terms raises the filtration. This
is the [marked momentum argument](../../collaboration/current_complex/README.md#nonzero-absolute-arity-fifteen-projection)
on a free scalar or one-form slot. The polynomial Koszul cohomology
retains the product of the five translations, the undifferentiated
distinguished potential and no more translation letters.

The remaining vector count is $5-w-b$, necessarily nonnegative.
The vectors and the $w-1$ undistinguished potentials supply at most
$4-b$ momentum covectors. Evaluate on pure constrained vector jets
and arbitrary pure potential jets, which span by the polynomial
divisibility argument in the linked proof. Scale a common
annihilated line by $t$, fixing a complementary space. The momenta
are fixed. Vector polarizations contribute no poles, while the
potential polarizations together give pole order at most $w-b$.
The product of translations has character $\det^{+1}$, so the
remaining coefficient must have pole order
$$
 k+1=\frac{w+7}{2}>w-b,\qquad w+b\le5.
$$
It vanishes. This proves the asserted absolute vanishing, since
the filtrations in fixed ordinary degree and character are finite.

Now apply [translation descent](../../collaboration/current_complex/README.md#translation-descent-for-the-field-strength-cochain)
to the two-loop graph on the branch with zero one-loop defect.
At $g=1$ the graph is a finite sum in strict field strengths.
The two invariant summands have absolute degrees ten and fifteen
and principal weights 25 and 15 respectively. Pull both back along
$F=\partial\gamma$ to potentials. The first is exact by the preceding
argument. For the second choose a closed representative $A$ on
field strengths. The product vanishing supplies a field-strength
cochain $C$ with $Q C=-\kappa A$. The closed potential cochain
$C+\beta(0)A$ thus has zero-momentum scalar insertion exactly $A$.
This insertion commutes in the graded sense with the five
translation insertions, including their potential corrections.
Therefore the integrated partner of degree twelve has bracket
with the linear density equal up to sign to the graph **class**.

To restore the coupling, weight each odd-count term of count $w$
in the graph, $A$ and the comparison primitives by $g^{(w+1)/2}$.
The graph with $m$ cubic potential vertices has $w=2m-1$,
so these are exactly its original powers. Weight $C_w$ by $g^{w/2}$
and the term $\beta(0) A_w$ by $g^{(w+1)/2}$. The differential
preserves count or adds two with a single $g$, so these replacements
preserve every identity. The five insertions preserve count. No
negative coupling power occurs. The [density homotopy](volume.md#strict-restriction-and-the-inserted-slot)
lifts the partner and the comparison of classes to the full
completed flat complex. In the comparison of odd-count degree-ten
classes only positive potential counts are needed.

With the mixed bracket oriented to reproduce the graph, multiplying
one of the two new terms by $-1$ subtracts it. The cross coefficient
of the quadratic bracket is one since both actions are even.
Thus the full degree-ten sector can be removed in this enlarged
formal problem, including the measured coefficient
$-63g/(256\pi^{10})$. The partner self-bracket has degree 22.
Single-insertion one-loop sewings from degrees zero and twelve
would have degrees four and sixteen by the [degree count](README.md#sewing-check).
No cancellation of all other degrees is inferred here. See the
[residual rotation and vacuum test](physical.md) for the different
question of physical admissibility.
