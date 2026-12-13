# Linear density insertions and the central product test

The [even-weight reduction](README.md) leaves one test when a linear
density term is permitted. The following criterion moves that test
to a product in **ordinary absolute cohomology at unit coupling**.
All cochains below have polynomial jets at a fixed arity, and
$SL_5$ invariance. We keep the same flat full-wedge theory.

Use $E=E(5|10)$ in the formal field-strength convention of
[translation descent](../../collaboration/current_complex/README.md#translation-descent-for-the-field-strength-cochain).
Its cochains use an odd divergence-free vector $X$ and an even closed
two-form $F=\partial\gamma$. Both have ordinary degree one. Write
$Q_g$ for the entire differential with coupling $g$, and $Q_1$ for
its value at one. The weight called principal assigns $2j-2$ to an
order-$j$ vector jet and $2j-1$ to an order-$j$ two-form jet.
Subscripts on cohomology in the next display specify this weight.
Put
$$
 \kappa=\frac12 X^a(0)X^b(0) F_{ab}(0).
$$
This is the degree-three central cocycle, of principal weight $-5$.

For a representative $A$ in degree fifteen and weight fifteen,
take the part $A_1$ with exactly one two-form. Insert all five
ordered constant coordinate vector fields, use $F=\partial\gamma$
and pass to the integrated density. Denote evaluation on the
[three-plus-six cycle](../../collaboration/current_complex/README.md#nonzero-integrated-order-g-obstruction-on-the-three-plus-six-cycle)
by $\lambda(A)$. The insertion order may fix one common overall
sign. The criterion concerns its nonvanishing.

**Criterion.** The possible mixed bracket with a linear density,
at coupling order one and on the detector, is nonzero for some pair
of allowed local cocycles if and only if $\lambda$ is nonzero on
the kernel of
$$
 \kappa\,\cdot\colon
 H^{15}_{\rm GF}(E)_{15}\longrightarrow H^{18}_{\rm GF}(E)_{10}.
$$
Here the left side of the criterion permits an arbitrary coefficient
of the linear density, including a nonzero constant term in $g$.
The criterion does not establish whether this kernel contains a
detected class. In particular nonvanishing of the detector in the
domain does not suffice.

## Strict restriction and the inserted slot

With $\rho=1-\nu$, the volume functional up to constants is
$\int\rho$. Its BV bracket differentiates with respect to the
undifferentiated scalar $\beta$ at zero momentum, up to sign.
It acts identically in $\beta'=\beta+X^a\gamma_a$. Denote the odd
derivation by $b$, so $b\beta(0)=1$, and it kills all derivatives
of $\beta$ and every other letter. It commutes in the graded sense
with $Q_g$ and commutes with all total derivatives. This follows
directly in the original potential coordinates, where $\beta$ occurs
in $Q_g$ only through derivatives. The derivation commutes with
strict restriction to $\rho=1,\ \operatorname{div}X=0$.

In the strict complex use ordinary degree $D$, potential count $w$,
and $5k$ excess lower over upper indices. The conserved principal
weight is $10k-5w$, assigning also $-5$ to undifferentiated $\beta$.
Take the entire degree-twelve, weight-twenty cochain for the partner,
including all its even $w$ terms. In particular a vector-only source
in the equation for $w=2$ is permitted. Restriction computes its
cohomology. Indeed in every fixed arity the positive-weight kernel
has the [density homotopy](../density.md#the-kernel-of-restriction).
For $w=0$ the [weight-zero argument](../../../../notes/reviews/2026-12-13-even-current.md#the-kernel-of-strict-restriction-at-weight-zero)
gives the same linear acyclicity at arities at least two. Here degree
twelve and its adjacent degrees require at least six fields. To lift
a strict cocycle, extend its symbols and remove its closed error in
the kernel starting at lowest arity. The nonlinear terms increase
arity. Each ensuing primitive can be taken invariant with the same
character and at the given coupling power at that step. Completion
in arity permits all these corrections. This proves existence of the
required full lift as well as independence of the strict class.

## Passage between integrated and absolute cochains

For clarity, $X$ without a differentiated jet index in the next
identities denotes its value at the origin. Define odd insertions
$h_i$ by $h_i X^a=-\delta_i^a,\ h_i\beta=\gamma_i,\ h_i\gamma=0$,
commuting with total derivatives $D_j$. Thus $h_i\beta'=0$. The
relations are
$$
 [Q_g,h_i]=D_i,\qquad [h_i,h_j]=[h_i,b]=0 .
$$
The brackets of odd operators denote anticommutators. In particular
$Q_g\gamma_a=\partial_a\beta+X^j F_{aj}$ and
$Q_g\beta=\kappa$ give the first identity on both potential
generators. The $g$ term in $Q_g X$ depends only on $F$.

Resolve the quotient by the five total derivatives with the
homological Koszul complex. Its generator in direction $i$ carries
the same torus weight as $D_i$ and contributes $-1$ to total degree.
In polarized arity, an unrestricted potential slot makes the
coefficient module free over the total momentum polynomial ring
by a linear change of independent variables. With vector slots
alone, the first $n-1$ slots tensor to the module $M$ of the
weight-zero argument. The last vector module has the two-term free
resolution by its momentum. Tensoring with $M$ and using total
momentum as the last independent variable gives a resolution by
modules free over total momentum. Setting total momentum to zero
leaves an injective first map by the same embedding of $M$ in a
free module. This proves absence of positive Koszul homology here.
Taking polarization symmetry and invariants preserves the result.

Let $\iota_i$ contract the corresponding Koszul generator and set
$H=\sum_i h_i\iota_i$ with the graded tensor convention. Since
$[Q_g,H]=\sum_i D_i\iota_i$ and the second commutator vanishes,
conjugation by $\exp H$ removes the Koszul differential. The
quotient map in exterior degree zero is the other quasi-isomorphism
just proved. Thus the inverse map from an absolute cocycle with
all five generators to an integrated one is exterior-degree-zero
evaluation after $\exp(-H)$, precisely the five insertions up to
sign. All maps commute with $b$. The finite exterior range and
fixed ordinary grading ensure bounded filtrations here.

The inner linear $\mathfrak{sl}_5$ acts trivially on absolute
cohomology by Cartan insertion. In the potential model one can
also see this from the equivariant central model below, where linear
fields have zero contraction with $\kappa$. Invariants therefore
retain only exterior degrees zero and five. The top input before
insertion has absolute degree seventeen and principal weight ten,
since the five generators together contribute one inverse
determinant and the original integrated sector has principal
weight twenty for the partner with $w=2,k=3$.
More explicitly $10k-5w$ equals $20$ for the integrated partner,
$10$ for its absolute top summand, and increases by five under $b$.

For the exterior-zero summand, $b$ followed by retaining $w=1$
lands in absolute degree ten with $k=3$ for the uncoupled
differential. That group vanishes by the
[marked momentum argument](../../collaboration/current_complex/README.md#nonzero-absolute-arity-fifteen-projection).
In each diagonal the free marked momentum removes all but the
five translation letters and the undifferentiated mark. What
remains has character $\det^{-4}$ and at most four vector
momenta with one test covector. Rescaling an annihilated line
allows at most a simple pole, so this weight is absent.
Consequently only the top summand contributes. On one-$F$
field-strength cochains the $h_i$ are precisely negative constant
vector insertions. A change of $A$ by a boundary changes $A_1$
by an uncoupled boundary, since the coupled differential only
increases the number of $F$ inputs by two. This proves that
$\lambda$ is well defined.

## Central model and both directions

Inside the absolute potential algebra take the subalgebra generated
by all $X,F$ jets and the one odd scalar $\beta(0)$ of degree two.
The inclusion is a quasi-isomorphism. Filter by field arity. On
the linear page $\gamma_a\mapsto\partial_a\beta$ pairs the
completely symmetric derivative part of each potential jet with
the next scalar jet. Its kernel on coefficients is generated by
the exterior derivatives with their closedness relations, by
Koszul exactness in one momentum. The only scalar left is
$\beta(0)$. The higher terms preserve the indicated subalgebra
and strictly increase arity. At fixed ordinary degree this
filtration on the strict absolute complex is finite. The inclusion
also commutes with $b$. Thus every relevant top class has a
representative
$$
 C+\beta A,\qquad Q_g A=0,\qquad Q_g C=-\kappa A
$$
in which $A,C$ are field-strength cochains of degrees fifteen and
seventeen, of weights fifteen and ten. The insertion gives exactly
$A$. The displayed equations follow from the odd Leibniz rule
and $Q_g\beta=\kappa$. In particular we use a lift of the
cohomology class, without requiring constant-vector insertion to
preserve the smaller central subalgebra.

At fixed degree all sums over potential counts are finite.
Decompose formal power series into components of fixed
$g$ exponent minus half the potential count, including the central
slot in that count. The equations preserve this difference since
the coupled term raises the count by two. A volume coefficient
and a partner can give a nonzero order-one pairing only if the
partner has a detected one-$F$ insertion at power zero or one.
Keep its component for that difference. Substitution $g=1$ is
then a finite operation, with at most one coupling power at each
potential count. The equations give an element in the kernel
in the criterion with nonzero $\lambda$.

Conversely, take $Q_1 A=0$ and $Q_1 C=-\kappa A$ at unit coupling.
The grading forces $A$ to have odd $w$ and $C$ even $w$.
Write $A_w,C_w$ for their homogeneous terms. Then
$$
 \sum_{w\ {\rm even}} g^{w/2} C_w
 +\beta\sum_{w\ {\rm odd}}g^{(w+1)/2} A_w
$$
is closed for the full $Q_g$ by the same count. It uses no
negative powers. Append the five Koszul generators, undo the
conjugation, integrate, and lift through the strict kernel as above.
This gives an allowed degree-twelve local partner. Its bracket
with the constant-coupling volume has order-one pairing
$\pm\lambda(A)$, since at power one only $A_1$ remains after
insertion. This proves the converse in the full completed theory.

## Square identity and the first relative target

Put $\Theta=X^1(0)\cdots X^5(0)$ and
$v^i=\epsilon^{ijklm} F_{jk}F_{lm}/8$.
The coupled term in $Q_g X^i$ is $g v^i$. The uncoupled
differential on $\Theta$ vanishes by tracelessness of the first
jet. The signed coefficients obtained by omitting each factor are
the four-index Pfaffians, giving
$$
 Q_g\Theta=g\kappa^2/2,\qquad F_{ij}v^j=0 .
$$
In particular the product map at unit coupling descends to
$H^{15}_{15}/(\kappa H^{12}_{20})$. Also $\lambda$ kills this
denominator since every such product is exact after adjoining
$\beta$. Square-zero on cohomology alone does not determine the
kernel on that quotient.

Here is a further calculation in the complex relative to linear
$\mathfrak{sl}_5$. It concerns the initial weight-two equation
only. In the field-strength algebra at degree $q$ with $w$ forms
and exponent $k$, the total Taylor order of the vectors and forms
is $5k+q-3w$. Constant vectors are exterior and linear vectors
are omitted. For the target $(q,w,k)=(18,2,2)$ there are
sixteen vectors and only 22 Taylor orders. Hence the sole
relative profile is $\Theta$, eleven quadratic vectors and two
constant forms. In degree seventeen at this weight the two
possible profiles have ten positive vectors and one surplus
Taylor order. That order goes either on a vector or on a form.
A pure-vector coupled source in degree seventeen with $k=1$
has insufficient Taylor order in the relative complex.

The target dimension is 4,023 with 637 in the four-form summand
of the symmetric two-form square and 3,386 in its complement.
The two preceding profile dimensions are 21,022 and 8,533.
For the character calculation, reverse all torus signs.
The quadratic vector character is
$\operatorname{Sym}^2 V\otimes V^\vee-V$ for the standard $V$.
The first form jet is $V\otimes\Lambda^2 V-\Lambda^3 V$.
The cubic vector uses the analogous trace subtraction in degree
three. The five translations shift the determinant target to
$(3,3,3,3,3)$ with these signs. Newton's identities compute the
exterior powers of the quadratic vector character, followed by
Weyl alternation.

All 637 four-form directions are uncoupled boundaries on this
profile. Indeed replace the two forms by $v$, using the chosen
volume. After canceling opposite determinants every invariant
contraction must pair the upper index of $v$ with a lower index
of a quadratic vector jet. To see this first factor off $\Theta$.
The other eleven quadratic vectors and $v$ have twelve upper and
twenty-two lower indices. Paired volumes reduce to Kronecker
contractions, leaving only lower-index determinants. Thus each
monomial has a factor $X^i_{ab}v^b$, where $X^i_{ab}$ denotes
the second derivative. In the corresponding invariant tensor
replace this factor by $\partial_a v^i$ with the graded sign
dictated by its position. The uncoupled differential on $v$ is
minus Lie derivative, so its derivative gives exactly $X^i_{ab}v^b$
besides transport and linear action. Transport vanishes against
$\Theta$, and linear actions sum to zero by the invariant
contractions. The other quadratic vector jets have only transport
and linear terms. This constructs the required primitive.
No conclusion about the complementary directions, higher form
counts or nonrelative sectors follows from this profile alone.

[Integer character and exterior checks](volume.py) · [Receipt](volume.json)

~~~sh
python -B volume.py | cmp - volume.json
~~~
