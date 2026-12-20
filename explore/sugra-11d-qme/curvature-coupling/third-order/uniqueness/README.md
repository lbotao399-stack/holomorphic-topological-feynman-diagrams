# Cohomology at principal weight fifteen

Let $E=E(5|10)$ in the [field-strength convention](../../second-order/README.md).
The subscript below is principal weight. Include translations and
take continuous polynomial jet cochains with unit cubic coupling.
For the trace-zero linear vector fields $\mathfrak h=\mathfrak{sl}_5$,
the relative cohomology is finite in total dimension and
$$
 \boxed{\displaystyle
 \sum_d(-1)^d\dim H^d(E,\mathfrak h)_{15}=-1.}
$$
The [complete calculation](ambiguity.md) sharpens the support $13\le d\le18$ to **degree fifteen alone**. In particular there is an odd
relative class independently of the graph. In the ordinary cochain
grading the [degree-twelve calculation](relative12/README.md) gives
$$
 H^{12}(E)_{15}=0,\qquad
 H^{15}(E,\mathfrak h)_{15}\cong H^{15}(E)_{15}.
$$
The initial upper bound below is 36,774. The [positive-jet
reduction](orbit.md) and [bracket calculation](brackets/) now
give dimension **one** for both degree-fifteen groups. This proves
the [calibrated two-loop cancellation](../comparison.md).

For $t$ recording ordinary degree, the resulting absolute dimension series is
$$
 t^{15}(1+t^3)(1+t^5)(1+t^7)(1+t^9).
$$
In the [strict integrated Ward complex](../constant-forms/tower/translation.md), for arities at least eight and principal weight twenty-five the series is therefore
$$
 t^{10}(1+t^3)(1+t^5)(1+t^7)(1+t^9).
$$
In particular, the nine-input primitive is unique modulo strict boundaries. The [fourth-order equation](../../fourth-order/) uses a different weight, with [separate bounds](weight25/).

## The puncture with translations

Use the [localization over ten coordinates](../../second-order/README.md#1-puncture-the-ten-dimensional-space-of-constant-two-forms)
on the complement of the origin in $f=F_0$. That construction keeps
translations. Its Koszul, linear and moving-frame comparisons give
the rank-two orbit with planar Hamiltonians including constants
as vector fields, or linear functions as Hamiltonians. The calculation
is weight-independent up to the very last test. In fact an order-$j$
planar vector contributes principal weight $5(j-1)/2$ after compensating
the scale of $f$. The de Rham factor has weight zero. Here we require
$\sum(j-1)=6$.

Take the planar linear $\mathfrak{sl}_2$ cohomology first. The
next differential acts on relative invariants tensored with
the scalar linear cohomology. Filter the relative part by number
$n$ of planar translations. The only other inputs are fields
of order $j\ge2$. Bracketing two such fields preserves $n$ in
the cochain differential, and bracketing a translation with
another field can only increase $n$, or produce a discarded
linear slot. Thus the first test is the positive Hamiltonian
chain complex at weight $6+n$, with the multiplicity of the
$n$th exterior power of the planar doublet.

At $n=0$ the two relative dimensions in degrees two and three
are one each, with an isomorphism between them by the
[quintic pairing](../../even-weights/cone.md#vanishing-over-the-punctured-cone-at-weight-fifteen).
For $n=1,2$ the positive chain dimensions and **outgoing**
chain ranks, omitting the translations from the degree, are

| $n$ | Quantity | 2 | 3 | 4 | 5 |
|---:|---|---:|---:|---:|---:|
| 1 | Dimension | 1 | 4 | 4 | 1 |
| 1 | Rank | 0 | 1 | 3 | 1 |
| 2 | Dimension | 0 | 4 | 5 | 1 |
| 2 | Rank | 0 | 0 | 4 | 1 |

All other multiplicities are zero. [The integer elimination](planar.py)
enumerates exterior words in $p^a q^b$ of cost $a+b-2>0$
and torus weight $a-b$. Replace a pair in positions $i<j$
by its bracket $(ad-bc)p^{a+c-1}q^{b+d-1}$ at the front,
with sign $(-1)^{i+j}$, then sort by exponent pairs with the
sorting sign. Repetitions vanish. Compute both dimension and
rank at weights $1,3$ for $n=1$, and $0,2$ for $n=2$.
Subtract the second from the first in each case. This obtains
the required ranks because the image of the boundary is itself
an $\mathfrak{sl}_2$ module. All row eliminations are integer
cross-multiplications with common factors removed. The adjacent
ranks exhaust the dimensions. The full punctured Čech complex
is therefore acyclic in weight fifteen.

## Comparing absolute and relative complexes at the origin

Let $A$ be the ordinary jet complex. Denote by $T$ the same complex
with polynomial coefficients in $f$ replaced by all-negative
Laurent monomials, the ninth sheaf cohomology on the puncture.
As [in the lower weight calculation](../../weight-ten/README.md#the-three-translation-rows),
multiplication and differentiation in these coordinates are passed
to this row. Write $A_{\rm rel}$ and $T_{\rm rel}$ for the invariant
subcomplexes with no linear vector slots. We have, **at weight
fifteen**, both comparisons
$$
 H^{d-10}(T)\cong H^d(A),\qquad
 H^{d-10}(T_{\rm rel})\cong H^d(A_{\rm rel}).
$$
For the first, take Čech cohomology first. Only rows zero and
nine occur and their $d_{10}$ must be an isomorphism by the
punctured vanishing.

Here are details for the relative assertion. Localization at
one entry of $f$ does not preserve the compact linear group.
We use a compact-group model of the **whole** puncture, before
taking invariants. All arguments are over $\mathbb C$.

1. Replace polynomial localizations by smooth Dolbeault forms
   on $\mathbb C^{10}-0$ with the jet variables other than $f$.
   Extend $Q$ by holomorphic differentiation in $f$, acting
   trivially on $d\bar f$. The total differential is $Q+\bar\partial$
   with the tensor product signs. Work in circle character 15 for
   the principal scaling, with $f$ of weight $-1$, and grade
   first by auxiliary degree, ordinary degree plus principal weight.
   Both holomorphic and antiholomorphic smooth coefficient functions
   cost zero in auxiliary degree. The form degree is added to it.
   The other jet costs are $2j-1$ on $X_j$, $2j$ on $F_j$.
   Only $X_0$ has negative cost, with at most five such letters.
   At fixed weight subtract 15 to recover the ordinary total degree.
   Each filtration by form degree or its complementary degree is
   bounded in every total degree.

2. The comparison with algebraic Čech cohomology is an isomorphism
   in each coefficient character. Indeed the analytic coordinate
   opens and their intersections are products of copies of
   $\mathbb C$ and $\mathbb C^*$, hence Stein. On their Laurent
   expansions separate by the set of negative exponents. This
   finite splitting is valid by normal convergence on compact
   polyannuli. The subseries with a fixed negative set extends
   over the zero coordinates not in that set. Adjoining or deleting
   a fixed nonnegative coordinate contracts the intermediate
   Čech summands. The remaining nonnegative and all-negative
   monomials at a fixed circle weight form finite lists exactly
   as in the algebraic complex. Circle averaging preserves
   holomorphicity and commutes with the Čech and Dolbeault
   homotopies by averaging primitives. Equivalently use the
   Čech–Dolbeault double resolution on the same opens and average
   primitives at each exact row or column. This gives the comparison
   for the total differential as well, by filtering first by the
   complementary degree. Hence the smooth total complex in this
   character is acyclic.

3. Use the compact real form $SU(5)$. For a real Lie algebra element
   $a$ its contraction $I_a$ is insertion of its linear vector jet
   plus contraction with the antiholomorphic part of its induced
   vector field on the coefficient space. The holomorphic part of
   the infinitesimal action, including the jet action, comes from
   the ordinary Chevalley–Eilenberg Cartan identity with $Q$.
   The antiholomorphic part comes from $\bar\partial$. Both
   mixed commutators vanish since the coefficients of the
   antiholomorphic vector are antiholomorphic and insertion is
   constant. Thus
   $[Q+\bar\partial,I_a]=L_a$ for the full compact action,
   and the contractions anticommute. In a real basis take dual
   commuting variables $u_i$ of degree two and weight zero.
   Pass to simultaneous compact invariants with the differential
   $Q+\bar\partial-\sum_i u_i I_{a_i}$. Its square vanishes
   because $\sum_i u_i L_{a_i}$ on the polynomial variables
   is zero by antisymmetry of the bracket. Filtering by $u$ degree
   first gives zero cohomology. Indeed the smooth complex was
   acyclic, and an invariant boundary has an invariant primitive
   by compact averaging. The polynomial degree is bounded in each
   total degree by the lower bound on auxiliary jet degree.

4. On this same invariant complex filter by total degree minus
   Dolbeault degree. The leading operator is $\bar\partial$.
   Its two rows are the compact invariants on $A[u]$ and $T[u]$.
   To see surjectivity on invariant classes directly, row zero
   already has its polynomial representatives. In row nine and
   character corresponding to Laurent degree $-10-c$, use the
   representatives
   $$
     \frac{\bar f^\alpha\,\iota_{\bar E}
             (d\bar f_1\cdots d\bar f_{10})}
          {\|f\|^{2(10+c)}},
     \qquad |\alpha|=c,\quad
     \bar E=\sum_i\bar f_i\partial_{\bar f_i}.
   $$
   Here the ten entries are in an orthonormal coordinate basis.
   These forms are closed by the antiholomorphic Euler identity.
   They span a compact-stable space. Pair them with degree-$c$
   holomorphic monomials times $df_1\cdots df_{10}$ on the unit
   sphere. Distinct exponents give zero by individual circle
   rotations, while equal exponents give a nonzero constant times
   the integral of $|f^\alpha|^2$. Exact forms pair to zero by
   Stokes. Thus these representatives give the full dual row.
   Invariant exactness again follows by averaging primitives.

5. The next operator on each row is $Q-\sum_i u_i\iota_{a_i}$
   with linear-jet insertion alone. The antiholomorphic contraction
   raises the complementary filtration by two. Each of the two row
   complexes computes its corresponding relative cohomology.
   Indeed filter by ordinary degree in the horizontal letters,
   counting also the signed coefficient degree and excluding linear
   jets and $u$. The degree-preserving part is the linear Lie
   algebra differential with coefficient action, minus
   $\sum_i u_i\partial_{X_1^i}$ in the chosen basis. In this part
   filter further by polynomial count plus linear jet count. The
   leading linear Koszul differential pairs all $X_1^i$ with $u_i$,
   leaving only their joint constants. Invariants commute with this
   computation by compact averaging. This proves the comparison by
   inclusion of the invariant horizontal complexes. They are
   subcomplexes by Cartan's identity. The filtrations are bounded
   in each row in each total degree since the remaining jet costs
   bound the positive letters and $u$, and the character fixes the
   signed coefficient degree.

The acyclic invariant Cartan complex therefore has only the two
relative rows after these differentials. Its $d_{10}$ gives the
second displayed isomorphism. This verifies the relative comparison
without taking invariants of localizations with poles on individual
coordinate hyperplanes.

## The three translation rows on Laurent coefficients

Let $s$ count translations $X_0$ and $r$ be the ordinary degree
on $T_{\rm rel}$, before adding the shift by ten. Filter by
$r+s$. Exactly as in the
[weight-ten Koszul calculation](../../weight-ten/README.md#the-three-translation-rows),
the first differential is $v^i\partial_{X_0^i}$ for
$v=*(f\wedge f)/2$, and the next is the positive jet differential
including one $f$ acting by dual multiplication. Let $R_b$
be the degree-$b$ polynomials on the cone of decomposable
two-forms and $M_b$ the shape $(b+1,b)$ module described in
that calculation. The following table is after the Koszul step.
Here $c$ specifies Laurent degree $-10-c$, and $m$ counts
positive jets $X_{j\ge2}, F_{j\ge1}$.

| $s$ | Coefficient | $c$ | Positive principal weight | $r$ |
|---:|---|---:|---:|---:|
| 3 | $R_b^\vee$ | $1+b$ | $10-b$ | $m-8-b$ |
| 4 | $M_b^\vee$ | $1+b$ | $12-b$ | $m-7-b$ |
| 5 | $R_b^\vee$ | $b$ | $15-b$ | $m-5-b$ |

Indeed the weight of the Laurent part plus translations is
$10+c-2s$. The ordinary degree is $r=m-10-c+s$. Pairing
complementary translations against their top product and taking
the Laurent residue makes the initial Koszul differential the
transpose, up to sign, of the polynomial one. This explains the
reversed order of the three groups. In particular, row three is
the [acyclic support row](../../even-weights/support/README.md)
in shifted degree, since it comes from the dual of $\kappa R$
and the $f$-linear differential acts by the same transpose.
The factor $\kappa$ itself is closed. The compatibility uses
only invariant multiplicities because the translation volume is
trivial on $SL_5$.

For rows four and five the cochain counts after the Koszul step
are as follows. This is a finite calculation since $b$ and $m$
are bounded by the positive weight budget.

| $r$ | $s=4$ | $s=5$ |
|---:|---:|---:|
| $-9$ | 4 | 0 |
| $-8$ | 39 | 2 |
| $-7$ | 154 | 47 |
| $-6$ | 442 | 253 |
| $-5$ | 1,109 | 893 |
| $-4$ | 2,383 | 2,737 |
| $-3$ | 4,228 | 7,398 |
| $-2$ | 6,127 | 16,726 |
| $-1$ | 7,238 | 31,679 |
| 0 | 6,887 | 51,254 |
| 1 | 5,059 | 70,619 |
| 2 | 2,693 | 81,276 |
| 3 | 977 | 77,002 |
| 4 | 219 | 59,479 |
| 5 | 21 | 36,774 |
| 6 | 0 | 17,619 |
| 7 | 0 | 6,265 |
| 8 | 0 | 1,550 |
| 9 | 0 | 240 |
| 10 | 0 | 20 |
| Total | 37,580 | 461,833 |
| Euler sum | 0 | $-1$ |

Every differential increases ordinary degree by one.
The Laurent shift ten is even. This proves the asserted
relative Euler characteristic and the preliminary upper degree
bound twenty. The [top rank tests](top.md) remove all twenty
entries of row five at $r=10$ and all 21 entries of row four
at $r=5$. The [two incoming minors](penultimate.md) then exhaust
the kernels of dimensions 198 and 220 at the previous degrees.
Thus the upper bound drops to eighteen. Row four contributes
nothing in degrees fourteen and above after the shift.

### How to verify the character table

Use the [jet characters](../../even-weights/support/README.md#exhausting-the-cochains)
with $V$ the standard representation after reversing torus signs.
A positive principal cost $i$ selects $X_{(i+2)/2}$ if even and
$F_{(i+1)/2}$ if odd. Take the exterior and symmetric powers for
those two cases respectively. Write $a=1,0$ for rows four and
five, and $l=12,15$ respectively for their budgets. With
$H_i=\operatorname{Sym}^i V$, use the dual of
$H_{b+a}H_b-H_{b+a+1}H_{b-1}$ for the coefficient character,
taking $H_{-1}=0$. If $x$ of the $m$ positive jets are vectors,
subtract the determinant exponent
$$
 h=\frac{l+5(m-x-b)-2a}{10}
$$
from each coordinate of the torus exponent. Indeed a vector of
cost $i$ has total index sum $i/2$ and a form $(i+5)/2$.

Multiply by the Weyl factor $\prod_{i\ne j}(1-z_i/z_j)$.
The negative exponents have magnitude at most
$4+x+b+a+h$ since the dual coefficient shape has $b+a$
columns. Using $m+x+b\le l$ gives bounds 12 and 13
respectively. As the exponents sum to zero, averaging over all
$g$th roots, for $g=13,17$ respectively, therefore extracts the
constant term exactly. Repeated roots contribute zero.
Permuting distinct roots cancels the Weyl factorial $5!$.
Common rotation of the five roots leaves the expression fixed,
and a unique rotation has product one since $5$ is invertible
modulo $g$. Thus sum over unordered distinct subsets of product
one and divide by $g^4$.

[The replay](bounds.py) multiplies in the cyclic group ring,
encoding nonnegative coefficients as successive base-$2^D$
digits. The modulus $2^{gD}-1$ wraps exponents. Signed
differences of characters are taken only when their result
has nonnegative coefficients, so taking the difference modulo
this integer gives the desired encoding. For the signed Weyl
factor add a common constant to its coefficients to make the
minimum zero. This changes no value at a primitive root.
The adjusted sum of coefficients is at most $(1+g)2^{20}$.
The digit bound also includes the number of evaluations and
the full dimension of every tensor profile, computed by
binomial coefficients. Intermediate factors are bounded by
their dimensions at the identity. For the exterior powers the
smallest vector dimension is 70 and the maximum occupation
is seven, so all lower powers fit the same bound. For the
two-row coefficient use the separate bound on both products
of symmetric powers. The code checks equality of all nonzero
residue digits after summing, subtracts one such digit from
the residue-zero digit and checks divisibility by $g^4$.
The [receipt](bounds.json) gives each nonempty profile as
$[r,b,\text{list of positive costs},\text{multiplicity}]$.

## Relative classes as integrated symbols

A separate argument sharpens the **lower** degree bound. Work
in $A_{\rm rel}$ on polynomial jets, without Laurent coefficients.
Filter by the number $n$ of letters other than translations.
They are $X_{j\ge2}$ and $F_{j\ge0}$. The term preserving $n$
is transport by a translation on each letter. All other terms
of the relative differential increase $n$ by one, or by two
when replacing a translation by two forms. On polarized letters
the first differential is the cochain Koszul differential of
the total momentum, wedging with the sum of the momenta in the
five translation slots, up to a common sign. We show it has
cohomology only at five translations, and then only for
$n\ge6$.

### A momentum vanishing lemma

For one momentum let $P=\mathbb C[p_1,\ldots,p_5]$, and put
$I=(p_1,\ldots,p_5)$. The following are the polarized symbol
modules, using the canonical dot and exterior operations on
the corresponding primal or dual arrays.

* A divergence-free vector letter has module
  $U=P^5/pP$, truncated to homogeneous orders $\ge2$.
  Indeed a symbol vanishes on all polarizations annihilated
  by $p$ precisely when its coefficient is a multiple of $p$.
  The polynomial assertion follows by coprimality of distinct
  coordinates.
* A closed two-form letter has module
  $C=\ker(P^5\xrightarrow{p\cdot}P)$. Write the test two-form
  as $p\wedge\alpha$. The coefficient of $\alpha$ must annihilate
  $p$, and every such polynomial is obtained by contracting $p$
  with a skew symbol by the polynomial Koszul resolution.
  This gives the full symbol space because closed homogeneous
  forms are exterior derivatives of homogeneous one-forms.
  The momentum used in $p\wedge\alpha$ adds one order, so
  even $F_0$ has one momentum in this model.

For a tensor product in **independent** momenta of $n$ letters,
$w$ of them closed forms, the total-momentum Koszul cohomology
vanishes in exterior degrees
$$
 s<\min(5,n+w).
$$
Here is an elementary proof. A free factor in any one momentum
gives vanishing below five, by changing that momentum to the
total momentum. A finite-length factor supported at zero keeps
any lower vanishing bound for the other factors by its filtration
with constant quotients. The exact sequences
$$
 0\to I\to P\to\mathbb C\to0,\qquad
 0\to C\to P^5\to I\to0
$$
thus improve a lower bound by one and two, respectively, capped
at five, by the long exact sequence. The full vector $U$ has
the same property with improvement by four. Indeed wedge by $p$
embeds it into the free exterior square, followed by the remaining
free exterior powers through the fifth and ending in $\mathbb C$,
by the same Koszul resolution. Its truncation to order $\ge2$
has a finite-length quotient in $U$, so improves the bound by
at least one. Starting with no factors proves the formula.
All these vanishing statements pass to the required homogeneous
pieces, slot symmetries and linear invariants by exactness.
The differential raises the momentum degree and translation
degree together and preserves principal weight.

### The few small arities

At principal weight fifteen there are an odd number $w$ of
forms. In a tensor written on the actual fields the excess of
lower over upper indices is $5k$ with
$$
 k=(3+w)/2.
$$
Indeed each vector of order $j$ contributes $j-1$ and each form
$j+2$. Thus an invariant evaluation has character $\det^{-k}$
on transforming the test inputs. If $n\le3$, scale a
$(5-n)$-dimensional subspace annihilated by all the momenta by
$t$ while fixing a complement. The momenta are unchanged, the
vector polarizations including translations have no poles,
and the $w$ one-form polarizations supply pole order at most $w$.
But $(5-n)k>w$, forcing zero. For $n=4$ the same argument
excludes $w=1$. At $w=3$ the momentum lemma already eliminates
all exterior degrees below five. In degree five factor off the
translation volume, of character $\det^{+1}$. Now the required
pole is $k+1=4>3$, so this case also vanishes. For $n\ge5$
the lemma eliminates every exterior degree below five.

In degree five one must take the quotient by total momentum.
At $n=5$ this quotient injects into the one with unrestricted
vector orders and free one-form coefficients. To remove a
vector truncation use the finite-length quotient in $U$.
The other four slots include a form and have bound at least
five, hence the fourth Koszul group with the finite-length
quotient is zero. This proves injectivity in degree five.
After all such replacements, pass from each $C$ to $P^5$.
Its quotient $I$ adds one to the bound for the four remaining
slots, so the fourth group is again zero.

This larger quotient is detected on ordinary conserving waves.
Eliminate the momentum of a free one-form slot, which exists
since $w$ is odd. The remaining momenta are independent, with
the vector constraints separately detected by transverse
polarizations. The five momenta span at most four directions.
After taking out the translation volume, the required pole
$k+1=(5+w)/2$ leaves only $w=5$. Here all polarizations are
one-forms. The linear invariant theorem on covectors expresses
the symbol by five determinants. Equivalently, take the first
four momenta independent and extend them by one fixed covector
to a basis. Scaling their common annihilator forces the
coefficient to use the complementary component of **every**
polarization. The general linear group is transitive on
ordered independent quadruples and the character is fixed.
Thus the only possible expression up to scalar is
$$
 \prod_{a=1}^5 \det(p_1,p_2,p_3,p_4,\alpha_a).
$$
Interchanging momenta, including the fifth by conservation,
changes the sign of the common fourfold wedge. The expression
is alternating on five slots, whereas the two-form letters
commute. This proves the required final zero.

Consequently the relative calculation has a single surviving
translation row, at $s=5$, given by symbols modulo total
momentum with the indicated lower jet orders and the induced
bracket differential. No differential changing $s$ can remain.
The filtration is bounded at fixed ordinary degree, and
$d=n+5\ge11$ on this row. The [six-wave calculation](six.md)
eliminates $n=6$ as well. At $n=7$ the
[degree-twelve matrices](relative12/README.md#two-adjacent-differentials)
give incoming and outgoing ranks 181 and 12,813 in a space of
dimension 12,994. The last 235 outgoing directions use the
[naturality of the Euler derivative](relative12/forms.md).
Thus the relative cohomology vanishes through ordinary degree
twelve.

## Scope for the absolute class

The Euler characteristic now forces a nonzero relative group
in at least one of degrees $13,15,17$. The relative group
of **smallest** nonzero degree also survives in the absolute
calculation. Indeed filter by degree excluding the linear letters.
Taking the linear Lie algebra cohomology and then the relative
differential gives the relative groups tensored with the scalar
cohomology of $\mathfrak{sl}_5$. The entry in smallest relative
degree with scalar degree zero has neither incoming nor outgoing
higher differentials. This proves absolute nonvanishing at
weight fifteen by a route independent of the graph value.

The first positive scalar linear cohomology degree is three.
Therefore every group of total degree at most fifteen on this
page has scalar degree zero, and there is no possible higher
differential into or out of it. The inclusion of the relative
complex induces an isomorphism in those degrees. The
[highest row tests](top.md) remove all 21 entries at $s=4,r=5$.
The [preceding incoming rank](penultimate.md) also removes the
possible source at $s=4,r=4$. Thus the positive-jet cohomology at
$s=5,r=5$ survives unchanged at the degree of the measured class. In particular
$$
 1\le\dim H^{15}(E)_{15}
 =\dim H^{15}(E,\mathfrak h)_{15}\le36774 .
$$
The [integrated detector](../../../collaboration/current_complex/README.md#nonzero-absolute-arity-fifteen-projection)
supplies a lower bound one in that exact absolute degree.

The Euler and character bounds alone are insufficient for an
equality test. The [two bracket ranks](brackets/) supply that test. Also,
the row dual to the two-translation Koszul generator $\kappa$
cannot be removed merely by observing that this generator
becomes exact on potentials. Multiplication by it on a
cohomology class requires a **closed** lift of the coefficient,
which can be obstructed by higher translation differentials.

## Replay

The planar boundary ranks and the two character tables use only
the Python standard library. The upper bound in the receipt
precedes the rank refinements above.

~~~sh
python -B bounds.py | cmp - bounds.json
~~~

For those refinements use the [highest row](top.md),
[preceding row](penultimate.md),
[six-wave](six.md#replay) and [seven-wave](relative12/README.md#replay)
replays in sequence.
