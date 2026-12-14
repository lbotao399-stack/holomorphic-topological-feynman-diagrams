# Quantum classes of integrated endpoint terms

Use the two transverse stacks and the
[one-way polynomial tag](finite_tags.md) with frozen auxiliary
fields. We answer a question left open by the local examples there.
Can the permitted corrections change the **cohomology class** of
the integrated D3 source?

For corrections independent of the constant ghost after extracting
the prescribed gauge coupling, the following thresholds are sharp.
Here $N$ is the dimension of the D3 color space with full matrix
algebra, and $k$ is the dimension of each auxiliary parity.
The degree is the largest total normal degree of a monomial in the
tag. We impose the local characters and insertion Ward identity of
the previous calculation.

| Size | Least tag degree permitting a change of integrated class |
|---|---:|
| $N=1,2$, any $k$ | none |
| $N=3,\ k=1$ | 5 |
| $N=3,\ k\ge2$ | 3 |
| $N\ge4$, any $k$ | 3 |

The table applies in both relative and absolute D3 cohomology,
including after inverting $\hbar$. It classifies the freedom
allowed by those equations for relative corrections. It does
not show which terms a specified integral produces, or select a
source dynamically. We use the [same ordinary mixed
trees](all_tags.md) throughout.

## The relative row with one derivative per letter

Use the Taylor superfield convention of
[the quantum differential](../../finiteN_k2/quantum-brane/README.md).
A derivative here can be tangent or in one of the three odd
directions. The relative complex uses simultaneous matrix invariants
without the constant ghost. Subtract word length from total
derivative order and call the result the excess. It is nonnegative.
Every order of the differential lowers it by one. In fact the
order-$n$ [fan](../../../../sources/LLC_main.tex#L3972) replaces
$n+1$ letters by two, adds $2n$ tangent derivatives and removes
$n$ copies of each odd index, by the common Berezin integration.
At order zero this follows from $Q_0 C=C^2$.

The entire excess-zero space consists of cycles on
$$
 (A,B,C)=(\gamma^1,\gamma^2,\gamma^3),
 \qquad X=\partial_{z_1}c,\quad Y=\partial_{z_2}c .
$$
From here on the letter $C$ denotes the third scalar.
The scalars are even, the first ghosts odd.
The following gives the **full** cohomology in this row.

**Theorem.** A basis over the formal coefficient ring is indexed by
the monomial orbit sums on $N$ copies of three even and two odd
variables, invariant under simultaneous permutations of the
copies. Only nonzero signed orbit sums are used. One can take
ordinary ordered trace lifts as below. These classes remain
independent on the absolute complex. The ordinary product induces
the permutation invariant algebra on this relative row. The
argument establishes this product only within this particular row.
At each fixed conserved grading all calculations are finite,
and the result also holds coefficientwise in the formal completion.

### Boundaries and spanning

An incoming relative word has exactly one letter of order two.
A second tangent jet of the ghost gives the three relations
$X^2,XY+YX,Y^2$. A tangent derivative of a scalar gives its
commutator with either ghost. These are classical relations even
in arbitrary spectator words. Indeed a derivative with respect
to a letter with $l$ odd indices supplies $3-l$ exterior
generators, and these two cases already supply at least two.
A second spoke would exceed three.

Choose the remaining second letters $\beta_i$ with index pairs
$23,31,12$ in this cyclic order. Then
$$
 Q_0\beta_1=[B,C],\quad Q_0\beta_2=[C,A],
 \quad Q_0\beta_3=[A,B]
$$
after removing the constant gauge action. Each positive-order
contribution consumes the $\beta_i$ and exactly one scalar of
the matching species, by the same exterior count. This is the
order-one fan. It replaces that pair by two first ghosts.
Thus up to terms with three fewer scalars, the classical relations
are all matrix supercommutations. These reductions apply inside
arbitrary invariant contractions by placing the order-two letter
in the indicated position. If several odd factors occur, the
derivation sign is that of the preceding factors. One can
equivalently place the distinguished component first in every
summand.

Here are details of the classical count. By polarization and the
invariant tensor theorem for the general linear group, the
polynomials are spanned by products of traces. Indeed the
intertwiners on tensor powers of the defining space are spanned
by permutations, and each cycle contracts a trace. Antisymmetrize
the odd occurrences when undoing polarization. Modulo the classical
relations each trace contains an ordered monomial in $A,B,C,X,Y$,
with each odd letter present at most once. A product of more than
$N$ traces reduces to products of fewer traces. Contract $N+1$
of the words against the antisymmetrizer on $N+1$ color indices.
It vanishes. The identity term is the original product, and
each other permutation joins at least two words. The component
order may be held fixed throughout before reordering the odd
entries. This gives the reduction also for odd words.

Order the trace factors, dropping the empty word in favor of $N$.
A repeated odd trace gives zero. On diagonal matrices the terms
using different color labels in all factors give the signed
orbit sum with these nonconstant monomials, with nonzero
multiplicity from equal even factors. All other terms use fewer
occupied labels. This triangularity proves that the ordered
products of at most $N$ traces are independent on diagonals and
span the invariant diagonal polynomials. Quantum spanning now
follows by descending scalar count. Each reordering of a scalar
pair incurs only the order-one correction with three fewer
scalars and one more of each ghost, including when other scalar
slots are differentiated. We next prove quantum independence.

### An exact linear functional

Fix distinct indeterminates $\lambda_i$, even variables $b_i,c_i$
and odd variables $x_i,y_i$ for $1\le i\le N$. For this calculation
$c_i$ is a diagonal scalar entry. Set
$$
 A=\operatorname{diag}(\lambda_i),\qquad
 X=\operatorname{diag}(x_i),\qquad Y=\operatorname{diag}(y_i),
 \qquad B_{ii}=b_i,\quad C_{ii}=c_i .
$$
On the remaining entries use the formal Wick average with mean
zero and only the following covariances and their symmetric
copies, for $i\ne j$.
$$
 M_{ij}=(x_i-x_j)(y_i-y_j),\qquad
 w_{ij}=\frac{-2\hbar M_{ij}}{\lambda_i-\lambda_j},\qquad
 \langle C_{ij}B_{ji}\rangle=w_{ij}.
 \tag{1}
$$
Set $w_{ii}=M_{ii}=0$. This is the finite sum over pairings
in an exterior algebra, with $w_{ji}=-w_{ij}$. An unpaired
off-diagonal entry gives zero. In particular
$\langle B_{ij}F\rangle=-w_{ij}\langle\partial_{C_{ji}}F\rangle$
for $i\ne j$. No positive measure is assumed.

For the normalization, the order-one fan on $(\beta_s)_{ij}$
and an entry of the matching scalar, at diagonal $X,Y$, is
zero unless the second entry is $ji$. Its value in the
[rational jet units](../../finiteN_k2/threshold-quantum/qn.py)
is $-2M_{ij}$. Indeed the trace-dual inputs are $E_{ji},E_{ij}$.
Pairing the nested commutator against $Y$ with first output
$X$ gives $M_{ij}$, and exchange of $X,Y$ gives $-M_{ij}$.
The two signed tangent moments are $1/2,-1/2$. Both orders
of the spokes give the same result, and the complement
derivatives for $\theta_2\theta_3$ and $\theta_1$ have signs
$-1,+1$ respectively. Cyclic rotation gives the other two
cases. The proof also works with any common replacement of
$-2\hbar$ in both (1) and the input rule.

The first two kinds of classical boundaries vanish under the
functional. In the scalar commutator with $X$ or $Y$ every
off-diagonal contribution contains a difference $x_i-x_j$
or $y_i-y_j$, and pairing its scalar supplies $M_{ij}$.
For $\beta_2,\beta_3$ use
$$
 [C,A]_{ij}=(\lambda_j-\lambda_i)C_{ij},\qquad
 [A,B]_{ij}=(\lambda_i-\lambda_j)B_{ij}.
$$
Wick contraction cancels the fan exactly in either case, and
the diagonal terms vanish.

For $\beta_1$ write the invariant input as
$\operatorname{Tr}(\beta_1 F)$, with $F$ equivariant. This is
possible by extracting the coefficient of the independent
matrix entries of $\beta_1$. Put $F_{ji;B_{ab}}=\partial_{B_{ab}}F_{ji}$
and similarly for multiple derivatives. Its evaluated boundary is
$$
 \sum_{ij}\left\langle [B,C]_{ij}F_{ji}
                 -2\hbar M_{ij}F_{ji;A_{ji}}\right\rangle .
 \tag{2}
$$
Infinitesimal conjugation by $E_{ji}$ gives, after multiplication
by $w_{ij}$,
$$
 -2\hbar M_{ij} F_{ji;A_{ji}}
 =w_{ij}\left(F_{ii}-F_{jj}
 -\sum_{H=B,C}\sum_k
 (H_{ik}F_{ji;H_{jk}}-H_{kj}F_{ji;H_{ki}})\right).
 \tag{3}
$$
The ghost commutators drop out since $M_{ij}$ kills each
corresponding difference.

Expand (2) using (3). For the commutator, pairing $B,C$ with
one another gives $-2\sum_{ik}w_{ik}\langle F_{ii}\rangle$.
This cancels the two undifferentiated terms on the right of (3).
The diagonal entries $B_{ii},C_{ii}$ were kept as arbitrary
parameters. For instance the contribution of $b_i-b_j$ to the
commutator is
$(b_i-b_j)w_{ij}\langle F_{ji;B_{ji}}\rangle$,
cancelled by the corresponding diagonal terms of (3). Likewise
the $c_i-c_j$ contribution cancels. With both off-diagonal
entries paired against $F$, the sum left is
$$
 \sum_{ijk}\big(w_{ik}w_{kj}-w_{ij}(w_{ik}+w_{kj})\big)
 \left\langle
 F_{ji;B_{ki},C_{jk}}-F_{ji;C_{ki},B_{jk}}\right\rangle.
$$
Every coefficient vanishes. With repeated indices this uses
$w_{ij}^2=0$. For distinct indices,
$M_{ik}M_{kj}=M_{ij}M_{ik}=M_{ij}M_{kj}$ by the exterior
relations. The remaining identity is
$$
 \frac1{(\lambda_i-\lambda_k)(\lambda_k-\lambda_j)}
 =\frac1{\lambda_i-\lambda_j}
 \left(\frac1{\lambda_i-\lambda_k}+\frac1{\lambda_k-\lambda_j}\right).
$$
Thus the functional kills every relative boundary. Its term
of greatest scalar degree is ordinary diagonal evaluation.
For this degree count scale all $\lambda_i,b_i,c_i$ together.
A Wick pair lowers scalar degree by three since it removes two
entries and contributes one inverse difference. The diagonal
independence already proved gives independence of all trace
lifts, including over Laurent series in $\hbar$.


### Products on this row

The [independent contraction argument](../../../../notes/reviews/2026-12-13-ghost-period.md)
gives more. Make one edge per off-diagonal Wick pair between its
two colors. A cycle would force the exterior product of its
$x_i-x_j$ factors to vanish since they sum to zero with suitable
signs. This includes a repeated edge. The resulting forest admits
no pairing across distinct traces. Each trace is a closed walk,
so it crosses the cut given by an edge equally often in each
direction. Since the edge is traversed just twice, both
traversals occur in the same trace.

Thus on invariants the Wick functional is multiplicative. Its
kernel in this row is exactly the relative boundaries by the
basis calculation. The image of a fully graded-symmetrized
trace is its ordinary diagonal value. Indeed use a single even
matrix obtained by combining the three scalars with commuting
coefficients and the two ghosts with odd coefficients. Its only
possible off-diagonal covariance is zero by $w_{ij}+w_{ji}=0$.
Expand traces of its powers and extract coefficients to give
the symmetrized lifts of the diagonal power sums. Their products
again give a basis, by the same triangular argument on scalar
count, because replacing each ordered lift by a symmetrized one
changes only terms of lower scalar count in cohomology. Hence
the whole image is polynomial without poles. The independent
calculation also gives a recursion without denominators and
the sharp maximum number of Wick pairs.

## Why an absolute primitive cannot kill these classes

It is important here to allow differentiation of the constant
ghost. Use the [absolute contact decomposition](../../finiteN_k2/quantum-brane/README.md#extracting-the-contact)
$$
 Q=d+\delta,\quad
 d=(c^2)^a\partial_{c^a}+c^aL_a,\quad
 \delta=q+F^a\partial_{c^a}.
$$
Here $c$ is now the constant ghost, $L_a$ acts on the remaining
coefficient algebra by the infinitesimal color action, and $q$
is independent of $c$ and its derivatives as operators.
The even operators $F^a$ commute and transform as the entries
of a matrix $F$. The odd operator $q$ commutes with the color
action.

We give the elimination needed for absolute boundaries.
Let $\pi$ average the coefficients over the compact unitary group,
leaving all $c^a$ untouched, and $i$ include this subspace of
invariant coefficients. The action of $d$ there is the ghost
differential $d_c=(c^2)^a\partial_{c^a}$. On its complement
there is an odd homotopy $H$ lowering constant-ghost number by one
with
$$
 dH+Hd=1-i\pi,\qquad H^2=0,\qquad Hi=\pi H=0,\qquad Hq+qH=0.
$$
Indeed take an orthonormal compact basis and start with
$K=\sum_a L_a\partial_{c^a}$. The anticommutator with $d$ is
$\sum_a L_a^2$. In the convention $L_a X=[t_a,X]$ on the
matrix of variables, the derivations have
$[L_a,L_b]=-f_{ab}{}^l L_l$, where $[t_a,t_b]=f_{ab}{}^l t_l$.
The extra term $-c^a f_{ab}{}^l L_l\partial_{c^b}$ cancels
$ f_{la}{}^b c^a L_l\partial_{c^b}$ by total antisymmetry.
The Casimir is invertible off invariants since the action is
unitary on finite-dimensional coefficient spaces and its kernel
is the common kernel of the generators. Divide $K$ by the Casimir
there and set it to zero on invariants, obtaining $H_0$. Then
$H=H_0 d H_0$ has the same anticommutator and squares to zero,
using $dH_0^2d=0$. Equivariance and the odd tensor signs give
the identity with $q$.

Set $P=\pi(1+\delta H)^{-1}$. The inverse is a finite geometric
series, since each $\delta H$ decreases constant-ghost number.
From $Q^2=0$ and $d^2=0$ follows
$$
                   P Q=(d_c+P\delta i)P .
$$
In fact $P=\pi-P\delta H$ gives
$P Q=d_c\pi+P\delta i\pi-P Q\delta H$, proving the formula.
In $P\delta i$, each term involving $q$ except the first $q$
vanishes by $Hi=\pi H=H^2=0$ and anticommutation with $H$.

Every remaining contribution to an output free of the constant ghost
is a positive-degree invariant polynomial in $F$ acting on
invariant coefficients. To see this before specializing any
letters, start with a fixed invariant coefficient $v$.
Polynomials in a formal matrix, evaluated at the commuting
operators $F$ and then applied to $v$, give an equivariant
linear map. Thus all the coefficient operations of $H$ and
$\pi$ on such expressions can be performed on those polynomials
first, including the inverse Casimir on nontrivial summands.
Each occurrence of $F^a\partial_{c^a}$ adds one matrix entry.
The final averaging makes the polynomial invariant.

Invariant polynomials of one matrix are generated by traces of
positive powers, by restriction to distinct eigenvalues and
the symmetric polynomial theorem. The entries of $F$ consume
only jets of the top odd-index component and emit two positive
ghost jets. Thus none can consume the output of another.
For excess-zero output only the order-one term of each $F$
is possible. It must consume an undifferentiated top component,
since otherwise there are more than two tangent derivatives
on the emitted pair. At diagonal $X,Y$ its $ij$ matrix entry
is a constant multiple of $M_{ij}$ times differentiation of
the opposite top component, by the same nested commutator
calculation as for (1). Every trace therefore vanishes.
Its color cycle contains a product of odd successive differences
$x_i-x_j$ with zero sum around the cycle.

If a relative excess-zero word is an absolute boundary, applying
$P$ leaves it fixed. On the right, the $c$-free component of
$d_c$ vanishes, the term from $q$ is a relative boundary, and
the just computed trace terms give zero under the Wick test.
This proves the claimed absolute independence.

## Consequences for the integrated source

Write $d=r+h-1$ as in the [finite-size calculation](finite_tags.md#a-loop-bound-without-a-degree-restriction).
A relative loop term has $r=t\ge3$ odd pairs and tags,
$d$ occurrences each of $X,Y$ and otherwise only scalars.
After Berezin integration its contribution to the source is
an excess-zero invariant. Products of these terms in the
exponential add the two ghost counts. If either count exceeds
$N$ the Wick test vanishes, since the exterior algebra contains
only $N$ diagonal ghosts of each kind and scalar contractions
increase both counts. By the basis theorem the contribution is
then a relative boundary, hence also an absolute boundary.
This proves the first line of the table.

The old trace $\operatorname{Tr}((XY-YX)^r)$ for $r\ge2$ has
zero diagonal test. To detect a class use instead
$$
                    \big(\operatorname{Tr}(XY)\big)^r .
$$
Its diagonal value has coefficient $r!$ on
$x_1y_1\cdots x_ry_r$ whenever $r\le N$. This replacement
preserves the determinant character in the tangent variables,
since the supertrace cyclic rule for odd entries gives
$\operatorname{Tr}(X^2)=\operatorname{Tr}(Y^2)=0$ and
$\operatorname{Tr}(YX)=-\operatorname{Tr}(XY)$.
Here $\operatorname{Tr}$ is the ordinary color trace over
the Grassmann algebra.

For clarity write $M_{ab}^{\rm aux}=\sum_i\bar\psi_{bi}\psi_{ai}$
for the endpoint factors, with $a,b$ in the two auxiliary
blocks. Give the tag constant part $\mu I_k$ and denote the
homogeneous cubic entries by $f_{ab}$. The next tests add
a multiple of an invariant interaction
$$
   \hbar^r\,L\,\big(\operatorname{Tr}(XY)\big)^r
$$
to the point action. In each test take the part linear in
this multiple and the coefficient of $\mu^{kN-r}$ in the
integrated source. Thus every other endpoint pair is supplied
by the constant mass. The [local insertion argument](finite_tags.md#a-sharp-test-at-the-level-of-the-local-ward-equation)
applies since there is only simultaneous gauge variation, no
antifield in the additional term, and positive-loop operations
on its exponential with the mass vanish by exterior degree.
These tests compare actual integrated classes as polynomials
in the external data.

### Cubic examples

For $N\ge4$ use $r=4$ and the [quartic invariant](finite_tags.md#proof-of-the-invariant-calculation)
$$
              L=S\left(\sum_{ab} M_{ab}^{\rm aux} f_{ab}\right).
$$
With only $f_{11}=6w_1w_2w_3$ nonzero this is
$24(M_{11}^{\rm aux})^4$. The paired integral at the indicated
power of the mass contributes $24N!/(N-4)!$. The diagonal ghost
coefficient contributes another $4!$.

For $N=3,k\ge2$ take $r=3$ and the
[alternating three-tag interaction](../../../../notes/reviews/2026-12-13-finite-tags.md#a-three-tag-example-for-two-or-more-auxiliary-copies).
For $f_{11}=w_1^3,f_{12}=w_2^3,f_{21}=w_3^3$ and zero
other entries this has
$$
 L=3\left(M_{12}^{\rm aux}M_{11}^{\rm aux}M_{21}^{\rm aux}
                -(M_{11}^{\rm aux})^2 M_{22}^{\rm aux}\right).
$$
The two paired integrals before subtraction are $-N(N-1)$
and $N^2(N-1)$, by differentiating
$\det(\mu I_k+Z)^N$ in the corresponding entries of $Z$.
Thus $L$ gives $-72$ at $N=3$, and the diagonal ghost
coefficient gives $3!$. Degrees below three allow no loop
terms by the [weighted test](all_tags.md).

### The scalar exception at three colors

At $N=3,k=1$ only $d=r=t=3$ can affect the integrated class.
The three pairs saturate the endpoints. In the diagonal test the
ghost product is already of top degree, so every contraction in
(1) drops out. Its coefficient is a symmetric polynomial in the
three diagonal vectors of scalar values, since exchanging two
colors exchanges two even ghost pairs.

Polarize the three homogeneous tag inputs, of degrees $p_j$,
as powers $\ell_j^{p_j}$ of linear forms in the normal variables.
By the normal character in every unitary frame, the coefficient
on a basis of forms is
$$
 \det(\ell_1,\ell_2,\ell_3)^3
 H\big((\ell_j(a_i))_{j,i=1}^3\big),
$$
where $a_i$ are the three scalar vectors. Indeed complexifying
the unitary transformation rule gives the general linear rule.
Apply it to send the chosen forms to the coordinate basis and
evaluate the coefficient there as a polynomial in the transformed
scalar vectors. Thus $H$ is symmetric in the columns and homogeneous
of degree $p_j-3$ in row $j$. It is alternating in rows with
equal $p_j$, since the original tag arguments can be symmetrized.
Vanishing on bases implies polynomial vanishing everywhere.

If all $p_j\le4$, a negative row degree gives zero. Two rows of
degree zero also give zero. In degrees $(0,1,1)$ a column-symmetric
bilinear uses one coefficient on equal column indices and another
on different indices. It is symmetric in the active rows and
has zero alternating part. In degrees $(1,1,1)$ an alternating
trilinear is a multiple of the determinant, incompatible with
column symmetry. This excludes all scalar tags of degree at most
four after integration in cohomology.

For degree five take $a=(\operatorname{Tr} A,\operatorname{Tr} B,
\operatorname{Tr} C)$. Let $D$ be the alternating form with
$D(\ell_1^3,\ell_2^3,\ell_3^3)=\det(\ell_1,\ell_2,\ell_3)^3$,
and let $m_j$ denote the homogeneous part of degree $j$ of the tag.
Use $r=3$ and
$$
 L=(M_{11}^{\rm aux})^3
    D(m_3,\partial_a m_4,\partial_a^2m_5).
$$
The directional derivatives contract the three additional normal
indices, so the determinant character is unchanged.
For $m_3=w_1^3,m_4=w_2^4,m_5=w_3^5$ the coefficient is
$80a_2a_3^2$. The endpoint and diagonal ghost factors each give
$3!$, yielding $2880a_2a_3^2$ after removing $\hbar^3$.
This proves the remaining entry of the table.

### All scalar polynomial degrees at three colors

In fact the row argument gives an exact count at $N=3,k=1$.
Let $P\ge3$ be the maximum allowed tag degree. Let $U$ be the
space of polynomials of degree at most $P-3$ in three variables,
permuted by the three colors. The vector space of allowable
additional integrated classes, as functions of the tag, is
$$
                        (\Lambda^3 U)^{S_3}.
$$
For a homogeneous tag of degree $P$ take only the homogeneous
part of degree $P-3$ of $U$.

Indeed $H$ above belongs to the alternating part of three row
polynomials, with the row degrees determining the corresponding
tag degrees by adding three. This accounts also for mixed degrees.
Conversely, multiply any such alternating expression by the
cubed determinant of the three forms. The result is symmetric
in the three labeled inputs and polynomial in the forms.
Each multihomogeneous part defines a multilinear functional
on the corresponding three spaces of homogeneous tags, by
extracting the coefficients on powers of linear forms with their
multinomial normalizations. It has the prescribed normal
character. Lift the color-symmetric polynomial in the scalar
vectors to products of symmetrized traces. This can be done
equivariantly. Write each orbit sum with distinct
colors by inclusion and exclusion of coincident colors, giving
products of single-color power sums. Symmetrizing each matrix
word commutes with linear substitutions in the three scalars.
Multiply the result by
$\hbar^3(M_{11}^{\rm aux})^3(\operatorname{Tr}(XY))^3/(3!)^2$.
The local Ward test applies, and integration followed by the
diagonal test recovers the original coefficient. There is no
cross term with another endpoint pair because all three are
used. Distinct polarized coefficients give independent integrated
classes by diagonal independence.

Let $n,a,b$ be the traces of the identity, transposition and
three-cycle on $U$. They are
$$
\begin{array}{c|ccc}
 &n&a&b\\ \hline
 \text{all degrees}&\binom{P}{3}&\lfloor(P-1)^2/4\rfloor&\lfloor P/3\rfloor\\
 \text{homogeneous}&\binom{P-1}{2}&\lfloor(P-1)/2\rfloor&\mathbf 1_{3\mid P}.
\end{array}
$$
These count fixed monomials, requiring two or three exponents
to be equal for the last two columns. For any permutation $g$,
six times its trace on the third exterior power is
$\operatorname{Tr}(g)^3-3\operatorname{Tr}(g)\operatorname{Tr}(g^2)
+2\operatorname{Tr}(g^3)$, by expanding the elementary symmetric
polynomial of the eigenvalues on $U$. Averaging gives the dimension
$$
 \frac{n^3-3n^2+2n+3(a^3-3na+2a)+2(b^3-3b^2+2n)}{36}.
$$
For $P=3,4,5,6$ the counts are $0,0,17,181$ with all degrees
and $0,0,2,17$ for homogeneous tags.

The [exact checks](ghost_period.py) and [receipt](ghost_period.json)
use rational arithmetic and exterior products.

~~~sh
python3 -B ghost_period.py | cmp - ghost_period.json
~~~
