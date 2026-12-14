# An explicit discriminant power at every finite rank

Work in the physical **relative** complex of invariant jet
polynomials for $U(N)$ or $SU(N)$, $N\ge2$, with the supercharge
and marked product of [the source](../../../../sources/LLC_main.tex#L3968).
Use nonzero coupling and polynomial loop coefficients
$\mathbb C[\hbar]$. The result also holds after extending scalars
to $\mathbb C((\hbar))$.

Write $A=\gamma^1$ and let $\Delta$ be the discriminant of
the characteristic polynomial of $A$. With the
[letter weights](../../../../sources/LLC_main.tex#L4827), put
$$
 W=E-R_1=n_++n_-+\theta_2+\theta_3,\qquad
 k=\min(\theta_2,\theta_3).
$$
A positive letter means any letter of weight greater than
zero. Denote their count in a monomial by $r$.
For $W>0$ the following exponent is **sufficient**
$$
 \boxed{\quad L=
 \begin{cases}
 W-1 &\text{if every input term with } r\ge2 \text{ has }r>k,\\
 W   &\text{in general}.
 \end{cases} \quad}                                            \tag{1}
$$
For every cycle $U$ of this weight, $\Delta^{\star L}\star U$
is a polynomial in specified single gravitons under marked
multiplication, up to a $\mathbf Q$-boundary with a **polynomial
relative primitive**. For $W\le1$ one can take $L=0$.
There is no dependence on $N$ or the degree in $A$.
The first bound applies in particular whenever $k\le1$
or the two odd counts differ. The exceptional equality
$r=k$ requires all positive letters to contain both odd
indices 2 and 3. One can permute the scalar axes.

The qualitative dressing theorem and the use of triangular
Cartan coordinates have precedents. See
[the classical construction, Section 6.2](https://arxiv.org/pdf/2610.22332#page=31)
and [the finite-coupling formulation, Sections 3.3–3.4](https://arxiv.org/pdf/2612.11948#page=17).
Both discussions ask about bounds by charges
([classical](https://arxiv.org/pdf/2610.22332#page=39),
[finite coupling](https://arxiv.org/pdf/2612.11948#page=37)).
Here we give a uniform quantitative answer for the perturbative
marked complex. We do not assume that this complex computes
the interacting theory at finite coupling, nor claim optimality
for unrestricted graviton dressings. At $k=0$ we will also
prove sharpness for the selected generators at every rank.

## The grading and the distinguished generators

Write $Z_{\alpha,S}$ for the ordinary tangent derivative
$\partial^\alpha$ of the coefficient of $\theta^S$ in the
[normalized odd field](../../../../sources/LLC_main.tex#L4774)
$C$, with increasing odd indices, $S\subseteq\{1,2,3\}$
and $\alpha$ a pair of nonnegative integers.
The parity is $1+|S|$ modulo two. Omit $Z_{0,\varnothing}$,
the undifferentiated ghost. On invariants its contribution to
the classical differential is simultaneous conjugation.
The only weight-zero letter is $Z_{0,\{1\}}=A$.
All other letters have positive weight
$m=|\alpha|+|S\setminus\{1\}|$. Thus $k\le r\le W$.

At order $j$, both $Q_j$ and the marked product coefficient
lose $j$ of each odd-coordinate count and gain $j$ derivatives
of each tangent axis. For products the input counts are added
before the change. This follows by
[edge counting](../../../../sources/LLC_main.tex#L4827)
and separate scaling of the two momentum components of every
[chord differential](../../../../sources/LLC_main.tex#L3024).
It preserves $W$ and decreases $k$ by $j$ from the corresponding
ordinary output. We never need additivity of $k$ itself.

The [marked chain identity and ring theorem](../../../../sources/LLC_main.tex#L2926)
apply in the relative complex. In a nontrivial supporting graph
every interaction has valence at least two by Laman sparsity.
A cubic vertex carrying a survivor therefore has degree two.
If it has zero injected momentum, the two resistances in series
can vary at fixed sum without changing any current. This kills
the top current form, including with displacements. Hence each
interaction survivor is differentiated. This also works for
the [two-mark homotopy](../../../../sources/LLC_main.tex#L2987).
No undifferentiated ghost is produced. The two endpoints of
every positive fan are differentiated as well.

Use the base generators $T_q=\operatorname{Tr}(A^q)/q$ with
$q=1,\ldots,N$ for full matrices and $q=2,\ldots,N$ for
traceless ones. Write $p=q-1$ over the same range.
For each positive letter take the following generators
$G_{p,\alpha,S}$, with tangent derivatives outside the trace.

* If $1\in S$, take
  $$
  \partial^\alpha[\theta^{S\setminus\{1\}}]\,
  \frac{\operatorname{Tr}((\partial_{\theta_1}C)^{p+1})}{p+1}.
  $$
* For $S\ne\varnothing$ not containing $1$, take $j=\min S$
  and use
  $$
  \partial^\alpha[\theta^{S\setminus\{j\}}]\,
  \operatorname{Tr}\big((\partial_{\theta_j}C)
                         (\partial_{\theta_1}C)^p\big).
  $$
* For $S=\varnothing$ use any one fixed choice of tangent
  axis $a$ with $\alpha_a>0$, with $e_a$ its unit multi-index.
  Take
  $$
  \partial^{\alpha-e_a}
  \operatorname{Tr}\big((\partial_a C)(\partial_{\theta_1}C)^p\big)
                    \big|_{\theta=0}.
  $$

Each is a [single graviton](../../../../sources/LLC_main.tex#L4117)
by polarization, hence killed by every $Q_j$. The $T_q$
multiply ordinarily among themselves by the odd counts.
In particular the discriminant is a polynomial in the $T_q$,
and its marked powers agree with ordinary powers.

## The regular slice and a pole estimate

Diagonalize $A$ with distinct eigenvalues $\lambda_i$ and put
$V=\prod_{i<j}(\lambda_i-\lambda_j)$, so $V^2=\Delta$.
Keep **all** entries of all positive letters on this slice.
Use eigenvalues with sum zero in the traceless case.
Restriction of invariant polynomials to this slice is injective
by density. Setting the positive letters diagonal too will be
called Cartan restriction, used below only for the classical
differential.

Say an expression has cost at most $b$ if its terms with
$r$ positive letters have coefficients in
$$
                  V^{-(b+r)}\mathbb C[\lambda].
                                                               \tag{2}
$$
Negative pole exponents require actual divisibility. Bounds
add under multiplication and take their maximum under sums.
The following facts control passage off the slice.

1. An invariant expression of cost $\le-2W+1$ on the slice,
   meaning invariant under diagonal changes of basis and
   permutations, extends to a polynomial invariant.
   Indeed each torus-balanced monomial is a union of directed
   cycles of matrix entries. Write these as traces, accounting
   for the permutation of odd letters, with intervening
   matrices
   $$
       E_i(A)=\prod_{j\ne i}\frac{A-\lambda_j I}{\lambda_i-\lambda_j}.
   $$
   Each letter costs at most one further $V$ in the denominator.
   Since $2r\le2W$, the denominator left divides $V$. Average
   over permutations, before imposing any trace constraint
   on the eigenvalues. Over denominator $V$ the numerator
   is now alternating in the free eigenvalues. It vanishes
   whenever two coincide, so every root difference divides
   it, hence so does $V$. Express the symmetric quotient
   in the $T_q$ and then specialize the trace if necessary.
   This works coefficientwise with exterior variables.
2. Differentiating with respect to any entry of any jet, then
   restricting back to the slice, raises cost by at most one.
   A positive-letter derivative removes one letter. For a
   variation of $A$ by $D$, the eigenvalue variation is $D_{ii}$
   and infinitesimal change of the diagonalizing basis uses
   $D_{ij}/(\lambda_j-\lambda_i)$ for $i\ne j$. Each other
   letter varies by commutation with this matrix. Differentiating
   a power of $V$ also costs at most one. For repeated derivatives
   one carries the variation matrices in the moving basis too,
   with the same commutator rule. They have weight and letter
   count zero here. These estimates apply on the trace-zero
   subspace by using traceless directions.

In particular $Q_j$ for $j>0$ raises cost by at most $j-1$.
Its $j+1$ input derivatives cost at most $j+1$, while its
two differentiated endpoint letters lower cost by two.

On this slice $Q_0$ splits into a linear differential and terms
raising $r$ by one. Indeed $Q_0C=C^2$, and $Q_0 A=0$
with the constant ghost omitted. For each
$T\subseteq\{2,3\}$ and $(\alpha,T)\ne(0,\varnothing)$
the linear part maps
$$
       Z_{\alpha,T\cup\{1\}}^{ij}\ \longmapsto\
       (-1)^{1+|T|}(\lambda_i-\lambda_j) Z_{\alpha,T}^{ij}.
                                                               \tag{3}
$$
It kills the other letters. Its off-diagonal pairs contract
by reversing (3) with reciprocal coefficient as an odd
derivation, then dividing by the total off-diagonal letter
count. The anticommutator before this division counts exactly
those letters. Cartan restriction kills $Q_0$, since each
diagonal odd field squares to zero.

Consequently a classical cycle of cost $b$ with zero Cartan
restriction admits a primitive of cost at most $b+1$ on the
slice. Remove its lowest $r$ component by the contraction,
subtracting the full $Q_0$ of that primitive. The new terms
still have zero Cartan restriction, and raising $r$ by one
pays for the one inverse root just used. Repeat up to $W$.
All operations respect the residual symmetries and each odd
count separately. In particular if $b\le-2W$ the primitive
is polynomial by step 1. Injectivity gives the original
identity on the full space of fields. The next refinement
will allow $b=-2W+1$ too.

### The last possible pole of a primitive

Suppose the primitive on the slice has cost $-2W+2$.
In its extension only $r=W$ could leave a denominator after
step 1, and multiplying by $\Delta$ would clear it.
At this count each positive letter has weight one. In each
such term replace the product of traces obtained along cycles
by that product **minus** the product of all the individual
one-letter traces $\operatorname{Tr}(E_i Z)$, keeping the
order of the letters and the prefactor. The subtracted term
is $Q_0$-closed since each such $Z$ has only its linear
variation (3), and $E_i$ commutes with $A$. On the slice
the cost bound is unchanged.

To show the adjusted primitive polynomial, multiply this
top part by $\Delta$. It is a sum of polynomial terms built
from $V E_i$ and the letters, averaged over permutations.
At any matrix with a single double eigenvalue and one
Jordan block there, all $V E_i$ are multiples of the
same rank-one matrix. For indices outside the pair they
vanish. For the pair the product in $E_i$ contains the
nilpotent part at the double eigenvalue, kills every other
eigenspace, and its scalar prefactor after multiplying by
$V$ is regular. For a common rank-one matrix $P=uv^t$,
$\operatorname{Tr}(P Z_1\cdots P Z_j)=
\prod_a(v^t Z_a u)$, in the same order also for odd letters.
The two trace expressions therefore agree there.

These matrices are dense in the discriminant divisor.
A Jordan form with any repetition is a limit of triangular
matrices with just one repeated pair, retaining or inserting
a nonzero adjacent superdiagonal entry there. One can keep
the trace fixed. Conjugation of a Jordan block and the
remaining distinct eigenvalues parametrizes the dense
stratum irreducibly. The discriminant is reduced since
replacing the lower left entry of the double block by $t$
makes it vanish simply at $t=0$. Thus the polynomial
numerator is divisible by $\Delta$ in the matrix entries,
also in the traceless case, coefficientwise in other jets.
This removes the last pole.

## Changing coordinates with and without shifts

Denote the diagonal entries of positive letters by $z$, and
all their entries by $Y$. Capital $G$ denotes the list of
positive generators. On the slice their evaluation is
$$
 G(Y)=M(\lambda)z+B(Y),\qquad
 G_{\rm Cartan}(z)=M(\lambda)z+B_{\rm Cartan}(\lambda,z).
                                                               \tag{4}
$$
For each label the linear matrix is $M_{pi}=\lambda_i^p$.
In the traceless case adjoin the row of ones with right
side zero. The leading term of each chosen graviton is the
single indicated positive letter and all remaining factors
$A$. Every other term contains at least two positive letters
of lower individual weight. Thus $M^{-1}$ costs at most
one $V$ and (4) is triangular in weight.

Suppose $F$ is an invariant polynomial on the slice with
cost $b\le-2W+1$. Express its Cartan restriction in formal
generators $T,G$ by solving the second equation of (4).
Call the resulting expression $f(T,G)$. It is polynomial.
Indeed a term of the inverse for one $z$ involving $s$
positive generators costs at most $2s-1$ powers of $V$
in the denominator. The linear term costs one and combining
$t\ge2$ subterms with $s_1+\cdots+s_t=s$ costs at most
$1+\sum_i(2s_i-1)\le2s-1$. Replacing $r$ initial letters
by $s$ generators therefore gives total pole exponent at
most $b+r+2s-r=b+2s\le0$. The coefficients are symmetric
in $\lambda$ by uniqueness and hence polynomials in $T$.

The stronger estimate needed for quantum products concerns
$f$ evaluated back on the full slice. Allow formal shifts
of the generator list $(T,G)$, assigning each shift a number
as follows.

* A general shift independent of the letters costs two.
* A shift equal to the first variation of the whole generator
  list in one fixed raw field direction costs one. Count only
  the linear shift, without adding higher variations.

Directions may be assigned their matching parities. Extract
multilinear coefficients in distinct parameters. Write $d$
for the sum of the assigned numbers in a coefficient. Then
$$
   \text{cost of the coefficient of } f\big((T,G(Y))+
                           \text{shifts}\big)\ \le\ b+d .        \tag{5}
$$
In particular the unshifted classical lift has cost at most
$b$. Counting the full inverse denominator separately in every
successive use of (4) would lose this estimate.

To prove (5), first solve the shifted power sums for the
eigenvalues with prescribed unshifted values. A nonconstant
coefficient of a shifted eigenvalue has pole exponent at most
$d-1$. At first order the ordinary inverse costs one, and a
raw variation gives just the diagonal entry of the variation
of $A$. Higher orders combine at least two lower coefficients
and one inverse since the power sums were shifted only linearly.
Thus a polynomial coefficient times $V^{-p}$ has shifted
pole bound $p+d$, for any integer $p$. This follows by
expanding the factors $\lambda_i-\lambda_j$ in powers of
their changes, each divided difference using one extra root
denominator.

Next solve for the shifted diagonal variables $\widehat z$
in the second equation of (4) with right side $G(Y)$ plus
the specified linear shifts. We claim that each coefficient
has cost at most $d-1$, **including** $d=0$. At zero shifts
the linear term recovers $z$ with no pole. $M^{-1}B(Y)$
has cost at most $1-2=-1$, and each nonlinear term in
$\widehat z$ satisfies the same bound by induction on weight.
For nonzero shifts use the unshifted $M^{-1}$ to solve at
each order. A changed coefficient of $M$ of shift cost $e$
has pole bound $e-1$, so multiplying a lower solution of cost
$d-e-1$ and applying $M^{-1}$ gives at most $d-1$.
Terms with at least two lower-weight variables satisfy that
bound as well. An independent shift on the right costs one
inverse. For a raw shift the right side of (4) varies by
$M\,\delta z$ plus terms with at least one positive letter,
where $\delta z$ reads the variation in the **fixed** diagonal
basis. This follows directly by differentiating the trace
words before diagonalization. The leading variation cancels
the inverse matrix, and the other terms have cost $\le0$
after applying it. This proves the claim. Finally insert
these variables in each initial term of $F$ on the Cartan.
Its $r$ factors contribute $-r$ plus their shift costs,
canceling the $+r$ in (2). This proves (5).


## Why order $n$ costs only $n$

Replace $f$ by a cochain $f^\star$ using **right-associated**
marked products averaged over the orders of the factors with
Koszul signs. Then
$$
                \operatorname{cost}[\,\hbar^n\,]f^\star
                                     \ \le\ b+n.                \tag{6}
$$
The association matters for the estimate even though the
cohomology product is associative.

In a positive marked operation of order $j$ write the left
input as a single generator and keep the accumulated right
input at the root. There are at most $j$ raw letter derivatives
on the root. Indeed [the product forest](../../../../sources/LLC_main.tex#L3581)
has one spoke to the root at most per interaction vertex.
There are no additional tangent derivatives on root survivors
because the [root coordinate is fixed](../../../../sources/LLC_main.tex#L1868).
The displaced arguments and current factors differentiate
nonroot survivors. A nonzero term produces **at least two**
positive letters there. If all derivatives were on only
one letter all nonroot momentum inputs would be multiples of
one vector. The currents would be scalar multiples of this
vector and each chord area form would vanish. Equivalently
each surviving spin contraction must use two different letters.

Here are details ensuring that arbitrarily many untouched
factors do not affect the estimate. Use supercommuting
parameters dual to the generators and let $X$ be the
corresponding even linear combination. Define a formal series
in an auxiliary even variable $u$ by
$$
             \partial_u R=X\star R,\quad R(0)=1,\qquad
             R=e^{uX}H.
$$
At $u=1$ extraction in the dual variables with factorials
implements the required symmetrization. Writing $\star_j$
for a product coefficient gives
$$
     \partial_u H
       =\sum_{j\ge1}\hbar^j e^{-uX}\star_j(X,e^{uX}H).
$$
Expand this equation by the ordinary Leibniz rule before
restricting to the slice. Each positive step produces
one linear dependence on the dual parameters from its
left input. In a basis expansion that is one general shift
in (5), of cost two, times a polynomial containing at least
two positive letters. The latter offset the entire cost.
Each raw derivative on the right input has one of the
following effects.

* On the exponential it creates $u$ times a first raw
  derivative of $X$. This is precisely the cost-one shift
  in (5), with the variation summed over the **whole**
  list of generators.
* Further derivatives on this same linear expression give
  a higher derivative of $X$. Expanding by generator then
  gives a general shift times a polynomial. Two or more
  raw derivatives pay its entire cost.
* A derivative on the polynomial outputs of an earlier
  left input loses at most one positive letter.

Indeed multiplying the exponential by linear forms in
its dual parameters inserts the corresponding directions
of differentiation on applying the coefficient functional
for $f$. This follows on monomials by the factorial rule,
with the exterior rule for odd parameters. All differentiations
of these directions by later steps have already been included
in the second and third cases. The integration in $u$ only
adds numerical constants. At most $j$ raw derivatives are
available at a step of order $j$, proving (6).

One version with an extra root will be used below.
Take $R(0)=U$ of cost $\le-2$ and use the same construction
with $X$ containing only $T$ and coefficient functional
$\Delta^L$. The shifted discriminant has bound $-2L+d$
by the eigenvalue calculation alone. Each derivative on $U$
costs at most one by the moving-basis estimate. Thus
the resulting cycle, representing $\Delta^{\star L}\star[U]$
for closed $U$, has at order $n$ cost at most
$$
                           -2L-2+n .                            \tag{7}
$$
Here order counts operations applied to the input. If $U$
has loop coefficients of its own, use linearity on these
coefficients.

## Polynomial descent

For $W>0$ first arrange that every term has $r\ge2$ by
subtracting marked graviton polynomials. At $r=1$, torus
invariance gives diagonal entries only and their polynomial
coefficients are symmetric in the other eigenvalues.
Equivalently, represent the invariant linear expression by
permutation averaging, also in the traceless case.
The elementary symmetric polynomials in the remaining roots
are polynomials in $\lambda_i$ and the full symmetric
coefficients, by dividing the characteristic polynomial by
$t-\lambda_i$. Reduce powers of $\lambda_i$ to degree
$<N$. These linear terms therefore agree with linear
combinations of the single $G$ with polynomial coefficients
in $T$. The row of ones vanishes on traceless letters.
Every positive correction to their right-associated products
has at least two positive letters by considering the last
positive step. These subtractions only affect $k\le1$, since the terms
with $r=1$ have $k\le1$ and the positive orders decrease $k$. For $W=1$ there
is no remainder. At $W=0$ only invariant polynomials in
$A$ occur.

Apply (7) to the remainder, keeping the initial cost $-r$
in place of $-2$ for each homogeneous part of positive
letter count $r$. An input at level $k_0$ contributing at
$k$ uses order $k_0-k$. Hence the output cost is at most
$-2L-r+k_0-k$. Use $r\ge k_0$ for the general bound in (1)
and $r\ge k_0+1$ for the first bound. In both cases we obtain
$$
                    b_k=-2W+1-k.                              \tag{8}
$$
Here the extra unit in (8) is needed only in the first case.
Let $K$ be the highest level of the remainder.
Descend from $K$ to zero. Once the higher levels vanish,
the term at $k$ is $Q_0$-closed. If necessary separate its
individual odd counts, which are preserved by $Q_0$.
Form $f$ from its Cartan restriction as in (4).
Subtract $f^\star$. At level $k$ the remainder has zero
Cartan restriction and still satisfies (8) by (5).
Take its polynomial $Q_0$ primitive of cost $\le b_k+1$
by (3), and subtract the full $\mathbf Q$ of that primitive.
This eliminates level $k$. At level $k-j$ the new terms
have cost at most $b_k+j=b_{k-j}$ by (6) and the estimate
for $Q_j$. This proves (8) inductively and ends the
construction of the polynomial identity (1).
All loops used in the descent terminate by the two odd
counts. No inverse of $\hbar$ is required.

## The localized ring and the comparison tests

With $\ell=N$ for full matrices and $\ell=N-1$ for traceless
ones, the localized relative ring is the free supercommutative
algebra on $G$ over $\mathbb C[\hbar,T,\Delta^{-1}]$.
There are $4m\ell$ even and $4m\ell$ odd generators at
each $m\ge1$. Thus its series by $W$ over this base is
$$
              \prod_{m\ge1}\left(\frac{1+t^m}{1-t^m}
                              \right)^{4m\ell}.                \tag{9}
$$
Indeed inclusion or omission of index 1 gives a pair
of opposite parities for each $T'\subseteq\{2,3\}$ and
$|\alpha|+|T'|=m$, with $(m+1)+2m+(m-1)=4m$ choices.

For independence take the direct limit of the cochain
complex under left multiplication by $\Delta$ using
$\star$. It preserves the filtration by $k$ and induces
ordinary multiplication by $\Delta$ at each graded level.
Exactness of direct limits gives localization on cohomology
by the ring theorem. On the associated graded complex the
differential is $Q_0$, with ordinary $\Delta$ inverted.
Equations (3)–(4) identify its cohomology with the free
algebra just described, by the triangular inverse, and every
such class has a lift by marked multiplication. Hence there
are no hidden relations. Explicitly, for a proposed boundary
whose primitive starts at a higher level, subtract a lift
of that primitive's top classical class and a full boundary
removing its top exact part. Descend to the proposed relation's
level, where a nonzero polynomial relation would contradict
the invertible linear matrices in (4). There are only
finitely many levels at fixed $W$. In particular the selected
polynomials were free already before localization, since
$\Delta$ acts injectively on the formal polynomial algebra.
The **quotient** by the selected subalgebra is killed by
the power in (1). An individual class is killed by that
power if it maps to zero after localization.

There is a useful consequence at a character given by a
constant commuting scalar background with $A$ regular.
The quotient of the character ideal by its square is unchanged
by inverting $\Delta$, since its value is nonzero. Over the
Laurent series field, differentiating (4) on the diagonal
background identifies this quotient with the independent
diagonal jet directions, including those of $A$. The
matrix is triangular by positive weight with invertible
diagonal blocks. On a single generator and on the base,
these derivatives are ordinary field derivatives.
For general classes use the ring differential. The
[even-degree tests](comparison-map.md#the-exact-pairing)
and their [rotations](../../../../notes/reviews/2026-12-13-rotated-contact.md)
are biderivations, so their values on the whole quotient
are determined by these generators. The common radical is
zero in the traceless case and consists exactly of the center
directions for full matrices. In particular, no further
directions at a regular point need to be tested for sectors
invisible to all these pairings. The calculation leaves open
the singular locus $\Delta=0$ and the dynamical realization
of the pairing by a bulk amplitude.


## Exact minimum for the selected generators at $k=0$

For every $W\ge2$ consider the single graviton
$$
              \partial_x^{W-2}\operatorname{Tr}((\gamma^2)^2).
$$
It has $k=0$. Even allowing arbitrary polynomials in the
selected $T,G$ with Laurent loop coefficients requires
$W-1$ discriminant powers to represent this class. Indeed
the class has no higher level. In any selected expression
a highest positive level would give a nonzero associated
graded relation after localization, which we have excluded.
At level zero it suffices to test the ordinary Cartan formula.

Choose constants $c,r_3,\ldots,r_N$ pairwise distinct with
$2c+\sum_{i\ge3}r_i=0$. Put
$$
  R(X)=\prod_{i\ge3}(X-r_i),\qquad
  P_t(X)=((X-c)^2-t)R(X),\qquad
  A_i=\lambda_i,\qquad
  (\gamma^2)_i=\frac1{P_t'(\lambda_i)},
$$
where $\lambda_i$ are the roots of $P_t$. Take diagonal
fields with the other letters zero, and let tangent dependence
in the chosen direction replace $t$ by $t+x$.
All base generators and their derivatives are polynomial
in $t$. Lagrange interpolation, reading the coefficient of
$X^{N-1}$ for the polynomial $X^p$, gives
$$
       \sum_i\frac{\lambda_i^p}{P_t'(\lambda_i)}
                 = \mathbf 1_{p=N-1},\qquad 0\le p<N.
$$
In particular $\gamma^2$ is traceless and all the selected
generators are regular at $t=0$, including derivatives.
The discriminant has a simple zero there. Only the roots
$c\pm\sqrt t$ contribute to the pole of
$\operatorname{Tr}((\gamma^2)^2)$, and
$$
 \left.t^{W-1}\partial_t^{W-2}
        \sum_i\frac1{P_t'(\lambda_i)^2}\right|_{t=0}
    =\frac{(-1)^{W-2}(W-2)!}{2R(c)^2}\ne0 .
$$
This proves the lower bound. In this example the input
is already a single graviton outside the prescribed list.
For the subalgebra of **all** gravitons (1) gives an
upper bound only.


## Exact checks

The [replay](regular-jet.py) expands $C^2$ with all odd signs
on the two- and three-color regular slices. It checks $Q_0^2$
on every torus-balanced monomial through weights four and
three respectively. On all off-diagonal monomials in those
spaces it checks the contracting identity for the full
linear plus quadratic differential, including the inverse
root depth.

The traceless two-color test simultaneously varies the
raw jets and the independent generators. It solves the
shifted diagonal equations by the square root and reciprocal
square root series, checking (5) on 3,377 terms through
combined shift and tangent degree eight and 492 discriminant
terms. The rooted counts enumerate the cubic forests through
seven interactions and the possible distributions of root
derivatives in (6). The checks also verify (8) through weight
64, the rank-one trace cancellation on matrix units in
ranks two through twelve, and 253 exact leading poles in
those ranks through weight 24.

~~~sh
python3 -B regular-jet.py | cmp - regular-jet.json
~~~
