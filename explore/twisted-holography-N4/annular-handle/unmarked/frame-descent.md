# The unique stable source compatible with auxiliary frame changes

The [elementary frame calculation](auxiliary-frame.md) detects
an obstruction to using the specified ordered mass for an
auxiliary complex without remembering its frame. Here we solve
the converse problem. Keep the response to separated affine
diagonal tags and demand descent under changes of frame.
These requirements select a unique class at **every** polynomial
matrix tag, including singular ones. We give the exact correction
to the ordered determinant that attains this class on the D3
complex. The result is conditional on the naturality requirements
below. It does not derive them by integrating dynamical auxiliary
fields.

## Data and conditions

Use the full D3 matrix algebra of fixed color size $N\ge1$ and
the Taylor supercharge with the normalizations of the
[minimum derivative computation](../perpendicular/ghost_period.md).
As before $P(z)=m(-z)^{\mathsf T}$ is the polynomial matrix after
displacement and transpose, and $f(z)=\det P(z)$. An assignment
gives a physical cohomology class $Z_k(P)$ for each positive
auxiliary size $k$. One may take either relative or absolute
cohomology. Assume the following.

1. On each space of matrices of bounded polynomial degree, the
   class depends polynomially on their coefficients. In a completed
   space this is required coordinate by coordinate.
2. Adjoining a constant unit summand changes nothing,
   $Z_{k+1}(P\oplus 1)=Z_k(P)$.
3. Left multiplication by $I+\ell(z) E_{ij}$ changes nothing
   for $i\ne j$ and any affine $\ell$. This is a change of
   auxiliary frame on the odd side in the original convention.
   It suffices to allow constant elementary changes and changes
   linear in a single coordinate.
4. For diagonal matrices of affine polynomials the answer is the
   class of the [ordered determinant](../perpendicular/all_tags.md).

These are conditions on integrated classes. In particular the second
test inserts just one trivial pair and requires no rule for combining
two general sources. There is no hypothesis that the answer lies
in the minimum derivative row. Condition 1 holds for the prescribed
point expansion at fixed tag order. After setting the even endpoints
to zero each term uses equally many tags and endpoint pairs by
the [auxiliary characters](../perpendicular/finite_tags.md#a-finite-rank-bound-including-the-antifields).
The mixed integral requires exactly $kN$ pairs, giving polynomial
degree $kN$ in the tag coefficients for the normalized finite
endpoint prescription. The theorem itself requires no specified
polynomial bound.

## Selected class

For a scalar polynomial $g$ let $\operatorname{Sym}(g)$ replace
each monomial by the average over all orders of the three scalar
matrices $A,B,C$ with those multiplicities. Let $[v^N]$ extract
the indicated power of a scalar parameter. The answer is the class
of the following D3 cycle.
$$
 \mathcal D_N(f)=[v^N]\exp\left(
       \sum_{j=1}^{N}\frac{(-1)^{j-1}v^j}{j}
         \operatorname{Tr}\big(\operatorname{Sym}(f^j)\big)\right).  \tag{1}
$$
Here $f^j$ is taken in the commuting polynomial ring **before**
symmetrization. Equivalently take the sum over permutations of
$N$ objects, weight by their signs divided by $N!$, and take one
trace of the indicated power for each cycle length.

Indeed these scalar invariants are cycles since positive fans
cannot act on products of scalar letters, and the classical action
is a simultaneous conjugation. The
[relative product and symmetrization theorem](../perpendicular/ghost_period.md#products-on-this-row)
takes (1) in Wick coordinates to
$$
 [v^N]\prod_{i=1}^N (1+v f(a_i))=\prod_{i=1}^N f(a_i),             \tag{2}
$$
where $a_i$ are the three scalar variables at color $i$.
The product statement is used only in this row. Formula (1) obeys
the first three requirements directly. For diagonal affine entries
the ordered determinant factors into ordinary determinants of
individual affine linear forms of $A,B,C$. Each trace of a power
of one such form is already the symmetrized trace. Its determinant
therefore gives the product of its ordinary eigenline values by
the same computation as (2). This verifies the last requirement
first in the relative row and hence also absolutely. Thus (1)
gives an assignment.

## Proof of uniqueness

Fix $P$ and let $P_t=I+t(P-I)$. We compare the given assignment
to (1) modulo $t^{n+1}$ for each integer $n\ge1$. This is a
polynomial calculation. In particular there is no assumption that
the original $P$ is invertible.

### Reduction to elementary polynomial changes

After adjoining enough unit summands we have size at least three.
For distinct indices $i,l,j$ write $e_{ij}(a)=I+aE_{ij}$. The
identities
$$
 e_{ij}(a+b)=e_{ij}(a)e_{ij}(b),\qquad
 e_{il}(a)e_{lj}(b)e_{il}(-a)e_{lj}(-b)=e_{ij}(ab)
$$
give invariance under elementary matrices with arbitrary polynomial
entry. For a scalar parameter $s$ we can also use entries and
background matrices with coefficients in $\mathbb C[s]/(s^q)$
for any $q$. Choose polynomial representatives, apply the original
identity at each complex $s$, and reduce the resulting polynomial
identity modulo $s^q$. The result is independent of the
representatives by condition 1. All entries in each such argument
have bounded degree.

### Splitting the scalar determinant to finite order

Write $D$ for the highest normal degree of an entry of $P$.
Starting with $1$, approximate $\det P_t$ by a product.
If it already agrees through order $j-1$, decompose the difference
in order $j$ into a constant and terms
$\gamma\ell(z)^d$ with $\ell$ homogeneous linear and $1\le d\le jD$.
Indeed the determinant coefficient at order $j$ has degree at
most $jD$, as does every product coefficient constructed so far.
Powers of linear forms span degree $d$ by polarization. Multiply
the current approximation by the constant factor
$1+t^j\gamma_0$, and by each
$1+t^j\gamma\ell(z)^d$. This matches order $j$, retaining
the degree bound and all earlier orders. Repeat through $j=n$.

Choose $L$ divisible by the positive exponents $d$ used, or $L=1$
if none occur. With $t=s^L$, each nonconstant factor splits over
the complex numbers into affine entries by
$$
 1+\gamma t^j\ell(z)^d
   =\prod_{\zeta^d=1}
         \left(1-\zeta\eta s^{Lj/d}\ell(z)\right),\qquad
                     \eta^d=-\gamma .
$$
The constant factors are already affine. Put all entries on a
diagonal matrix $H_s$. They are all one at $s=0$. Enlarge both
$H_s$ and $P_{s^L}$ by unit summands to the same size at least
three. Their determinants agree modulo $s^{L(n+1)}$.

### One-sided comparison

Over the ring $\mathbb C[s,z_1,z_2,z_3]/(s^{L(n+1)})$ the
enlarged $P_{s^L}$ is invertible by the finite geometric series.
Then $H_s P_{s^L}^{-1}$ is special linear and equals the identity
modulo $s$. Every leading principal minor is a unit. Elementary
row operations eliminate its off-diagonal entries since every
successive pivot has constant term one in $s$. The remaining
diagonal units have product one and can be reduced in pairs.
Explicitly
$$
 J(a)=e_{12}(a)e_{21}(-a^{-1})e_{12}(a),\qquad
             J(a)J(-1)=\operatorname{diag}(a,a^{-1})
$$
on the indicated two positions. Hence the entire change is a
product of the allowed elementary matrices.

The assignment agrees with (1) on $H_s$ by calibration and the
polynomial extension to truncated coefficients. Both assignments
are invariant under the change just proved and under adjoining
units. They agree on $P_{s^L}$ modulo $s^{L(n+1)}$, equivalently
on $P_t$ modulo $t^{n+1}$. Since $n$ was arbitrary, equality on
$P$ follows by polynomiality and evaluation at $t=1$.

There is a finite bound if the assignment at the original size
has degree at most $kN$ in its entries. It suffices to take
$n=kN$, since (1) also has this bound. No comparison needs size
larger than
$$
        \max\left(3,k,\sum_{j=1}^n
                  \left[1+3\binom{jD+3}{4}\right]\right).
$$
Use at most $\binom{d+2}{2}$ powers for a homogeneous part of
degree $d$, with $d$ affine factors each, and one constant per
step. The sum of $d\binom{d+2}{2}$ for $1\le d\le jD$ is
$3\binom{jD+3}{4}$.

## Keeping the original classical representative

There is also a representative for the selected class which
agrees as a polynomial with the original ordered determinant
in order zero. Write $T(P)$ for the determinant after entrywise
symmetrization of $P$, and $W$ for the Wick evaluation. Write
$$
                 W(T(P))=\prod_i f(a_i)
                             +\sum_{r=1}^{N-1}\hbar^r B_r.
$$
The coefficients $B_r$ are simultaneous permutation invariants
on the three scalar and two odd diagonal variables per color.
They are polynomials by the minimum-row theorem. The upper
limit follows from the [forest bound](../../../../notes/reviews/2026-12-13-ghost-period.md#maximum-order-and-an-all-rank-coefficient).
Take a linear lift $J$ of these polynomials to products of graded
symmetrized traces. Explicitly express each distinct-label sum
by inclusion and exclusion on equalities of labels. Each term
is a product of single-label power sums with the ordering sign
of its odd entries. Lift each power sum by its graded symmetrized
trace. Since $WJ$ is the identity, the cycle
$$
                      T(P)-\sum_{r=1}^{N-1}\hbar^r J(B_r)        \tag{3}
$$
has class (1), and the displayed correction has no classical
term. Different lifts give cohomologous cycles.

For instance the [based elementary change](auxiliary-frame.md#an-elementary-change-of-frame)
has $f=1$. Define the invariant
$G=N\operatorname{Tr}(XY)-\operatorname{Tr}(X)\operatorname{Tr}(Y)$
using the two odd jet matrices. The exact correction to add
to $\det(I+u B[C,A]/2)$ can be chosen as
$$
 -\sum_{r=1}^{N-1}\frac{2N}{2N-r}\binom{2N-r}{r}
                      \left(\frac{u\hbar G}{N}\right)^r .
$$
This follows by the [path calculation](../perpendicular/unit_period.md#two-matrices-with-maximal-surviving-order)
since $G/N$ gives the centered diagonal ghost bilinear.
The derivative of the corrected source at zero is precisely
$Q\operatorname{Tr}(\beta_2 B)/2$ by the
[absolute calculation](auxiliary-frame.md#direct-measurement-in-the-absolute-d3-complex).

The same selection criterion already constrains a scalar quadratic
$f(z)=z_1^2+z_2^2+z_3^2$. In the [three-color calculation](../perpendicular/mass_period.md#scalar-quadratic)
the ordered answer differs from (2) by $8\hbar^2 M_{12}M_{13}$,
where $M_{ij}=(x_i-x_j)(y_i-y_j)$ on diagonal odd variables.
The prescribed quadratic-tag rule fixes that ordered answer.
Thus even at size one the calibration on separated affine
blocks, when extended across all sizes by the stated naturality
conditions, need not agree with the frozen transfer.

Formula (3) is an explicit correction **on the D3 algebra**.
It supplies no missing local vertex in the frozen model. The
selection proof requires the elementary frame and stabilization
conditions as additional input. It leaves open their physical
implementation by an interacting bulk prescription.

## Exact checks

The [program](frame-descent.py) verifies the elementary multiplication
and diagonal identities, the root factorizations through exponent
sixteen and the signed cycle recursion on diagonal polynomials
through twelve colors. For four matrices it performs the finite
scalar factorization, maintaining the full polynomial in three
variables at every order. It uses the degree-$d$ powers of
$i z_1+j z_2+z_3$ for $i,j\ge0$, $i+j\le d$, which form a basis.
Indeed the coefficient matrix is bivariate interpolation on that
grid times nonzero multinomial coefficients. Products of falling
factorials in the two variables give a triangular evaluation
matrix with nonzero diagonal. The program checks the reconstruction
after each step. Reproduce the [record](frame-descent.json) in this
directory.

~~~sh
python3 -B frame-descent.py | cmp - frame-descent.json
~~~
