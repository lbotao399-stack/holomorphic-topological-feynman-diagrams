# A local current test for source selection at a fixed auxiliary size

The [stable selection theorem](frame-descent.md) asks for descent
under changes of the auxiliary frame. We now give a physical
test that also works with **one** auxiliary copy, where there is
no change of special linear frame at all. It compares the actual
unmarked D3 secondary bracket against differentiation of the
external tag by the corresponding normal vector field.

For a scalar tag, the first possible mismatch in the prescribed
ordered determinant occurs at **three colors** and **order two**
in $\hbar$. We compute it at every rank. Conversely imposing the
current identity selects the class of the product of the scalar
eigenline values. The same identity with a single elementary
frame generator extends this selection to all matrix tags at
a fixed auxiliary size. No stabilization axiom is needed in this
version of the result.

All claims concern the full matrix D3 theory. The vector fields
used in the test act through local currents of its physical
cohomology. In the bulk Laurent dictionary the higher currents
have [external operators](fourier.md). We do not identify those
operators with an unmarked gravitational interaction. In
particular covariance of the varying external background is an
additional requirement on a proposed source map.

## The current on arbitrary words in the minimum row

Use the three scalar matrices $A,B,C$, their cyclic partners
$\beta_i$, and the two odd gauge jets of the
[minimum derivative row](../perpendicular/ghost_period.md).
For an off-diagonal linear vector field $Y=z_j\partial_i$
or the quadratic field $Y=z_3^2\partial_1$ use
$$
 J_Y=\frac1\tau\sum_i\operatorname{Tr}\left(
            \beta_i\operatorname{Sym} Y_i(A,B,C)\right),
 \qquad \tau=\tfrac12 .
$$
Here $z$ denotes a triple of normal arguments and $Y_i$ are
the coefficients of the vector field. These are closed
[normal currents](fourier.md#all-normal-one-fermion-currents-on-the-brane).
The field has no divergence. With the conventions of that
calculation the matter contraction with the odd first input is
positive and the full matrix completeness factor cancels $1/\tau$.

On **every invariant polynomial** $F$ of the minimum row the
secondary bracket is the ordinary infinitesimal substitution of
$\operatorname{Sym}Y_i$ for the $i$th scalar, leaving both ghost
jets fixed. To check positive orders use the
[unmarked secondary edge count](protected.md#absolute-secondary-bracket).
At order $n>0$ the $n$ ordinary vertices after removing the
two inputs form a forest with, say, $s$ components. There are
$n+s+1$ edges still to place out of $2n+1$. Each ordinary
component has a common odd triple. Each scalar derivative uses
two of these odd generators and a ghost derivative uses three.
The current contains just one partner derivative using one odd
generator. Thus each component permits at most one spoke with
one extra possible spoke in the component consuming the partner.
A direct input edge also requires that partner, so the total
capacity remains $s+1$. This proves the vanishing. At order zero
the inverse matter pairing gives exactly the substitution, slot
by slot, including all products of traces.

In Wick coordinates $W$ write $a_l=(\lambda_l,b_l,c_l)$ for the
three scalar variables of color $l$. Then
$$
 W(\{J_Y,F\}_{\mathcal I})=
      \sum_{l=1}^N\sum_{i=1}^3
                  Y_i(a_l)\partial_{(a_l)_i} W(F).             \tag{1}
$$
Indeed each of the substitutions integrates to a shear of one
scalar by a polynomial of a second. Diagonalize that second
scalar in the Wick formula by a cyclic permutation. The shear
changes only diagonal entries and leaves the off-diagonal
covariances fixed. Differentiating proves (1). This also checks
explicitly that the stated action on this row is well defined
on classes.

## Exact difference for one auxiliary copy

Write $f(z)=m(-z)$ for the displaced scalar tag and $Z(f)$
for its ordered determinant. Let $\mu$ be constant and use
$$
      f=\mu+z_1 z_2,\qquad Y=z_3^2\partial_1,\qquad
      f+tYf=\mu+z_1 z_2+t z_2 z_3^2 .
$$
The [strict weight criterion](../perpendicular/all_tags.md#local-loop-terms-and-convex-separation)
holds throughout this family with weights $(2,1,1)$.
The highest tag weight is three and the sum of the weights is
four. Thus the prescribed source is fixed without extra local
loop terms. At $t=0$ write
$$
       H=\mu I+(AB+BA)/2.
$$
The bracket on the mass entry gives $(C^2B+BC^2)/2$.
The tag derivative instead gives $(C^2B+CBC+BC^2)/3$.
Consequently
$$
 \{J_Y,Z(f)\}_{\mathcal I}
 -\left.\frac{d}{dt}Z(f+tYf)\right|_{t=0}
   = \operatorname{Tr}(\operatorname{adj}(H)D),
 \qquad D=\frac16[C,[C,B]].                                  \tag{2}
$$

For odd variables $x_i,y_i$ set $M_{ij}=(x_i-x_j)(y_i-y_j)$.
For $|S|=3$ put $M_S=M_{ij}M_{ik}$ for any ordering $i,j,k$
of its elements. The full Wick value of (2) is
$$
 \boxed{\displaystyle
  \frac{2\hbar^2}{3}
  \sum_{|S|=3}
  M_S \left(\sum_{i\in S} b_i\right)
             \prod_{j\notin S}(\mu+\lambda_j b_j).}             \tag{3}
$$

For the proof take the term linear in a parameter multiplying
$D$ in $\det(H+tD)$ and apply the
[connected block argument](../perpendicular/mass_period.md#component-size-and-covariance).
Blocks without $D$ are singletons by the scalar quadratic
formula, since the determinant of the quadratic part of $f$
is zero. A block of $s$ labels containing $D$ has at most $2s+1$
scalar letters. Each of its $s-1$ Wick pairs lowers scalar degree
by three. Since the connected values are polynomial, $s\le4$.
Transposing the color matrices transposes both $H,D$ and
reverses all covariances. Thus only even orders occur, also on
each connected block by partition inversion. The singleton
with $D$ vanishes and it remains to compute a triple.

Make $C$ diagonal. Write $d_{ij}=c_i-c_j$. Then
$$
 D_{ij}=d_{ij}^2 B_{ij}/6,\qquad
 \langle A_{ij}B_{ji}\rangle=2\hbar M_{ij}/d_{ij}\quad(i\ne j).
$$
Both $A$ letters must be off diagonal. The other two
off-diagonal entries are the $B$ in $D$ and one $B$ from $H$.
A diagonal quadratic entry of $H$ would either pair internally,
giving zero by symmetrization, or repeat a Wick edge. Thus the
permutation of the three labels is a three-cycle. For distinct
$i,j,k$, take the two-step term from $H_{ij}$, the one-step
term from $H_{jk}$ and $D_{ki}$. The only pairing uses
$$
       \tfrac12 A_{ik}B_{kj},\qquad
       \tfrac12(b_j+b_k)A_{jk},\qquad
       \tfrac16 d_{ki}^2 B_{ki}.
$$
Their contribution is
$\hbar^2 M_S(b_j+b_k)d_{ik}/(6d_{jk})$.
Reversing the cycle and the entries gives the other placement of
$D$ with the same value. For fixed $i$ the two orders of $j,k$
give $d_{ik}/d_{jk}+d_{ij}/d_{kj}=1$. Summing over $i$ now
gives $2\hbar^2 M_S\sum_{i\in S} b_i/3$ as claimed.

For example at $\mu=0$ and $\lambda_i=b_i=1$ the coefficient
of $x_1 y_1 x_2 y_2$ is $2(N-2)\hbar^2$ for $N\ge2$.
The measurement detects an absolute cohomology class by
[the boundary test](../perpendicular/ghost_period.md#why-an-absolute-primitive-cannot-kill-these-classes).
For any symmetrized scalar tag, transposition gives no odd
orders, and there are at most $N-1$ Wick pairs. At $N\le2$
the ordered determinant therefore has only the ordinary
diagonal class, which satisfies the substitution identity.
At arbitrary $N$ any order-zero response also agrees. These
facts give the sharp rank and order statements.

## Selection at fixed size

Fix $N,k$. Let $P(z)=m(-z)^{\mathsf T}$ for a polynomial
matrix tag. Suppose $\mathcal Z(P)$ takes values in the relative
minimum row of cohomology and depends polynomially on the tag
coefficients at each bounded degree. Assume the following.

* For $P=\operatorname{diag}(c+z_1,1,\ldots,1)$ with $c$
  constant, take the class of the prescribed determinant.
* For the six linear fields and one quadratic field above impose
  the identity
  $$
    \{J_Y,\mathcal Z(P)\}_{\mathcal I}
       =\left.\frac{d}{dt}\mathcal Z(P+tYP)\right|_{t=0},
                                                               \tag{4}
  $$
  using the ordinary derivative entrywise on $P$.
* Only if $k\ge2$, impose invariance under left multiplication
  by constant special linear matrices and by $I+z_1 E_{12}$.

**Theorem.** The unique assignment has
$$
                  W(\mathcal Z(P))=\prod_{i=1}^N \det P(a_i).
                                                               \tag{5}
$$
A cycle representing it is the [symmetrized cycle expression](frame-descent.md#selected-class).
In particular (3) excludes identifying the frozen scalar answer
with this current-covariant selection for $N\ge3$.

**Proof.** Existence follows by (1) and ordinary differentiation
of (5). For uniqueness let $\phi_t$ be the flow of one of the
seven fields. Applying (4) along $P\circ\phi_t$ gives
$$
 W(\mathcal Z(P\circ\phi_t))(a_1,\ldots,a_N)
   =W(\mathcal Z(P))(\phi_t(a_1),\ldots,\phi_t(a_N)).
$$
Indeed evaluating the left side at $\phi_{-t}(a_i)$ gives
derivative zero by (1), with all odd variables unchanged.
Each of these flows is a polynomial shear.

The linear flows generate the special linear group by elementary
elimination. They conjugate the quadratic flow to each shear
$z\mapsto z+v\ell(z)^2$ with $\ell(v)=0$. For nonzero $v,\ell$
one can send $v$ to the first coordinate vector with third row
$\ell$, scaling the other row for determinant one. Inductively
the available substitutions include the same shears in every
degree $d\ge2$. Indeed, writing the scalar arguments temporarily
as $x,y,z$, polarization in $x,z$ gives
$y\mapsto y+z x^{d-1}$ from the degree-$d$ shears. Conjugating
by $z\mapsto z+x^2$ and subtracting the original displacement
gives $y\mapsto y+x^{d+1}$. Linear conjugation finishes the
induction. In particular this whole group acts by the displayed
substitution identity.

First take $P=\operatorname{diag}(f,1,\ldots,1)$.
The answer is known on every affine $f$ by the linear flows
and polynomiality, including when the linear part vanishes.
For a polynomial $f$ with nonzero linear part $\alpha$, fix
$n\ge1$. Starting from $f(0)+\alpha$, compose with the
available shears to match $f$ through degree $n$. If the
next degree is $d$, the shear with displacement $v\ell^d$
changes that component by $\alpha(v)\ell^d$. Every $\ell$
not proportional to $\alpha$ allows arbitrary $\alpha(v)$
under $\ell(v)=0$. Their powers span by polynomial continuation
and polarization. Each step preserves lower degrees.

Write $f_*$ for the resulting polynomial. Formula (5) holds for
$f_*$ and also for $f_*(s z)$ at every nonzero scalar $s$.
Indeed the latter starts with a scaled affine input and conjugates
each shear by the dilation, leaving an allowed shear. Since
$f_*(s z)$ and $f(s z)$ agree modulo $s^{n+1}$, the same holds
for their assigned values by polynomiality. The identity (5)
for $f(s z)$ follows through order $n$ for every $n$, hence
exactly. Evaluate at $s=1$. For vanishing linear part use
polynomial continuation from $f+t z_1$.

For $k\ge2$ conjugating the given frame identity by the coordinate
flows gives invariance under $I+q E_{12}$ when $q$ is the first
component of such a coordinate change. Indeed precompose the
input by the inverse change, apply the frame identity and compose
back. Subtracting $z_1$ from $z_1+z_2^d$ by elementary matrix
multiplication, then using all linear changes and polarization,
gives every polynomial $q$. Constant special linear conjugations
give all other elementary positions. This argument works for
$k=2$ without an extra auxiliary label.

Finally compare $P_t=I+t(P-I)$ with
$D_t=\operatorname{diag}(\det P_t,1,\ldots,1)$ modulo $t^{n+1}$.
The matrix $D_t P_t^{-1}$ is special linear and is the identity
modulo $t$. Hence it is a product of elementary matrices by the
[unit-pivot calculation](frame-descent.md#one-sided-comparison).
The polynomial frame identity holds over the truncated coefficients
by polynomial extension. Thus the two assignments agree through
every order on $P_t$, which proves (5) by setting $t=1$.

This derivation does not need a change of auxiliary size, an
assumption on tag products or the covariance of any unmarked
bulk vertex. It separates the proven D3 action (1) from the extra
condition (4) on the transformation law of the source.

## Verification

The [replay](current-descent.py) evaluates the two determinant
derivatives separately on all oriented Wick forests through five
colors. Each differentiation replaces one row of the determinant.
With diagonal $C$ the replacement row has at most one off-diagonal
letter per term, and all other rows have at most two. Thus the
[even interpolation](../perpendicular/mass_period.md#exact-checks)
has degree at most $N-1$ in the squared variable. There are
160,770 determinant evaluations. The complete exterior answer
on the bracket side equals ordinary differentiation in (1), and
the difference agrees with (3). The program also verifies the
shear commutator through degree thirteen. Compare the
[record](current-descent.json) in this directory.

~~~sh
python3 -B current-descent.py | cmp - current-descent.json
~~~
