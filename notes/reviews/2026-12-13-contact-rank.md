# Exact ordered trace lengths at two colors and at high rank

We use the [ordered characters](../../explore/twisted-holography-N4/annular-handle/unmarked/ordered-character.md).
One slot is one exponential of $dC$ with its own point and
direction. Arbitrary powers at that same argument count only
once. We ask for the minimum number of slots in a trace needed
to determine $Q_n$ on ordinary products of single gravitons.
Products of any number of traces are allowed. We obtain the
following exact values at nonzero coupling.

| Colors | Loop order | Minimum length |
|---|---|---|
| $N=2$ | odd $n\ge1$ | 2 |
| $N=2$ | even $n\ge2$ | 3 |
| $N\ge n+2$ | every $n\ge1$ | $n+3$ |

The first and third rows at $n=1$ in particular cover all
interacting ranks. We allow evaluations in finite exterior
algebras, including nilpotents in the even component fields.
The lower bounds use pairs of configurations with identical
shorter data. No polynomial assumption on how the data are
combined is needed for these pairs. Our rank $n+2$ proof uses
**one diagonal matrix unit placed at two different vertices**
of the same cycle. The shorter traces can have nonzero values.

## Normalization and inputs

Use [the input components and displacements](../../explore/twisted-holography-N4/annular-handle/unmarked/ordered-character.md#exact-response-on-ordinary-products)
with $m=n+1$. For clarity, use $G=\operatorname{Tr}((\gamma^1)^2)/2$,
$J_1=\operatorname{Tr}(\beta_1\gamma^1-\beta_2\gamma^2)$,
$J_i=\operatorname{Tr}(\beta_i\gamma^1)$ for $i=2,3$, and
$K=\operatorname{Tr}(b'\gamma^1+\beta_3\beta_2)$ with
$b'=b/(\mathrm ig)$. At order one take $G,J_1$, and otherwise
take $J_1,J_2,J_3$ followed by $n-2$ copies of $K$. Give the
factors independent tangent positions and use their Taylor
coefficients as inputs. Put $\tau=1/2$. In the following
evaluations set
$$
 C=\mathrm ig\left(\xi\int_0^x U(t)\,dt+\eta\int_0^y V(t)\,dt\right)
           +\theta_1 S(x,y),
$$
where $\xi,\eta$ are independent odd constants. Denote the
scalar values at the input positions by $W_j$. Write $P,Q$
for the first endpoint's $x$ and the second endpoint's $y$
given by the [fan rule](../../sources/LLC_main.tex#L2612)
with the inputs in path order $\sigma$. For any matrix $A$
put $\operatorname{ad}_A Z=[A,Z]$.

In units of $g^2\tau^n\xi\eta/(32\pi^2)^n$ the answer is
$$
 (-1)^{n+1}\sum_{\sigma\in S_m}
  \int\operatorname{Tr}\left(
     U^{(n-1)}(P)\operatorname{ad}_{W_{\sigma(1)}}\cdots
       \operatorname{ad}_{W_{\sigma(m)}} V^{(n-1)}(Q)
                        \right)d\mu_n .                         \tag{1}
$$
Here $\mu_n$ is the positive measure inside the
[fan formula](../../sources/LLC_main.tex#L3972) of mass
$1/((n!)^2(n+1)!)$. To check the sign, follow the commutators
first from $U$ to $V$. The chain contributes
$\mathrm i^{-m}\tau^{m-1}$ times that trace. Moving the $m$
commutators across the pairing gives $(-1)^m$, canceled by
the $m$ variational signs in input order. The ghost factor
$-g^2$ gives the additional minus. Reversing the endpoints
gives $(-1)^m$ from the spin and odd factors and the same
sign from the color reversal. The two orientations therefore
give (1) after the path reversal divisor. The computation below
integrates each orientation separately.

The ordered-character upper bound of $m+2$ slots holds because
two hits on the same single graviton leave at least four factors
in just three common odd differences. Integrating a single hit
on a graviton by parts puts the derivative on its test, by the
square-zero odd directional derivative. Each such hit therefore
uses one ordered slot. Each endpoint uses one more. This argument
also allows arbitrary higher powers in an input trace.

## Two colors

For $N=2$ the traceless part of any positive power of an even
matrix is a scalar times its traceless part by the characteristic
equation. The scalar uses only the one-slot data. Every central
matrix in the nested color chain gives zero. In Pauli coordinates
the remaining $m$ commutators are alternating tensors in three
indices. Contracting two adjacent alternating tensors replaces
them by a difference of products of pairings. For even $m$ only
pairings remain, for odd $m$ one triple product remains as well.
They are measured by two and three ordered slots, respectively,
using independent directions and subtracting the center. Test
derivatives and coefficient extractions can be taken afterwards.

Take $t_1,t_2,t_3$ to be Pauli matrices divided by two.
For odd $n$, use
$$
     U(x)=\frac{x^{n-1}}{(n-1)!}t_3,\quad
     V(y)=\frac{y^{n-1}}{(n-1)!}t_3,\quad
     S(x,y)=t_1\cos x+t_2\sin x .
$$
Compare with constant $S=t_1$. All single-slot data agree.
Indeed the square trace of $dC$ uses the same unit norm,
$S\cdot S'=0$ and orthogonality to $t_3$, while the square of
the part with $\theta_1$ vanishes. The characteristic equation
gives every higher trace. Place one input at $(t,0)$ and the
others at the origin. On $t_3$ every adjacent pair of adjoint
actions gives the component dot product of the two planar
vectors times $t_3$. Thus in (1) every permutation gives the
same trace $\tau\cos t$, instead of $\tau$. The total is
$\tau\cos t/(n!)^2$ instead of $\tau/(n!)^2$. The second
Taylor derivative already separates them.

For even $n$ use the same scalar powers in $U,V$ with colors
$t_1,t_2$ respectively and $S=t_3$. Compare the simultaneous
transpose. Every trace of at most two even exponentials is
fixed by cyclicity, but $\operatorname{ad}_{t_3}^{m} t_2=-\mathrm i t_1$
and (1) gives $\mathrm i\tau/(n!)^2$. Under transpose this
value changes sign because $m$ is odd. This proves both
two-color lower bounds.

## Three colors at one loop

Use the [two pencil choices](../../explore/twisted-holography-N4/annular-handle/unmarked/character-contact.md#a-constant-pencil-at-three-or-more-colors)
$$
  A=\operatorname{diag}(-1,0,1),\qquad
  B=E_{13}+E_{31}\quad\text{or}\quad
    E_{12}+E_{23}+(E_{21}+E_{32})/2 .
$$
Let $R(t),T(t)$ be cubics in $t$ with all eight coefficients
independent odd generators. Put $a(t)=R(t)T(t)$ and specialize
$$
  \gamma^1=\gamma^2=a(x)A,\qquad
  c=\left(\xi\int_0^x a(t)\,dt+\eta y a(x)\right)B
$$
with all other components zero. The square of $dC$ vanishes
because $a^2=aa'=0$ and every $a'$ term has the same odd
tangent parameter $dx$. Thus all traces through three
slots agree since every word of length at most three in
$A,B$ has matching trace. Indeed for two letters such words
are determined by symmetrization and cyclic rotation.

Here use the input $\operatorname{Tr}((\gamma^1)^2)$ at
$(1,0)$ and $\operatorname{Tr}(\gamma^2\beta_1)$ at the
origin. The two differentiated ghosts in the cross term use
only $a(P),a(Q)$ on the $x$ axis. The product
$a(1)a(P)a(0)a(Q)$ equals the squared Vandermonde at
$1,P,0,Q$ times the exterior volume in coefficient order,
first $R$ then $T$. In the two input orders the displaced
triangles cover the unit square. Relative to the constant
pencil test the additional factor is therefore
$$
   \int_0^1\!\int_0^1
       P^2(1-P)^2Q^2(1-Q)^2(P-Q)^2\,dP\,dQ=\frac1{12600}.
$$
In units of $g^2\xi\eta/(64\pi^2)$ times that exterior volume
the difference is $(16-4)/12600=1/1050$. This proves the
four-slot lower bound. Simultaneous transpose alone would
not distinguish these first-order contacts.

## Moving a diagonal entry for $n\ge2$

Use $n+2$ colors. Put the successive matrix units of one
directed cycle, including the unit closing it, on the labels
$$
           U,\ L,\ V,\ R_1,\dots,R_{n-1}.
$$
For example $U=E_{12}$ and $L=E_{23}$. Introduce a single
extra scalar label $T$ whose matrix is the diagonal unit at
one vertex. There are two choices.

1. Insert $T$ immediately before $V$ in the cycle.
2. At $n=2$ insert $T$ immediately after $V$. At $n\ge3$
   insert $T$ immediately after $R_1$.

In each case insert means to take the diagonal unit at the
corresponding common vertex. For the centered convention subtract
$I/(n+2)$ from that unit. We first work with the original unit.

### Scalar coefficients

The scalar input labels are $L,T,R_1,\ldots,R_{n-1}$. At
$n=2$ give these the positions $(0,1),(1,0),(0,-1)$ respectively.
At $n\ge3$ give them distinct nonnegative integral $x$ coordinates
in the order $L,R_1,T,R_2,\ldots,R_{n-1}$ starting from zero.
Set all $y$ to zero except $y_{R_2}=1$ at $n=3$. The argument
$w=x+2y$ separates the positions. Multiply each scalar matrix
by its Lagrange polynomial in $w$ for those nodes and sum the
resulting profiles to form $S$. Use the same product of inputs
as in (1), choosing one position per scalar label.

Use the following additional factors in the matrix profiles
before interpolation and before integrating $U,V$.

* Give each label a private square-zero even factor made of two
  new odd generators. This kills any repetition of a label.
* On each scalar include the same $D(w)$, the product of two
  polynomials of degree $m-1$ with independent odd coefficients
  as in the three-color case. Their product over the $m$ positions
  is a nonzero signed squared Vandermonde times the coefficient
  volume.
* Link $U$ to $L,R_{n-1}$ using the coordinate $x$, and link
  $V$ to $L,T,R_1$ using $y$. For each link use a private
  independent odd pair $\alpha,\beta$. Put the factor
  $\alpha-z\beta$ on both members of the link, where $z$ is
  the selected coordinate at the respective argument.
  Multiply any profile of odd parity by one further private
  odd variable to make the full profile even.
* Additionally multiply $U(x)$ by $x^{\max(n-3,0)}$ and $V(y)$
  by $y^{\max(n-4,0)}$.

All choices other than the location of the diagonal unit agree
in the two configurations. For definiteness define $\Omega$ by
multiplying the scalar weights at all the chosen positions
with the two endpoint weights at $P,Q$ before taking derivatives
and extracting the leading coefficient in both $P$ and $Q$.
It includes the signed squared Vandermonde. It is nonzero, since
each link contributes
$(\alpha-P\beta)(\alpha-x_i\beta)=(P-x_i)\alpha\beta$ or the
corresponding $Q$ factor, up to exterior ordering. In particular
the entire weight is $\Omega$ times
$$
 P^{\max(n-3,0)}(P-x_L)(P-x_{R_{n-1}})
 \ Q^{\max(n-4,0)}(Q-y_L)(Q-y_T)(Q-y_{R_1}).                  \tag{2}
$$
Differentiating this independent-point identity gives the
endpoint derivative factors in (1).

### Equality of shorter data

Any word with nonzero trace and no repeated label is either
the singleton $T$, the full original cycle, or the cycle with
$T$ inserted at its chosen location, up to cyclic rotation.
Only the last type can distinguish the two configurations.
In fewer than $n+3$ slots such a term necessarily includes
two successive letters of the same exponential. A scalar pair
in the same slot vanishes by $D^2=DD'=0$ and $\theta_1^2=0$.
For a pair touching $U$ the scalar must be $L$ or $R_{n-1}$.
The common odd factor on their link kills the product at
coincidence. A derivative on that factor in the scalar would
carry $dx$, duplicating the endpoint $dx$, hence also vanishes.
The argument at $V$ uses its three links and $dy$ instead.
The two endpoints are never adjacent. This proves equality at
all arguments, including all Taylor coefficients. Subtracting
the common scalar identity part at $T$ merely multiplies the
exponentials by matching central factors. That subtraction
also contributes zero to the adjoint actions in (1).

### The unequal contacts

For $n\ge4$ the two derivatives of order $n-1$ in (2) give
$((n-1)!)^2$. In the commutator expansion let $b$ be the
number of scalars after $V$ and before $U$. The left actions
must reproduce the order before $V$, the right actions the
reverse of the order after $V$. The sign is $(-1)^b$ and
there are $\binom{m}{b}$ interleavings. We have $b=n-1$ and
$b=n$ in the two cases. Hence the difference of (1) after
factoring out $\Omega$ is
$$
    \frac{((n-1)!)^2}{(n!)^2(n+1)!}
           \left(\binom{n+1}2+\binom{n+1}1\right)
      =\frac{n+2}{2n^2 n!}.
$$

At $n=3$ the endpoint factor becomes $12Q$. The only input
with nonzero $y$ is $R_2$. It is the first of the $b$ right
actions in path order. The mean coefficient of the $j$th
path input in $Q$ is $2j/((n+1)(n+2))$, directly by integrating
the product formula for the second endpoint, with
$\mathbb E r_{2k}=2/(k+2)$ for $k<n$ and
$\mathbb E r_{2n}=n/(n+2)$. The possible positions for $R_2$
sum to $10$ over the six interleavings at $b=2$ and to $5$
over the four at $b=3$. The difference is
$12(10+5)/(10\cdot864)=1/48$.

At $n=2$ the endpoint factor becomes $2P(3Q^2-1)$. With $l,r$
the [two endpoint weight vectors](../../explore/twisted-holography-N4/annular-handle/unmarked/ordered-character.md#the-three-moment-calculations)
and $j$ the path position of $T$, the factor is
$2l_j(3(r_i-r_k)^2-1)$ where $i,k$ are the other positions.
All three choices of $j$ give the same integral $-1/90$.
For example expand in $a,b,c,d$ and use
$$
 \int a^i b^j c^k d^l\,d\mu_2
       =\frac{k!(l+1)!}{(i+2)(j+2)(k+l+3)!}.
$$
There are three interleavings of each sign. Including the
common sign of (1) the difference is $-1/15$.
All contacts thus separate the two configurations. Embedding
the centered matrices in larger rank adds only a constant
to every exponential trace and leaves (1) unchanged.

## Reproduction and cross-checks

The [program](2026-12-13-contact-rank.py) checks both path
orientations independently, expanding polynomial endpoint
translations in all fan variables for $n=2,3$. It uses matrix
unit commutators with all permutations through $n=6$, and a
separate recursion on the remaining input set through $n=14$.
It checks all cyclic words without repetition through $n=5$,
the Pauli responses through order twelve and the three-color
Vandermonde integral. For the original block-cycle check of
the ordered-character proof, the one-loop triangles give
$1/36$ before the commutator sign, and the two-loop orders
$123,132,312$ give $1/135,1/270,1/135$ respectively. At higher
orders its two endpoint derivatives give $((n-1)!)^2$ and
there are $m$ contributing permutations of negative sign.
These recover its three stated coefficients with the same
normalization as (1).

~~~sh
python3 -B 2026-12-13-contact-rank.py | cmp - 2026-12-13-contact-rank.json
~~~
