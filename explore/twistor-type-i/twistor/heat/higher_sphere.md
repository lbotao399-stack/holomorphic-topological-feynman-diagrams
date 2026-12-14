# A five-vector test for every higher topology degree

This calculation solves a local consistency problem that arises
when grading by topology. It uses just the leading action on
weighted fields. In particular we cannot use the closed response
to two gauge flags in the [flat proof by string order](../../../physics/anomalies/ks-exchange/transverse.md#consequences-by-number-of-external-vectors).
That response raises topology degree. The pure vector test below
operates at the same topology degree as the obstruction.

## Statement

Let $r\ge2$ be an integer topology degree and put $m=r+1$.
Use the [weighted differential](degree_one.md#differential-and-weights)
on the affine patch, with $\lambda$ absorbed into $u=\lambda U$.
Thus
$$
  \delta A=A^2-u(A),\qquad \delta u=-u^i\partial_i u,\qquad
  \delta T=\operatorname{div}u-u(T).
$$
Here $A,u$ are odd, $T$ is even and the differential acts by
the odd left rule. We consider integrated local expressions,
so total derivatives vanish. The hypotheses on the four-slot
source $E$ after removing $\lambda^r$ are as follows.

* Each sector has $a$ gauge and $b$ vector arguments,
  $a+b=4$. There is an overall $e^{rT}$ multiplying a
  polynomial in jets of $A,u$ and positive jets of $T$,
  with $3m+b$ derivatives.
* There is no other coordinate dependence. Holomorphic
  indices are contracted invariantly for volume-preserving
  linear transformations. Gauge coefficients are combinations
  of metric contractions in the orthogonal theory.
* The complete sum satisfies $\delta E=0$ on arbitrary jets.

**Theorem.** There is a cubic $C$ with $\delta C=-E$.
It has the same form and derivative rule with $a+b=3$.
In addition to $e^{rT}$ one needs at most $2m+b$
differentiated factors of $T$ in each such sector.
A scalar-free term in $C$ is unnecessary. The construction
uses finitely many linear equations at each $r$ and is
regular on both divisors with the physical weights.

## The primary test

Set $T=0$ including all its jets, and require each vector
to be transverse to its momentum. On this test $\delta T$
and its derivatives vanish. The vector fields close under
their Lie bracket and their action on a gauge input still
has gauge type. Thus $E$ restricted to this test is a closed
alternating four-cochain for the ordinary gauge bracket,
the vector action on gauges and the vector bracket.

On conserved momenta $k_0,\dots,k_3$ the scalar-free expression
has a factor
$$
                        \det(k_0,k_1,k_2)^m.                          \tag{1}
$$
Indeed the $b$ vector arguments each pair with one covector
and the other $3m$ derivatives form $m$ determinants.
Oppositely oriented determinant tensors reduce in pairs.
Every momentum determinant is zero or the same up to sign.
One may first take the first three momenta independent,
then extend by [polynomiality on transverse jets](../../../physics/anomalies/ks-exchange/koszul.md#leading-monomials-regularity-and-radicality).

**Four vectors.** For each vector $v_i$ the three pairings
$v_i(k_j)$ with $j\ne i$ have sum zero. The representation
of permutations of the four labels on products with one
such pairing per vector has traces
$$
 16,\quad 0,\quad 4,\quad -2,\quad 2
$$
on the identity, one transposition, two disjoint
transpositions, a three-cycle and a four-cycle. Indeed for
each cycle of length $l$ take the number of labels fixed by
the $l$th power outside **one specified label of this cycle**
and subtract one, then multiply over the cycles. This traces
the cyclic tensor product on the four sum-zero spaces as in
[the third sphere](third_sphere.md#why-the-primary-obstruction-vanishes).
Consequently the alternating multiplicity is zero, and the
symmetric multiplicity is $(16+3\cdot4-8\cdot2+6\cdot2)/24=1$.

For $m$ even the sector vanishes. For $m$ odd the determinant
factor carries the sign, so up to scale the only possibility is
(1) times
$$
  \sum_{\{ij,kl\}}
    v_i(k_j)v_j(k_i)v_k(k_l)v_l(k_k),                               \tag{2}
$$
summing the three pair partitions. We simultaneously verify
that (2) is nonzero and that this candidate fails closure.
In dual bases use five incoming waves in the following order.

| Label | Momentum | Vector |
|---:|---|---|
| 0 | $(1,0,0)$ | $(0,0,1)$ |
| 1 | $(0,1,0)$ | $(0,0,-1)$ |
| 2 | $(0,0,1)$ | $(0,1,0)$ |
| 3 | $(-1,0,1)$ | $(0,1,0)$ |
| 4 | $(0,-1,-2)$ | $(0,-2,1)$ |

Their sum of momenta is zero, each vector transverse.
For $i<j$ combine the pair into its momentum sum and
$v_i(k_j)v_j-v_j(k_i)v_i$, put this argument first and
keep all other arguments in order. Include $(-1)^{i+j-1}$
in the second row of the following table.

| Pair | 01 | 02 | 03 | 04 | 12 | 13 | 14 | 23 | 24 | 34 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Determinant | −1 | 2 | 0 | 1 | −1 | −1 | 0 | 2 | −1 | −1 |
| Signed (2) | 0 | −2 | 2 | 4 | 0 | 0 | 0 | 0 | 0 | 0 |

Thus the five-vector differential has value
$$
                            4-2\cdot 2^m .
$$
This is nonzero for every odd $m\ge3$. The exception $m=1$
really matters because this particular test then gives zero.
No sectors with gauge labels can enter the five-vector
equation.

**Mixed and gauge sectors.** The following arguments use
only the indicated operations at fixed topology degree.

* One gauge is impossible. For three gauges there is only
  the antisymmetric trace, since skew matrices have zero
  trace and reversing a three-letter word negates it.
  With $m$ even the remaining pairing must be symmetric
  in the gauge momenta, hence zero by transversality.
  With $m$ odd it must be alternating, impossible for a
  single linear pairing of three momenta.
* At two vectors of momenta $k,l$, write $s=-k-l$.
  The remaining gauge dependence at $p,s-p$ is the
  bilinear trace times $g(p)$, with $g(s-p)=-g(p)$.
  Test closure on two vectors and three gauges. Operations
  consuming a vector use the vanished one-vector term.
  The gauge brackets have a common nonzero trace tensor
  and give $g(p)+g(q)+g(s-p-q)=0$. This says $g$ is
  additive, hence linear as a polynomial in $p$.
  It is divisible by $\det(k,l,p)^m$ and therefore zero.
* On five gauges there are ten bracket terms. With the
  first three momenta a basis, the fourth of coordinates
  $x_1,x_2,x_3$ and the fifth balancing, their determinant
  powers are, up to signs, the $m$th powers of
  $1,x_i,1+x_i,x_i-x_j$ for $i<j$ in the last family.
  They are independent by comparing in turn the coefficients
  of $x_i x_j^{m-1},x_i^{m-1},x_i^m$ and the constant.
  Hence the colour tensor vanishes with a bracket in one
  slot. Every skew unit is a bracket of two skew units
  using a third index, so this tensor vanishes too.

This proves the entire scalar-free transverse restriction is
zero.

## Exact lift, degree bound and divisor estimate

Set $x=e^{-T/2}A$, $v=e^{-T}u$, $\varphi=1-e^{-T}$.
The part $d$ decreasing the scalar multiplicity sends
$\varphi$ to $\operatorname{div}v$ and kills $v,x$.
The [polynomial lifting algorithm](../../../physics/anomalies/ks-exchange/koszul.md)
at scalar multiplicity zero applies by the tests above.
Thus one may set $C_0=0$ and take $d C_1=-E_0$ on polarized
cochains. Each sector of $C_1$ has one fewer vector and
one fewer derivative than its source. Its insertion at
zero scalar momentum vanishes. Indeed the three remaining
momenta span at most a plane, so every determinant vanishes.
The lift may always be taken in the invariant space, since
the labelled linear equation is equivariant. The gauge
index contractions are carried through unchanged.

Suppose $C$ has been found through $s$ scalar slots with
$s>0$. At scalar degree $s$ the residual is $d$-closed by
$\delta(E+\delta C)=0$ at degree $s-1$. Lift its negative
to $C_{s+1}$ at fixed $a$ by the same algorithm. For all
$c$ constant and each $a+b=3$, the choices may be made so
that
$$
 C(x,v,\varphi+c)
  =(1-c)^{-r-b-a/2}C(x,v,\varphi/(1-c)).                            \tag{3}
$$
To check this, in polarized tensors let insertion of one
zero-momentum scalar be $\partial_0$. At step $s$ prescribe
$\partial_0 C_{s+1}=(s+r+b+a/2)C_s$. The source obeys
the same rule with its own $a,b$ since positive jets of
$T$ are unchanged after factoring $1-c$ from $1-c-\varphi$.
The nonlinear variation obeys the rule through the already
chosen orders by (2) of [the mixed proof](degree_one.md#differential-and-weights).
Indeed the factor for adding one gauge is $(1-c)^{-1/2}$
and for adding one vector $(1-c)^{-1}$. Therefore the
error in the proposed rule is $d$-closed. At positive
scalar multiplicity it is $dH$ for some $H$ with one
fewer vector, or zero if no vector is available. Eliminate
a remaining odd momentum, adjoin an undifferentiated scalar
to $H$, average over the scalar placements, and weight a
monomial involving $j$ scalar slots by $(s+2)/(s+2-j)$.
This lifts $H$ under $\partial_0$ since the inserted zero
can be in any of $s+2-j$ positions. Restore odd symmetry by
averaging the anchor choices with signs. Subtract $d$ of
this lift to establish the required rule and hence (3).

Anchor at one odd input so total derivatives have been
removed. Taking $c=1-e^{-h}$ in (3) shows that at fixed
$A,u$ a constant shift $T\mapsto T+h$ multiplies the
density by $e^{rh}$. Removing $e^{rT}$ leaves only
positive jets of $T$. If there are $n$ such scalar factors,
at least $2n-3m-b$ are gradients. Identical even gradients
can appear at most once in each of the $m$ determinant
tensors and at most once per vector pairing. This proves
$n\le 2m+b$. In particular, the lifts through $2m+3$
scalars recover every coefficient after the change of jets.
The construction requires no identity between independent
heat integrals beyond the assumed consistency.

Restore $\lambda^r$, $u=\lambda U$ and the regular inputs.
With $s$ physical scalars the coupling power is $r+b+s$.
The available vanishing order at each divisor is
$2r+a+2b+2s$, while at most $m+b$ normal covectors
can contribute. The difference is $r+2+2s$.
The [jet transport rule](../auxiliary/transport.md#spaces-preserved-by-inversion-and-by-contact)
keeps this estimate on the second chart. This proves
regularity and completes the theorem.

## Exact calculations

The [signed bracket calculation](higher_sphere.py) constructs
the pair table before choosing the exponent. It also checks
all transverse permutation traces by acting on a two-element
basis at each label and verifies the gauge coefficient ranks
by direct monomial expansion. A
[second specialization](../../../../notes/reviews/2026-12-14-higher-sphere.md)
uses a free momentum parameter.

~~~sh
python3 -B higher_sphere.py | cmp - higher_sphere.json
~~~
