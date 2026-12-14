# The mixed cubic and the full local equation in degree one

Use the same regular compactification, heat pairs and
[initial choices](mixed_next.md) as in the analytic calculation.
We give the missing mixed holomorphic cubic. Together with the
[pure solution](third_sphere.md) it fixes local initial data
through topology degree one for **all** arities. In particular
one gets the forward small-length limits and a single solution
at positive lengths with those limits. The result does not
identify these data with a separate flat prescription or impose
local limits at higher degrees.

## Differential and weights

Write $a$ for the number of gauge labels and $b$ for the
number of vector labels. The sector with $a=1$ is zero by
constant gauge invariance and $a=0$ was solved separately.
At $a+b=4$ take exactly the [local source](mixed_next.md#the-remaining-equation-and-its-consistency)
with the indicated signed marks and sewings. It has a common
factor $\lambda$. Absorb the further $\lambda$ per vector
into $u=\lambda U$. Thus the source after removing the common
factor is an integral with density
$$
           e^T P(A,u,\partial A,\partial u,\partial T,\ldots)\,dy .
$$
There are $6+b$ holomorphic derivatives, two alternating
triples of covectors and $b$ ordinary vector pairings.
Every $T$ inside $P$ is differentiated. Gauge indices come
from the orthogonal metric and the matrix bracket. Thus
their complete contractions are products of traces of words
in skew matrices. One sees this by following each joined
index until it returns, using the difference of the two
metric contractions for the inverse metric on skew matrices.

Denote the integrated source by $E$. By the five-label
consistency identity in the same calculation, $\delta E=0$
for the odd left derivation
$$
 \delta A=A^2-u(A),\qquad \delta u=-u^i\partial_i u,\qquad
 \delta T=\operatorname{div}u-u(T).                                   \tag{1}
$$
Divergence uses $dy$. This differential squares to zero.
Indeed the square of the odd directional derivative is the
directional derivative along $u^i\partial_i u$. The trace
of the square of the odd Jacobian vanishes by interchange,
so $\operatorname{div}(u^i\partial_i u)=u(\operatorname{div}u)$.
The gauge product terms cancel by the odd product rule.

We seek a cubic $C$ with $\delta C=-E$, counting only the
odd inputs in the valence. Work first in the formal jets
around $T=0$ and put
$$
 \varphi=1-e^{-T},\qquad v=e^{-T}u,\qquad x=e^{-T/2} A.
$$
The linear part $d$ has $d\varphi=\operatorname{div} v$
and kills $v,x$. In fact
$$
 \delta\varphi=\operatorname{div}v,\quad
 \delta v=-u(v)-(\operatorname{div}u)v,\quad
 \delta x=e^{T/2}x^2-u(x)-\tfrac12(\operatorname{div}u)x.               \tag{2}
$$
In particular $\delta-d$ never decreases the scalar count.

## Four odd labels without scalars

Use polarized coefficients, with vector slots first. Odd
inputs alternate including their momenta. In all cases
factor out the square of the determinant of the first
three momenta. Indeed by momentum conservation the fourth
is minus their sum and each nonzero momentum determinant
equals that determinant up to sign. At generic independent
momenta the remaining pairings are free subject just to the
sum rule. The resulting polynomial equalities extend to
dependent momenta.

* With four gauges there are no pairings. A length-four
  trace is fixed by a four-cycle and a product of two
  traces by a transposition. Neither survives alternation.
* With one vector $v$ of momentum $k$ the gauge trace
  $\operatorname{tr}(XYZ)$ is alternating by cyclicity
  and transposition. Thus the remaining pairing must be
  symmetric in the three gauge momenta. It is a multiple
  of $v(k)$, where $v(k)$ denotes the covector $k$
  evaluated on $v$.
* With two vectors $v,w$ at $k,l$ and gauges at $p,q$,
  remove also $\operatorname{tr}(XY)$ and put $t=p-q$.
  Gauge exchange negates $t$ and fixes $k,l$. Exactly
  one pairing must use $t$. Alternation of the vector
  labels leaves precisely
  $$
   P=v(k)w(t)-w(l)v(t),\qquad
   Q=v(l)w(t)-w(k)v(t).                                               \tag{3}
  $$

The second coefficient in (3) vanishes by **one**
five-label test. Use a basis of covectors for which
$k,l$ are the first two, take $v,w$ to be the second
and third dual vectors. Use three gauges $X,Y,Z$ with
$\operatorname{tr}([X,Y]Z)\ne0$ and momenta $p,q,r$
of third coordinates $1,1,-2$, summing to $-k-l$.
For instance take the skew units in positions $12,23,31$.
Both vectors are transverse, meaning $v(k)=w(l)=0$.
Consequently a linear scalar variation gives zero. The
one-vector term above vanishes also when a gauge is acted
on by the other vector, or when the two vectors are
bracketed, since the bracket of divergence-free vectors
has zero divergence. The only surviving terms of
$\delta E$ use the three gauge brackets. By cyclicity
they all have the same colour factor and sign with the
single gauge placed first in its pair. For single momentum
$p$ the squared determinant is $p_3^2$ and $Q=2p_3$.
Their sum after removing the common factors is
$$
                     2(1^3+1^3+(-2)^3)=-12 .
$$
This forces the asserted vanishing. Polynomial homogeneity
means that this test detects the entire possible coefficient.

Here is the first step of the solution without any division
by momentum. In the one-vector sector let the coefficient
of $v(k)$ with its trace be $\alpha$, and in (3) let that
of $P$ be $\beta$, in both cases after the factors above
are removed. Set the scalar-free cubic to zero. At one
scalar take the following terms, each with the determinant
square restored on the four labels.

1. Take $-\alpha\operatorname{tr}(XYZ)$ with one scalar
   and three gauges.
2. Take $-\beta\,v(p-q)\operatorname{tr}(XY)$ with one
   scalar, one vector and two gauges.

Inserting the scalar variation in the two possible vector
places gives exactly the difference in $P$. In the first
term it gives the single factor $v(k)$. Each chosen cubic
vanishes at zero momentum on the scalar since the other
three momenta then sum to zero.

## Moving scalars and finite recovery

At scalar multiplicity $s>0$ let $E_s'$ denote the residual
at that order after solving the lower orders. Apply $\delta$
to $E+\delta C$. The term with $s-1$ scalars gives $dE_s'=0$.
Use [polynomial exactness with gauge spectators](../../../physics/anomalies/ks-exchange/koszul.md)
to choose $d C_{s+1}=-E_s'$. This keeps $a$, removes one
vector, and lowers the momentum degree by one. In particular,
a closed residual with no vectors in positive scalar degree
vanishes. All lifts can be made invariant, alternating on
odd inputs and symmetric on the scalar labels. The trace
tensors are spectator coefficients in the linear lift.

To obtain a finite result in $T$ we make the choices respect
constant scalar insertions. Let $\partial_0$ on polarized
tensors insert a scalar of momentum zero. For each fixed
$a,b$ with $a+b=3$ require
$$
              \partial_0 C_{s+1}=(s+1+b+a/2) C_s .                    \tag{4}
$$
The analogous rule with $a+b=4$ holds on the source. At
fixed $v,x$ substitute $\varphi+c$ and extract $1-c$ from
$1-\varphi-c$. Relative to evaluation at $\varphi/(1-c)$,
the factors $e^T,u,A$ then acquire powers $-1,-1,-1/2$
of $1-c$, respectively. Positive jets of $T$ are unchanged.
Equation (2) proves the same covariance for the nonlinear
variation of any action obeying (4), with the **output**
weights. Creating a gauge label costs a half power, creating
a vector costs one power. The linear variation commutes with
$\partial_0$.

For precision the induction uses covariance through the
orders already chosen. The rule holds at $s=0$ by the
zero-momentum observation above. In constructing $C_{s+1}$
the failure of (4) is $d$-closed. Indeed apply $\partial_0$
to $d C_{s+1}=-E_s'$ and use the rule on the known residual,
whose output weight is $1+b+a/2+1$. Its factor at $s-1$
is exactly $s+1+b+a/2$. For $s>0$ the failure is therefore
$dH$ by the same polynomial exactness, or zero if there is
no vector. In the former case give $H$ one extra scalar
label of momentum zero in reverse as follows. Eliminate a
gauge momentum. For a monomial using $j$ of its $s+1$
scalar labels, adjoin an undifferentiated scalar, symmetrize
by averaging and multiply by $(s+2)/(s+2-j)$. Average the
anchor choices with their given graded signs. This produces
$\widetilde H$ with $\partial_0\widetilde H=H$. Subtract
$d\widetilde H$ from the provisional answer. This proves
(4) at every step, without changing the previous equations.

After moving derivatives off one gauge slot, (4) is an
identity of jet polynomials. At each $a,b$ it integrates to
$$
 C(x,v,\varphi+c)
   =(1-c)^{-1-b-a/2} C(x,v,\varphi/(1-c)).
$$
Replacing $T$ by $T+h$ at fixed $A,u$ uses $c=1-e^{-h}$
and also rescales $x,v$ by $e^{-h/2},e^{-h}$. Thus $e^{-T}$
times the anchored density is independent of undifferentiated
$T$. Returning to $A,u,T$ gives precisely $e^T$ times a
polynomial with $6+b$ derivatives, $b$ vector pairings and
two alternating triples. Derivatives of rescaled fields preserve
the count. The two triples follow also by contracting excess
oppositely oriented determinant tensors in pairs.

If $n$ differentiated copies of the same even $T$ occur,
at least $2n-6-b$ are gradients. At most one identical
gradient fits into each alternating triple, and at most
$b$ into the vector pairings. Hence $n\le4+b$. Here $b$
is zero or one. The resulting identity on repeated inputs
polarizes. A finite recipe is consequently to do the lifts
and constant adjustments through **five** scalars, transform
back, remove $e^T$, and retain the terms with only positive
jets of $T$. Higher orders cannot change these terms since
$\varphi$ has zero constant term. Conversely the construction
to all orders proves that no higher coefficients are needed.
All linear choices use finite polynomial division or linear
systems over the rationals acting on the prescribed source
coefficients.

## Regularity and the master equation

Insert $\lambda C$ using $u=\lambda U$ and the physical
$A,U,T$. At multiplicity $s$ of the physical scalar the
coupling power is $1+b+s$. The regular factors give
$2+a+2b+2s$ zeros on either divisor before taking derivatives.
The normal covectors produced in differentiating those
factors and the logarithm fit in at most $2+b$ positions.
At least $3+2s$ zeros remain, separately on both divisors.
The [inversion rule](../auxiliary/transport.md#spaces-preserved-by-inversion-and-by-contact)
continues this estimate across the second patch. Thus the
formal identity proved with invertible weights off the
divisors gives a holomorphic, regular mixed cubic. It
introduces no undifferentiated logarithm.

Its Dolbeault variation is zero, and (1) cancels the entire
mixed four-slot defect. The [transport argument](mixed_next.md#the-remaining-equation-and-its-consistency)
now gives the claimed equation at all lengths and higher
arities. Both gauge and closed data at infinity through
degree one are retained when doing inverse transport.

The [integer test](degree_one.py) reconstructs all the
four-slot alternations, the scalar differential and the
five-slot consistency constraint directly on polynomials.

~~~sh
python3 -B degree_one.py | cmp - degree_one.json
~~~
