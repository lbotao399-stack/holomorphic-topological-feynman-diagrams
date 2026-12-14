# Reconstruction at every order from the displaced angular source

In the [marked prescription](README.md) there is a uniqueness
statement substantially stronger than the single handle computation.
It also gives a separate way to compute every displaced coefficient.
The inputs are the classical cubic, the first annular response and the
local Ward identity. No coefficient of a higher contact is needed.

**Theorem.** Work before removing the constant ghost, on the
polynomial algebra of formal holomorphic jets of the D3 superfield.
Use a perfect color Lie algebra with invariant nondegenerate metric.
At order $n\ge1$ allow a local odd operator with $n+1$ input slots
and two output slots at a common odd coordinate, integrated over
that coordinate with no odd derivatives or explicit dependence on
that odd coordinate. This is the translation-invariant exterior
multiplication prescription. Require tangent $SL_2$
invariance and an increase of $2n$ in total holomorphic derivative
order. The square-zero extension of the classical differential and
the full displaced marked response is unique in this class.
For the cyclic D3 complex such an extension exists by the local
bracket identity. Consequently the charged prescription gives the
same coefficients as the absolute holomorphic twist in every order.
The assertion is about this class of Ward contacts. It does not
deduce this class of contacts for an unmarked interacting closed
theory.

### The inputs to this statement

* For the cyclic D3 disks the multiplication is exterior multiplication
  on the contraction algebra with matrix coefficients. Its trace is
  the top exterior coefficient of the matrix trace. The tangent
  volume, kinetic pairing and cubic are fixed in the
  [annulus calculation](../annular-ward/README.md#1-the-insertion-and-its-classical-companion).
  At a mark the Hessian on this algebra is arbitrary. It is realized
  by [matrices on the resolved complex](../annular-ward/quadratic.md#1-odd-changes-of-the-seam-lift-to-the-resolved-brane).
  Two ordinary multiplication actions at the marked diagonal select
  the two superfield derivatives in [the ordered response](README.md).
  Equivalently take the tangent two-form part of the ordered bulk
  charge with the extended generator $C/q$ and retain the exterior
  variables at the seam. Both operations must remove a tangent vector,
  so neither can use a normal derivative of the shell. This gives
  $d_z C(s)d_z C(t)$ in the two color actions. Ordered holomorphic
  displacement fixes the two times by the Gaussian bridge. This is
  why the *full* first contact, including differentiated inputs
  and the constant ghost, is specified. Its trace on the original
  quadratic singlets alone would not specify it.
* For existence we use the [local bracket identity](../../../sources/LLC_main.tex#L2731)
  on the cyclic algebra, evaluated on any polynomial at the mark.
  The interaction-only collapses at tree level vanish by Jacobi.
  At positive order they contain a cycle of odd diagonal kernels.
  On applying the deltas of a spanning tree, an extra edge sees
  two identical odd coordinates and vanishes. There is no odd
  differentiation of these kernels. Thus the interaction-only
  term is zero, and the remaining identity is the square-zero
  equation, also for polynomials with free color labels.
  This use of the local identity is independent of evaluations of
  higher-loop kernels.
* The local contacts in that identity have the stated form. The
  marked collapse has $n+1$ ordinary vertices and $2n+1$ edges by
  antiholomorphic degree and loop number. The marked spatial
  numerator has $2n$ barred coordinates after the cut, paired with
  $2n$ extra holomorphic derivatives. Removing the mark leaves a
  forest by the odd diagonal argument. If it has $c$ components,
  each must have at most twice its own number of vertices minus one
  edges including its spokes, by the common radial null vector
  of the uncut relative forms. More explicitly, for $v$ ordinary
  vertices their $2v$ barred coordinates cannot support $2v$ uncut
  propagator one-forms annihilating the same Euler vector. Even
  after holomorphic displacements the barred numerators are unchanged.
  The component with the one heat edge has its bound from the
  top degree, since that edge has two barred forms. Summing the
  bounds gives $2n+1\le 2(n+1)-c$, hence $c=1$. Trivalence leaves
  two free ends and $n+1$ spokes. The tree deltas identify the odd
  coordinates. The ordered contact at $n=1$ is exactly the displaced
  annulus by the heat calculation. This supplies existence for the
  specified contact problem on the resolved brane algebra.
  The [explicit derivative-free second contact](README.md#solving-the-second-ward-equation-without-a-two-loop-kernel)
  did not need the general existence input.

### Taylor conventions and the triangular equation

To avoid factors of $\mathrm i$, use the field $\mathrm i C$
throughout this reconstruction. Its classical variation in color
components is one half the bracket with structure constants
$C_{ABC}$, with the two odd fields in written order.
Use Taylor coefficients in the two commuting physical derivatives,
so a coefficient of multi-index $\alpha=(a,b)$ equals the mixed
derivative divided by $a!b!$. Use $L=64\pi^2$ and rescale the
order-$n$ operator by $(L/2)^n$. This geometric rescaling preserves
the Ward equations.

Call a pair of color and multi-index a slot. Use $S$ for a list
of $n+1$ incoming slots, and $X,Y,Z$ for output slots. Put
$W_n(S;X,Y)$ equal to the coefficient of the two ordered constant-
exterior-degree ghost jets, on an input of one ghost and $n$ top
exterior letters with slots $S$. The output ghost here means the
degree-zero coefficient of $\mathrm i C$, also when it carries
derivatives. Polarize before counting slots, including equal
ones. These coefficients determine the whole operation. Indeed the
derivatives of the superfield are even. At the mark the derivative
of the ghost brings $\theta_1\theta_2\theta_3$ and the derivative
of a top letter gives $-1$. This extracts the symmetric incoming
tensor times $(-1)^n$. The output coefficient is skew in $X,Y$,
and the coefficient for ghost $X$ followed by top letter $Y$
on an all-top input is the same $W_n(S;X,Y)$. In the latter case
there is one more minus from the input derivatives and one from
moving the first odd output past $\theta_1\theta_2\theta_3$.
The two output orders account for the same factor in both readings.

If the source has total derivative order $m$, the output orders
$j,k$ satisfy
$$
 j+k=m+2n,\qquad j,k\ge n .
$$
In fact the input spin representations lie in the tensor power of
order $m$. The smallest highest weight of
$\operatorname{Sym}^j\mathbb C^2\otimes
 \operatorname{Sym}^k\mathbb C^2$ is $|j-k|$. Therefore
$|j-k|\le m$. Also, the output multi-indices sum to the sum of the
input multi-indices plus $(n,n)$, by the diagonal torus. This proves
both the derivative bounds and finiteness for fixed $S$.

For slots $X,Y$ write $[X,Y]$ for the Lie bracket of their colors
with their multi-indices added. If $s_i$ is an incoming slot,
$S^{i,Z}$ means replace its color $a$ by the vector with components
$C_{a Z d}$ at $d$, and subtract the multi-index of $Z$ from that
of $s_i$. A negative entry means zero. Color slots are extended
linearly. In these conventions the Ward equation at order $n$
and the three ordered output slots reads
$$
\begin{aligned}
0=\sum_{\rm cyclic\ (X,Y,Z)}\Bigg(&
 W_n(S;[X,Y],Z)-\sum_i W_n(S^{i,Z};X,Y)\\
&+\sum_{b=1}^{n-1}\sum_{\substack{J\subset S\\|J|=b+1}}\sum_R
  W_b(J;R,Z)\ W_{n-b}((S\setminus J)\cup\{R\};X,Y)
 \Bigg).
\end{aligned}                                                   \tag{1}
$$
Here $R$ ranges over a metric basis with contraction by its inverse
metric, in the unique multi-index allowed by the first tensor.
Subsets are of the labeled slots. The displayed color components
use an orthonormal basis.

To check the signs, $Q_0$ on the two ghost outputs merges the
incoming pair of test waves with a plus, by the Taylor product rule.
When $Q_0$ acts on an input slot first, the surviving ghost is on
the opposite side of the odd operation, giving the minus in (1).
For instance, in the ghost variation $C_{auv}c^u c^v/2$, consuming
$u$ and leaving $v=Z$ gives $C_{auZ}=-C_{aZu}$. The reversed
order contributes identically. For a top letter its classical
ghost-times-top variation has coefficient $C_{aZu}$ and the
preceding ghost in the input gives the minus. Two derivatives
on a single varied letter give a squared odd delta and vanish.
This cancellation is in the full field, before discarding the mixed
exterior variations. For the last line of (1), if the first subset
uses the input ghost then contract output $R$ and leave $Z$.
If it uses only top slots, the first operation crosses the input
ghost. Its result has a ghost $Z$ and a top letter $R$, giving
the compensating minus $W_b(J;Z,R)=-W_b(J;R,Z)$.
Two outputs consumed by the second operation again give a squared
odd delta. Disjoint operations cancel in opposite orders. This
derivation is valid also with derivatives, since the odd diagonal
is independent of the tangent variables. The same calculation
without extracting the top input coefficient is the full
superfield identity.

For $n\ge2$, proceed by increasing $n$, then $m$, then the degree
$j$ of the first requested output. Order the two requested outputs by
$j\le k$ using skewness, so the slot of degree $j-1$ is distinct
from the slot of degree $k$. To recover $W_n(S;D,Z)$ with
first multi-index $\alpha$, split $D=[X,Y]$ with orders $1,j-1$.
Choose the first derivative in any direction present in $\alpha$.
Perfectness allows a finite sum of brackets to realize the requested
color. Of the other mergers in (1), the one leaving $X$ has
derivative order one and vanishes. The one leaving $Y$ is already
known by skewness and induction on $j$. An input merger either
leaves a forbidden degree-one output or subtracts a positive
derivative order from the source. The final line uses only smaller
$n$. Thus (1) gives the requested coefficient with multiplier one.
This is both an effective algorithm and a uniqueness proof.
Different choices of the split agree because a solution exists.
One may restrict to physical invariant polynomials *after* this
argument. Uniqueness for an equation supplied only on invariant
polynomials does not follow by this method.

## A closed all-order ghost coefficient

Here take all $n+1$ inputs at zero derivative order in a common
color $a$, and let $M=\operatorname{ad}_a$ for the bracket with
constants $C_{ABC}$. Suppose $M$ is diagonalizable. For the output
colors $D,Z$ at multi-indices $(n,0),(0,n)$, respectively, with
$D\in\operatorname{im}M$, the answer is
$$
 W_n(a^{n+1};D,Z)=(-1)^n\langle Z,M^{n+1}D\rangle .              \tag{2}
$$
The annular integral gives $-M^2$ at $n=1$, by direct contraction
of the two color indices. Write $D=MY$ with
$Y\in\operatorname{im}M$, possible by diagonalizability. Use the
three output slots
$$
 (a,(1,0)),\qquad (Y,(n-1,0)),\qquad (Z,(0,n))
$$
in (1). The first merger gives the left side of (2). No other
merger or input term contributes. In the last line the first
operation has equal jet orders $b,b$ since all inputs are
undifferentiated. Its spectator cannot be the third slot since
$b<n$. If it is the first slot then $b=1$ and $M^2 a=0$. The
only contribution has $b=n-1$ and spectator $Y$. Its two factors
are
$$
 W_{n-1}(a^n; R_{0,n-1},Y_{n-1,0})
   =-(-1)^{n-1}\langle R,M^nY\rangle,\qquad
 W_1((R_{0,n-1},a); Z_{0,n},a_{1,0})
   =-\frac{\langle Z,M^2R\rangle}{n+1}.
$$
The first is skewness and induction. For the second, the color
pairing in which the two $a$ slots meet is zero. The remaining
pairing gives $\langle Z,M^2 R\rangle$. The dotted contraction
gives $-n$ in Taylor coordinates, the ordered-derivative symmetrization
gives $1/2$, and the moment for the $n-1$ derivatives to reach the
far output is
$$
 2\int_0^1 s(1-s)^{n-1}\,ds=\frac{2}{n(n+1)} .
$$
There are $n+1$ choices of the first subset. Their product and
the minus from moving this sum across (1) give (2). Thus this
entire family uses only the displaced one-loop moments.

For the unscaled constant and top coefficients $A,B=b/(\mathrm i g)$
of $C$, conversion back to the original field multiplies (2) by
$\mathrm i^{1-n}$. Changing the bracket to matrix commutator supplies
$\mathrm i^{-(n+1)}$, canceling the sign. Replacing both physical
derivatives by Taylor derivatives in $z$ multiplies the extremal
coefficient by $4^n$. Restoring $(2/L)^n$ gives
$$
 (8\pi^2)^{-n}\,\tau^{-1}
   \operatorname{Tr}\big(Z\,\operatorname{ad}_{t_a}^{n+1}D\big)
$$
where the adjoint action is now by matrix commutator. As a check
take $H=\operatorname{diag}(1,-1)$ and the coefficient of $H$
in the $H,e_{12},e_{21}$ basis. This linear functional on a matrix
is $\operatorname{Tr}(H\,{\cdot}\,)/2$, so for the normalized
color metric $t_a=\tau H/2=H/4$. The output colors are $e_{12}$
and $e_{21}$. The trace pairing is $2^{-n}$ and the coefficient of
the two opposite ghost Taylor jets in $D_n(A^H(B^H)^n)$ is
$(16\pi^2)^{-n}$. In the rational units where the order-one
coefficient is $-2$, it is therefore $(-2)^n$. This is the
[nonzero auxiliary ghost contact](../finiteN_k2/quantum-brane/README.md#a-nonzero-contact-in-each-order)
obtained by the Ward recurrence. The comparison uses the absolute
cyclic D3 algebra. It does not determine a new action for separate
auxiliary branes.

### All undifferentiated inputs in the cyclic realization

In this realization the equal-color formula extends to every
$D,Z$ without diagonalizability. Indeed each of the $n+1$ vertices
carries one spoke. Two spokes to the same vertex would be parallel,
and the relative barred one-forms wedge to zero even with holomorphic
derivatives. A heat two-form also wedges to zero with an uncut
parallel form. The remaining tree has all valences at most two.
Consequently every color contraction on equal inputs is a scalar
times $\langle Z,M^{n+1}D\rangle$, since the path has one copy of
the adjoint action at each vertex. The scalar is independent of the
Lie algebra. Equation (2) fixes it by any nonzero root test in
$\mathfrak{sl}_2$. No spatial path integral is required. Polarization
now determines the entire operator on undifferentiated words.

In the physical conventions let $T_{a^{n+1};DE}=\langle E,M^{n+1}D\rangle$
and polarize the first $n+1$ slots. The coefficient of the integrated
tensor with its $n+1$ ordered superfield derivatives and the $n$
dotted contractions between the two output fields is
$$
 \frac{\mathrm i^{1-n}(2/L)^n}{2(n+1)!(n!)^2}.
$$
Indeed the input derivatives give $(-1)^n(n+1)!$ on a ghost and
$n$ equal top letters. The two orders of the output give the same
extremal term, each with Taylor multiplier $(n!)^2$. The factor
$(-1)^n$ in (2) cancels the one from the input. At $n=2$ this
coefficient is $-\mathrm i/(12L^2)$ as found by direct variation.

## Exact reconstruction and tests

[Program](reconstruct.py) · [Receipt](reconstruct.json)

~~~sh
python -B reconstruct.py | cmp - reconstruct.json
~~~

The code starts with the two ordered angular moments, using
$C_{123}=1$ in rank two. It implements the triangular rule,
checks skewness and tests (1) including all choices of the triple,
also those with no degree-one slot. The only higher input is the
order and total input derivative count. The colors and multi-indices
are exhaustive at each listed pair.

| Order | Input derivatives | Multisets | Ordered coefficient slots | Nonzero | Ward triples |
|---:|---|---:|---:|---:|---:|
| 1 | 0 through 2 | 72 | 3510 | 756 | 7884 |
| 2 | 0 through 2 | 163 | 12096 | 2610 | 57213 |
| 3 | 0 through 1 | 75 | 4860 | 1188 | 45375 |
| 4 | 0 | 21 | 945 | 180 | 20412 |
| Total | | 331 | 21411 | 4734 | 130884 |
