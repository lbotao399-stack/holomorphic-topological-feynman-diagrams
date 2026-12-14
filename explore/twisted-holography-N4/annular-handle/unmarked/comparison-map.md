# The direction of the map and a finite-rank test of multiplication

The [normalized comparison problem](../../../../subject/PROBLEMS.md)
asks for an intertwiner from the boundary complex to the
punctured bulk complex. Evaluating bulk observables on boundary
configurations goes in the other direction. Here we give an
intrinsic requirement on the **image** of any injective
multiplicative quantum comparison, without assuming an inverse
given by substitution of fields.

At a regular commuting scalar background the test is an odd
bilinear form of exact rank
$$
                           (8D+6)(N-1)                          \tag{1}
$$
on the physical boundary ring for every even $D>0$. For an
ordinary bulk field weight bound $w=2$, all $D\ge4$ in this
sequence detect corrections invisible to single-point fields.
A single linear functional obtained by summing these tests has
infinite bilinear rank. Even the first two calibrated towers of
gravitons force the infinite rank. Thus an inverse identification
of the classes cannot account for the correction by a fixed finite
sum of products of independent linear responses to the two inputs.

## What the physical sources give

* [Costello and Li, Lemma 7.2.1](https://arxiv.org/pdf/1606.00365#page=36)
  describes the action of ambient holomorphic polyvectors on
  Hochschild cohomology for a coordinate brane. In the D3 case
  the map keeps the tangent coordinates and derivatives,
  exchanges a normal coordinate with a derivative in the
  corresponding odd direction, and sends the normal vector
  to the odd coordinate. This concerns the algebra governing
  open-string deformations. It does not identify its product
  with the ring of quantum local operators.
* Their [disk computation](https://arxiv.org/pdf/1606.00365#page=42)
  fixes a pairing with the brane, and
  [Section 9.1](https://arxiv.org/pdf/1606.00365#page=48)
  gives the proposed punctured background with $N$ units of flux.
  A comparison of single states and fluxes leaves the
  multiparticle dictionary to be constructed. The
  [linear state comparison](../../NOTE.md#3-comparison)
  in this repository also distinguishes regular sources
  from the angular states.
* The [giant-graviton construction, Sections 4.5 and 4.6](https://arxiv.org/pdf/2611.18539#page=31)
  uses integration from a relative complex with extra brane data
  to finite-rank gauge-theory cohomology. Transporting the
  cyclic coupling involves higher trace maps. The
  [quantum brane calculation](../../finiteN_k2/quantum-brane/README.md)
  in this repository likewise retains open variables. There
  is no reason to require its input to be a collection of
  ordinary single-point bulk fields evaluated on a D3 profile.

In particular the three conditions of the
[single-point obstruction](quantum-conditions.md#a-test-using-only-two-calibrated-classes)
are additional to the bare chain equation
$Q_{\rm bulk}\mathcal I=\mathcal I\mathbf Q$.
If $\mathcal I$ induces an injective ring map on cohomology, the
test below must be transported to that image. No chain splitting,
choice of source or identification of bulk fields with off-shell
brane profiles is needed for this requirement. Without injectivity
or a product comparison there is no such inference from the
chain equation alone.

## An evaluation and its second-order variation

Work over $\mathbb C((\hbar))$, with a finite lower bound and
polynomial jet cochains coefficientwise. Use the physical relative
complex at $N\ge2$ with $g\ne0$, in either the traceless or full
matrix theory. Write $\mathcal H$ for the cohomology with the
[marked multiplication](../../../../sources/LLC_main.tex#L2926).
Take three constant diagonal scalar matrices $H_1,H_2,H_3$,
each with distinct eigenvalues, and put every other letter and
every positive jet equal to zero. Evaluation there gives a
character $\chi:\mathcal H\to\mathbb C((\hbar))$.

Indeed $C^2=0$ there and every positive fan has differentiated
endpoints, so evaluation kills boundaries. Positive marked
product corrections vanish there too. The
[graph formula](../../../../sources/LLC_main.tex#L3022)
at order $j$ has $j$ complementary chords. The two components
of each chord differential supply one power of momentum in
each tangent axis. The currents are linear separately in the
injected momentum components at fixed resistances. A derivative
of an input is either retained or transferred by a displacement
derivative, preserving its axis. Consequently each marked term
adds $j$ derivatives in each axis, while ordinary multiplication
has no additional derivatives.

For every adjacent pair of colors $a,a+1$ use the
[ghost test](quantum-class.md#a-family-invisible-to-the-fields)
at these scalar values, putting the two Pauli matrices
$t_1,t_3$ in this block. Thus with $D$ even the ghost profile is
$$
       c=(\xi A(x)+\eta y B(x))t_1,\qquad
       A(P)B(Q)=(Q-P)^{D+1}\Omega.
$$
Let $T_a$ read the coefficient $\xi\eta\Omega$ on that profile
and define
$$
       L_D(U)=\sum_{a=1}^{N-1} T_a(Q_0 U).
$$
This is well-defined on $\mathcal H$ by the
[constant-conjugation identity](../../../../notes/reviews/2026-12-13-quantum-class.md#a-ward-identity-for-two-ghost-coefficients).
Indeed the two differentiated endpoints use both ghosts.
Under the classical shift they are conjugated by the same
$1+\epsilon\sum_i\theta_i H_i$ at the common odd coordinate.
The remaining tensor is invariant under that conjugation,
since the diagonal spectators are fixed. Higher fans also
vanish by the $y$ count. For $D>w$ each test vanishes on
representatives obtained from the bounded-weight assignments.

For homogeneous classes define
$$
 \begin{aligned}
 B_D(U,V)={}& L_D(U\star V)-L_D(U)\chi(V)
                         -(-1)^{|U|}\chi(U)L_D(V).
 \end{aligned}                                                  \tag{2}
$$
Here $|U|$ denotes the parity. This measures the classical
variation of the difference of the marked and ordinary products
of **any** pair of cycle representatives. In fact
$Q_0 U=-\sum_{j\ge1}\hbar^j Q_j U$ on a cycle. On the given
background each differentiated endpoint needs at least one
ghost. Thus $Q_0U$ starts at two ghosts and
$$
 \begin{aligned}
 \sum_a T_a(Q_0(UV))&=L_D(U)\chi(V)+(-1)^{|U|}\chi(U)L_D(V),\\
 L_D(U\star V)&=-\hbar\sum_a T_a(Q_1(UV)).
 \end{aligned}
$$
The second equality uses the marked Leibniz rule and the
$y$ count. A higher fan or a first fan acting on any positive
marked correction would require at least two $y$ derivatives.
Every such derivative requires the same $\eta$ on the profile.

It follows that $B_D$ reads just the two assignments of the
triangle hitting one letter in each factor. This makes $B_D$
a graded symmetric odd biderivation at $\chi$. More explicitly
a third factor must supply only its constant value unless it
is hit. A positive product correction inside an argument
again requires too many $y$ derivatives. Consequently
$$
 B_D(U,V\star W)=B_D(U,V)\chi(W)
           +(-1)^{(|U|+1)|V|}\chi(V)B_D(U,W).
$$
Together with graded symmetry this is the second-order property
of $L_D$. In particular $B_D$ is a form on the quotient of
$\ker\chi$ by products of two elements in $\ker\chi$.

## The exact pairing

For $S\subseteq\{1,2,3\}$ write $Z_S=[\theta^S]C$ with
$\theta^S$ in increasing order, retaining the superfield
normalizations. Write $S^c$ for the complementary subset,
$\varepsilon(S,S^c)$ for the sign of their concatenation.
For a chosen representative $U$, let $u_{S,i,a}$ be the
coefficient of $\delta$ on changing only the ordinary jet
$\partial_x^i Z_S$ at the scalar background by $\delta t_3$
in the indicated block. The parameter has the parity of $Z_S$.
Use the corresponding $v_{S,i,a}$ for $V$. In this basis
the form is
$$
 \boxed{\displaystyle
 B_D(U,V)=
 -\frac{2\hbar g^2 D!}{(D+2)\,32\pi^2}
 \sum_{a=1}^{N-1}\sum_{S}\sum_{i=0}^D
     (-1)^i\varepsilon(S,S^c)\,
           u_{S,i,a}\,v_{S^c,D-i,a}.}                           \tag{3}
$$

To verify (3), an unhit letter must be a constant scalar,
and a hit jet can only involve the first tangent derivative
axis. At a diagonal background its color gradient is diagonal
by invariance under the diagonal torus. The diagonal directions
orthogonal to $t_3$ commute with the chosen $t_1$. Hence only
the derivative along $t_3$ contributes in either gradient.
The two-color factor in that basis is
$\sum_R C_{31R}C_{3R1}=-1$. The two ghosts supply $-g^2$.
The even variational derivative on $Z_S$ gives
$(-1)^{|S|}\varepsilon(S,S^c)\theta^{S^c}$ by moving all
primed variables to the left in the ordered odd delta.
The product of the two hits must fill the three coordinates
and has sign $-\varepsilon(S,S^c)$, since the two subset
sizes multiply to an even number. The ordinary spin contraction
gives $-2(D+1)(Q-P)^D$ in the chosen coefficient.
For displacements $a',b'$ the two path orders integrate
$(Q-P)^D$ to $2(b'-a')^D/((D+1)(D+2))$.
The fan has factor $1/(2(32\pi^2))$ at this order, and (2)
supplies $-\hbar$. Taking ordinary displacement derivatives
$i,D-i$ at zero gives $(-1)^i D!$, proving the formula.

The undifferentiated ghost direction $(\varnothing,0)$ is
absent in the relative algebra. Its partner $(\{1,2,3\},D)$
therefore contributes nothing. The remaining
$8(D+1)-2$ slots for each adjacent color pair give the upper
bound (1).

To see that it is exact, take any nonempty $S$, choose
$j\in S$ and use the $\theta^{S\setminus\{j\}}$ coefficient
of the graviton
$$
          \frac1{p+1}\operatorname{Tr}((\partial_{\theta_j}C)^{p+1}),
             \qquad 1\le p\le N-1.
$$
Apply $i$ tangent derivatives. Its linear variation on the
scalar background has only the slot $(S,i)$, and gives
$\operatorname{Tr}(H_j^p\delta Z_S)$ with the sign of the
odd derivative. For $S=\varnothing$, $i\ge1$ use $i-1$
tangent derivatives of the value at $\theta=0$ of
$$
          \operatorname{Tr}\big((\partial_x C)
                                 (\partial_{\theta_1} C)^p\big).
$$
This is likewise a single graviton by polarization of the
[generating form](bulk-gravitons.md#reading-the-d3-coefficients).
Its only linear variation is on the required differentiated
ghost. For each slot the color rows are half of consecutive
differences of the $p$th powers of the eigenvalues of $H_j$.
These rows are independent. A polynomial of degree below $N$
constant on $N$ distinct eigenvalues is constant everywhere,
and the polynomials used here have no constant term.
This proves invertibility on the $N-1$ differences. Subtract
the value of each graviton at the background to place it in
$\ker\chi$. The pairing of these cycles is nondegenerate by
(3), proving (1) without an assumption on other generators
of the quantum ring.

## Infinite rank and the required two-input measurement

Take $H_1=H_2=H_3$ with consecutive eigenvalue differences one
and trace zero. Denote the Taylor coefficients of
$\operatorname{Tr}((\gamma^1)^2)/2$ by $G_i$ and those of
$\operatorname{Tr}(\beta_1\gamma^2)$ by $J_j$, all along $x$.
The two derivative signs in (3) use $Z_{\{2,3\}}=-\beta_1$.
Then
$$
 B_D(G_i,J_j)=
 \frac{(N-1)\hbar g^2}{2(D+2)\,32\pi^2}
      (-1)^i\binom Di\,\mathbf 1_{i+j=D}.
$$
Both same-type pairings vanish. At fixed $D$ these two towers
already give rank $2(D+1)$.

Sum $L_D$ over all even $D>w$. The sum exists coefficientwise,
since each jet polynomial has finite degree and order.
On the even tail $i,j>w$, remove the common nonzero factor
from the summed mixed pairing and multiply row and column
by $i!$ and $j!$. The resulting entries are
$$
       \frac{(i+j)!}{i+j+2}
          =\int_0^\infty\!\int_0^1
                    (xt)^{i+j}e^{-x}t\,dt\,dx .
$$
Every finite principal submatrix on distinct such indices
is positive definite by integrating an absolute square.
This proves infinite rank even after Laurent extension.

For an injective multiplicative map on cohomology, define the
character and the functionals on its image by their values
on preimages. Equations (1)–(3) are then necessary tests on that
image. In particular a candidate for the summed two-input
correction made from $k$ products of separate scalar linear
responses has matrix rank at most $k$. This fails even on the
last two towers, regardless of representative choices. A genuine
two-position kernel such as the [segment formula](quantum-conditions.md#a-scalar-depending-on-two-independent-tangent-positions)
can have infinite rank. The test neither rules out that kind
of correction nor evaluates the source-free genus-one amplitude.

## Checks

The [replay](comparison-map.py) expands the eight odd deltas,
integrates both triangle transfers for all 561 ordered input
degrees with sum at most 32, checks the color determinants at
ranks two through twelve, and checks 42 full paired matrices.
The first 24 successive pivots of the even moment matrix starting
at index two are strictly positive.

~~~sh
python3 -B comparison-map.py | cmp - comparison-map.json
~~~
