# A constant-conjugation test on absolute quantum classes

This checks the [quantum class obstruction](../../explore/twisted-holography-N4/annular-handle/unmarked/quantum-class.md)
and extends it to arbitrary scalar invariant polynomials and matrix
covariants. The test kills **every quantum boundary**, coefficientwise
even for Laurent series with a finite lower bound. The key cancellation
below is pointwise in the fan parameters. It requires neither an even
number of jet derivatives nor opposite momenta.

## A Ward identity for two ghost coefficients

Work on the absolute polynomial jet complex with
$Q=\sum_{n\ge0}\hbar^n Q_n$. Average over constant unitary conjugation
first. This is coefficientwise on finite-dimensional polynomial
representations and commutes with the differential. It leaves an
invariant representative unchanged. Thus if two invariant representatives
differ by $QX$, the primitive may be assumed invariant as well. To get
functionals on all cochains, include the average on the input to the test.

Set the scalars to arbitrary **commuting constant diagonal matrices**
$H_i$. Keep an arbitrary polynomial ghost profile $c$, with odd
coefficients, and set all remaining letters to zero. Extract the part
homogeneous of degree two in the ghost coefficients after applying
$Q_0$. We claim that this part vanishes on $Q_nX$ for every $n\ge1$
and invariant primitive $X$. For $n=0$ this is $Q_0^2=0$.

Indeed use the [common odd coordinate](../../sources/LLC_main.tex#L3972)
at the two endpoints and set $M=\sum_i\theta_i H_i$, $Z=\mathrm i g c$.
The classical substitution by an extra odd constant $\epsilon$ is
$C\mapsto C+\epsilon C^2$, with $\epsilon$ on the left. Here $C=M+Z$
and $M^2=0$. For every positive tangent derivative $\partial$,
$$
  \partial(C+\epsilon C^2)
      =(1+\epsilon M)\partial Z(1-\epsilon M)
                   +\epsilon\partial(Z^2).                    \tag{1}
$$
The plus sign between the two contributions in
$\epsilon\partial(MZ+ZM)$ uses $Z\epsilon=-\epsilon Z$.
Every differentiated endpoint costs at least one ghost. Therefore
at ghost degree two the last term of (1) cannot contribute and every
unhit letter is evaluated at its constant scalar part. This also
excludes all classical rotations of unhit spectators, since those
would use a third ghost. Derivatives moved from the input slots onto
the endpoints do not change this counting.

For each fixed choice of hit slots, path ordering, tangent jets and
displacements the remaining two-color tensor is invariant under
simultaneous conjugation by the diagonal torus. All spectator values
are fixed by this torus. Differentiating its invariance with respect
to each diagonal generator proves invariance under
$1+\epsilon M$ as well, by linearity and $\epsilon^2=0$. Thus the
coefficient of $\epsilon$ is zero **before** summing or integrating.
Equivalently the tensor $T$ satisfies
$$
             T([D,H_i],E)+T(D,[E,H_i])=0
$$
for arbitrary endpoint colors $D,E$. This proves the claim. It includes
undifferentiated ghost inputs, arbitrary trace lengths and any number of
spectators. The same proof allows central spectator profiles with their
own jets, because a central endpoint contracts to zero and central
profiles have no classical variation.

Consequently the ghost-degree-two part of $Q_0Y$ on these backgrounds
annihilates $QX$ term by term and defines a linear measurement on
quantum cohomology. In particular negative powers in $X$ do not
introduce a loophole. The argument is stronger than a test of the
first correction to one fixed classical representative.

## A tensor product of independently detected classes

Use either full matrices or traceless matrices in $N\ge2$ colors.
Take any conjugation-invariant scalar polynomial $f(H)$ in one
matrix, and any conjugation-equivariant matrix polynomial $G(K)$
in another. In the traceless theory the scalar part of $G$ does
not enter the trace below. Consider the displaced marked product
$$
     f(\gamma^1)(a)\star
          \operatorname{Tr}(\beta_1 G(\gamma^2))(b).             \tag{2}
$$
The displacements $a,b$ are along the first tangent axis.
The factors are cycles. For the second one the additional
classical term is proportional to
$\operatorname{Tr}([\gamma^2,\gamma^3]G(\gamma^2))$, zero because
$G(K)$ commutes with $K$. For every positive fan order, two hits
in the first factor repeat a common odd coordinate. The same
holds in the second factor since derivatives of both $\beta_1$
and $\gamma^2$ contain $\theta_1$. Thus the marked Leibniz rule
gives a cycle. The [normal count](../../sources/LLC_main.tex#L4827)
also shows that (2) ends at first order in $\hbar$ since the whole
input has just one occurrence of normal index three.

For diagonal $H,K$, let $H_i,K_i$ denote their eigenvalues here,
and write $G_i(K)$ for the diagonal entries. Put
$$
  R(f,G)=
   \big((\partial_{H_1}-\partial_{H_2})f\big)(H)
             \,\big(G_1(K)-G_2(K)\big).
$$
The derivative is along the traceless diagonal direction, so it is
intrinsic in either theory. Use the profile of the linked test
$\mathcal L_{d,k}$, with even $d>w$, integer $k\ge0$, and with
constant scalars replaced by $H,K$. In particular the ghost is in
the first Pauli direction and the two profile products give
$P^k(Q-P)^{d+1}$ in the specified exterior coefficient.
Only a scalar hit in the first factor and the single partner
hit in the second are possible. Off-diagonal spectator gradients
vanish by torus invariance. All diagonal generators orthogonal
to $t_3=\operatorname{diag}(1,-1,0,\ldots)/2$ commute with the
endpoint color $t_1$. The two surviving gradients evaluated on
$t_3$ give $R(f,G)/4$. Thus the measurement on (2) is
$$
   \frac{\hbar g^2}{4\cdot32\pi^2}\,
          R(f,G)\,\frac{(a^k+b^k)(b-a)^d}{d+2}.                 \tag{3}
$$
For the sign, the contracted structure constants give $-1$
and the two ghosts supply $-g^2$. The marked first correction
has classical variation equal to the **negative** of the one-loop
response on the ordinary product. In one spin placement that
response integrates the derivative of $P^k(Q-P)^{d+1}$ in $P$
over the square $[a,b]^2$ divided by $(b-a)^2$.
Taking the two boundary values gives the negative of the final
fraction in (3). The two spin placements cancel the factor
$1/2$ from path reversal. At $f=\operatorname{Tr}(H^2)/2$,
$G(K)=K$, $a=0,k=0,d=4$, $H=\lambda t_3,K=\mu t_3$, the
coefficient of $b^4$ is $\hbar g^2\lambda\mu/(384\pi^2)$.

The family of measurements has the following exact joint kernel
on the two polynomial labels.

* The first linear map $f\mapsto(\partial_{H_1}-\partial_{H_2})f$
  has kernel the polynomials in the trace alone, just constants
  on traceless matrices. Indeed the same derivative vanishes for
  every pair by permutation symmetry. These directions span the
  fixed-trace hyperplane.
* The second map $G\mapsto G_1-G_2$ has kernel the scalar-valued
  matrices by the identical permutation argument and the density
  of matrices with distinct eigenvalues.

Choose linear complements to these two kernels. Their algebraic
tensor product injects under $R$, because the two diagonal sets of
variables are independent. In centered positions $a=z-t/2$,
$b=z+t/2$, the displayed fraction begins with
$2z^k t^d/(d+2)$ followed by strictly higher even powers of $t$.
At each total order the paired tests and coefficients
$[z^k t^d]$ therefore give an invertible triangular matrix.
Over $\mathbb C((\hbar))$ every finite linear combination in these
tensor product spaces is detected unless it is zero. This proves
linear independence **modulo all quantum boundaries**.

For an explicit count let $e=1$ in the full theory and $e=2$
in the traceless one. Set $P(z)=\prod_{j=e}^N(1-z^j)^{-1}$.
The two Hilbert series of the measured complements are
$$
   P(z)-\begin{cases}(1-z)^{-1}&e=1,\\1&e=2,\end{cases}
       \qquad P(z)(z+\cdots+z^{N-1}).                          \tag{4}
$$
The first follows by symmetric polynomials. To see the second,
the first diagonal entry of a covariant is symmetric in all
eigenvalues except the first. The elementary symmetric functions
of these remaining eigenvalues are polynomials in the first
eigenvalue and the full elementary symmetric functions, by
dividing the elementary generating product by its first factor.
The characteristic equation reduces the remaining first-eigenvalue
degree below $N$. Permutation restores the other entries and
density gives $G(K)=\sum_{j=0}^{N-1}f_j(K)K^j$ with invariant
coefficients. The Vandermonde determinant at distinct eigenvalues
proves independence. Removing $j=0$ gives (4).
The two series record the degree in each matrix, excluding the
single partner. At total tangent order $D$ multiply the product
of these series by $\max(0,\lfloor D/2\rfloor-\lfloor w/2\rfloor)$.

## What the obstruction establishes

The [bounded-spin conditions](../../explore/twisted-holography-N4/annular-handle/unmarked/field-spin.md)
are essential. The exterior rescaling in the linked calculation
still applies for arbitrary commuting diagonal scalars. The
diagonal reflection fixes both scalars and reverses the chosen
off-diagonal ghost. Joint occurrence of the two private groups
requires both members of each of the $d+1$ affine pairs, so the
minimum distinguishing weight is $d$. Multiplication of one profile
by $x^k$ cannot lower it, including after translations. This proves
equality of assigned values even after the classical shift (1).
Consequently **none** of the nonzero linear combinations above
has a representative computed solely from these assigned fields.
The conclusion concerns evaluation on polynomial jet profiles
with exterior constants, under the stated translation, color,
rotation and linear-substitution hypotheses. It allows arbitrary
processing of all those fields. It gives no obstruction to a map
requiring several-point data, uncontracted color indices, unbounded
additional spin representations, or to an abstract isomorphism
that makes no claim about representative evaluation. It does
not compute the unmarked punctured-bulk handle normalization.

## Checks

The [calculation](2026-12-13-quantum-class.py) uses full matrix
units with each internal line paired against its transpose.
It contracts the ordered commutators with diagonal spectator
products and every consecutive trace decomposition through six
vertices at $N=2,3,4$. In 303,118 endpoint and generator tests
2,868 nonzero left variations cancel their right counterparts.
The integer matrices have dimension at most 64 and entries of
absolute value at most one before contraction. With at most six
factors, five intermediate sums and six trace sums give the
bound $64^5 4^6$, safe for signed 64-bit arithmetic even after
multiplication by the endpoint diagonal differences.
A separate exact polynomial calculation through degree ten
in each matrix checks 44,423 tensor pairs by individual ranks
at $N=2,3,4,5$. It uses trace powers as generators and imposes
tracelessness before computing ranks. The square integrations
are also checked by expansion for all $0\le d\le24$.

~~~sh
python3 -B 2026-12-13-quantum-class.py | cmp - 2026-12-13-quantum-class.json
~~~
