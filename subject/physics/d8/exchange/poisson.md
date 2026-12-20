# A constant closed bivector on a D8 stack

Use the [primary disk](disk.md) and the [open trace
pairing](../roots/README.md#the-equation-with-the-original-signs).
Turn on a nonzero constant holomorphic bivector $\mu$, with
nonzero disk coefficient $d_2$. Work in formal power series in
its amplitude. On a single $U(N)$ stack allow **any**
conjugation-invariant quintic $\mathscr P(X)$ for the first
open quantum vertex.

**Purely open equation.** The quintic transgression extends to
the Moyal interaction at first quantum order if and only if
$\mathscr P(X)$ is a multiple of $\operatorname{tr}X^5$.
Necessity already follows at linear order in $\mu$. For $N\ge3$
this is incompatible with the [two-loop theta
sum](../roots/cartan.md) at zero background. In particular even
the exceptional rank-five solution and the continuous rank-three
family in the [quintic classification](../roots/quintics.md)
cannot pass both tests in this purely open model.

**Coupled equation.** The [closed cubic](mixed.md) supplies the
missing six-field class. In the indicated polarization the
bivector and scalar tests together determine the *entire*
quintic, including the mean flux, at every rank.

## The six-field test

Write $c$ for the odd matrix ghost and $\mu^{ij}$ for components
in the holomorphic coordinate frame. Repeated opposite coordinate
indices are contracted. With $\partial_i$ the coordinate derivative,
the linear perturbation of the cubic interaction has density
$$
 \frac{d_2}{6}\mu^{ij}
 \operatorname{tr}(c\,\partial_i c\,\partial_j c).
$$
This follows from the $1/3$ cyclic Hamiltonian and $1/2$ alternating
derivation in the disk. Its Euler derivative is
$d_2\mu^{ij}\partial_i c\,\partial_j c/2$.
At the first power of $\hbar$ the one-loop operation vanishes by
[real reflection](../../../foundations/bv/heat/README.md), including
with this vertex. The mixed tree with the quintic must therefore
be a classical boundary. The derivative of a possible correction
is zero on commuting conserving waves since the ordinary
Chevalley–Eilenberg differential inserts a commutator.

On a diagonal field write $x_i$ for the eigenvalues of $X$ and
$c_i$ for diagonal entries of $c$. Here $i$ labels colours.
The gradient of the quintic is evaluated on four differentiated
ghosts with one volume tensor. After removing the common nonzero
factor the mixed tree is
$$
 \sum_{\substack{1\le i\le N\\\mathrm{colours}}}
 \frac{\mu^{\alpha\beta}}2
 \partial_\alpha c_i\,\partial_\beta c_i\,
 \varepsilon^{\gamma\delta\epsilon\zeta}
 \frac{\partial\mathscr P}{\partial x_i}
 (\partial_\gamma c,\partial_\delta c,
  \partial_\epsilon c,\partial_\zeta c).
 \tag{1}
$$
The Greek indices label coordinates, and the quartic is evaluated
by symmetric polarization. All six slots are linear in their own
momenta. Vanishing on conserving momenta implies **polynomial**
vanishing. Indeed a generic six-tuple in dimension four has a
linear dependence with all coefficients nonzero. Scale its six
entries by those coefficients and divide the evaluation by
their product. This also explains why the argument works with
an arbitrary local correction.

Choose a frame with $\mu^{12}\ne0$. Extract monomials in the
ordered list of colour and direction pairs
$$
 (i,1),(i,2),(j,1),(k,2),(u,3),(v,4),\qquad j,k\ne i .
$$
The two derivatives contracted with $\mu$ must use 1 and 2,
since the volume needs each direction. They must have the same
colour. If $j\ne k$ only colour $i$ is possible. If $j=k$ there
is also colour $j$ and exchanging the two pairs has positive
sign. The last two colours $u,v$ are arbitrary. Equating the
coefficients to zero thus gives the following polynomial
identities after allowing both choices of the last derivatives:
$$
 \begin{aligned}
 \frac{\partial^3\mathscr P}{\partial x_i\partial x_j\partial x_k}
 &=0 && (i,j,k\text{ all distinct}),\\
 \frac{\partial^2}{\partial x_i\partial x_j}
 \left(\frac{\partial}{\partial x_i}
       +\frac{\partial}{\partial x_j}\right)\mathscr P
 &=0 &&(i\ne j).
 \end{aligned}                                                   \tag{2}
$$
Indeed the expressions on the left are homogeneous quadratics,
and the coefficients just extracted are their Hessians with
the same nonzero factor.

The first line says that the mixed second derivative depends
only on $x_i,x_j$. The second makes it a constant times
$(x_i-x_j)^3$. It is symmetric under interchange of the two
labels, hence zero. Homogeneity and permutation symmetry now
give $\mathscr P(X)=A\operatorname{tr}X^5$ on the diagonal and
therefore on all matrices by density of diagonalizable ones.
The argument includes $N=2$, where the first equation is empty.
At $N=1$ there is only one quintic.

## The surviving direction and the anomaly

Use the Moyal product with momentum factor
$$
 \exp\!\left(\frac{d_2}{2}\mu^{ij}p_i q_j\right)
$$
for waves of covector momenta $p,q$. The factor is fixed by
the preceding disk since the classical cubic is
$\int\operatorname{tr}(c^3)/3$. The two bracketings of three
momenta give the same sum of all three ordered pairings in
the exponent. At total momentum zero a cyclic shift changes the
exponent by zero. Every coordinate derivative remains a derivation.

Replace all products in the single trace transgression by this
product. To check closure, on ordinary matrix test functions
use the functional with one undifferentiated slot followed by
the four differentiated slots contracted against volume.
Integration by parts and trace cyclicity make it cyclic, since
two derivatives on one slot vanish in the volume. Its Hochschild
differential vanishes by the Leibniz rule. In the alternating
projection the five adjacent products and the last-first product
give six copies of the same alternating contraction by cyclicity.
Pairing opposite orders of the two multiplied entries gives the
commutator in the deformed algebra. Thus this is precisely
Chevalley–Eilenberg closure. The integral is local at every
power of $\mu$.

At $\mu=0$ the tree of the surviving quintic gives zero on every
diagonal two-plane, since it pairs the fourth power of each
colour with itself. For the open graph put the two diagonal
colour matrices on the opposite momentum bases, with diagonal
entries $(1,0,0,\ldots)$ and $(0,1,0,\ldots)$. The
[triangle formula](../roots/quintics.md#exact-polynomial-test)
gives $N-2$, one for each triple containing the two displayed
colours. Its factor in the local equation is
$-1/(1024\pi^8)$. Hence for $N\ge3$ a regular deformation of a
purely open solution with this classical interaction and first
quantum quintic is impossible. The argument permits arbitrary
local corrections at first order in $\mu$ to that quantum vertex.
It does not decide the deformed two-loop equation at ranks one
and two.

## Two explicit closed-channel measurements

Use the [quintic induced by the wall](quintic.md) and take
$\mu^{12}=1$ as the only independent nonzero component.
Let $e^i$ be the coordinate covectors. On each of two colours
insert the following momenta, in order.

| First colour | Second colour | Open magnitude and closed contribution |
|---|---|---:|
| $e^1,e^2,e^3$ | $e^1,e^4,-2e^1-e^2-e^3-e^4$ | $2\sigma_2$ |
| $e^1,e^2,e^3,e^4$ | $-e^1,-e^2-e^3-e^4$ | $\sigma_2-\sigma_1$ |

Units are $d_2 q d_4/2$ with the open sign removed. In the
first row the $2+3$ monomial in the quintic contributes twice,
each time $10\cdot2!3!/5!=1$. In the second row the same monomial
contributes once, and $-5\cdot\frac{4!}{5!}=-1$ comes from $1+4$.
For the Ramond–Ramond polarization $\sigma_1=\sigma_2=1$ the
first row needs a nonzero closed exchange already at $N=2$.

## Other even dimensions and separated colour groups

For even holomorphic dimension $H\ge2$ repeat (1) with $H$
volume slots and an invariant of degree $H+1$. The last $H-2$
colours are arbitrary. Equation (2) is unchanged, and the mixed
second derivative is a multiple of $(x_i-x_j)^{H-1}$. Oddness
again leaves just the single trace on one stack.

For a product of general linear groups with the same Poisson
coupling, symmetry only identifies colours within each block.
Integrating the mixed derivatives now leaves individual powers
and terms $(x_i-x_j)^{H+1}$ for pairs from different blocks,
summed independently over each block. These pair terms pass
the linear test. In fact the two gradient terms involve
$$
 \mu^{\alpha\beta}
 \big(\partial_\alpha c_i\,\partial_\beta c_i
 -\partial_\alpha c_j\,\partial_\beta c_j\big)
 =
 \mu^{\alpha\beta}
 \partial_\alpha(c_i-c_j)\,\partial_\beta(c_i+c_j).
$$
This adds one differentiated difference to the $H$ differences
in the volume. The product
of $H+1$ of these odd differences vanishes. The first-jet
[commutator replacement](mixed.md#explicit-matrix-primitives)
lifts the diagonal zero to a boundary for the trace of each
pair polynomial, by expansion in one trace per block.
At $H=4$ these surviving pair terms are exactly the
[order-reversal differences](quintic.md#separated-stacks)
of the two Ramond–Ramond lifts.

Even these cross terms cannot fix the purely open equation on a
product containing a block of rank at least three. Set all waves
outside that block to zero. Inside, the gradient at each colour
is a multiple of its fourth power and has zero self-pairing.
At every outside colour the gradient is a multiple of the sum
of the fourth powers on the block. By the [binary
pairing](../roots/quintics.md#exact-polynomial-test) their total
tree is a constant times
$$
 \sum_{\substack{i<j\\\mathrm{colours\ in\ the\ block}}}
 (x_i y_j-y_i x_j)^4 .
$$
Set $x_i=1$ on the block and take $y$ with a single entry one
and the rest zero. The bare triangle sum then vanishes, whereas
the pair sum is the block rank minus one. The constant must
vanish. The previous two-colour test now excludes the block.

[Exact tests](poisson.py) in the monomial symmetric basis give
ranks $0,2,4,5,6$ on spaces of dimensions $1,3,5,6,7$ at
$N=1,\ldots,5$. The [log](poisson.log) includes the two
conserving measurements obtained directly from the ordered
open and closed expressions.

~~~sh
python3 -B poisson.py | cmp - poisson.log
~~~
