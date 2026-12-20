# M5 currents, tensor exchange and the holomorphic conformal gravity anomaly

Take $Q_5$ parallel M5-branes, including the free centre. The symmetry on the flat complex threefold $Z=\mathbb C^3$ is the [local Lie superalgebra](ward/REVIEW.md#bulk-bracket) $E(3|6)$. Use the [four-gon heat convention](../NORMALIZATION.md#14-twisted-anomaly-in-convention-u), stripping $(2\pi i)^{-3}$ from a local four-current value. Here and below a characteristic polynomial is evaluated in the curvature variables before the Chern–Weil factors. Its four-wave value includes the determinant of the first three momenta and **unnormalized** polarization, the coefficient of the product of four independent parameters.

For $T=TZ$ let $c_i=c_i(T)$ be its Chern classes. The normal complex doublet is $E=K_Z^{1/2}\otimes\mathbb C^2$ with $K_Z$ the canonical bundle. For opposite spin weights $\pm u$ write $n=c_2(E)=c_1^2/4-u^2$. The [inflow and free index](inflow.md) give
$$
 c_4(T\oplus E)=c_2 n-c_1c_3,\qquad
 I_8^{\rm zm}(Q_5)=
 \frac{Q_5^3n^2-Q_5(c_2n-c_1c_3)}{24}.
$$

**What the graphs determine.** The two [seven-cycles](CYCLES.md) evaluate the four-current anomaly after inserting the three tangent translations. The first uses four commuting currents. The second uses two currents and two odd inputs, with all momenta in a plane. The planar chain includes the factor $-1/8$ in the linked calculation.

| Contribution | Commuting | Coplanar |
|---|---:|---:|
| One [free tensor four-gon](heat.log) | $1$ | $0$ |
| [Shifted adjoint four-gon](m5_heat.log) | $-26$ | $0$ |
| [Linear tensor exchange](branch.md) at unit squared physical charge | $12$ | $-1$ |
| $Q_5$ tensors with the tensor-branch charges | $Q_5^3$ | $-(Q_5^3-Q_5)/12$ |

Every positive-loop holomorphic heat graph on these four waves contains the momentum determinant to at least the loop power, including arbitrary finite holomorphic current words. Thus **no sum of these loops and exact background counterterms can reproduce the second value at $Q_5\ge2$**. Every separately closed sum at loop numbers at least two pairs to zero on both cycles. See the [all-order proof and hypotheses](CYCLES.md#all-positive-loop-numbers). The eight-term cycle is essential if counterterms need not be covariant.

### Supersymmetric completion

The [translation calculation](ward/REVIEW.md) keeps all linear vector fields, constant currents and odd jets. For continuous cohomology with trivial complex coefficients,
$$
 \dim H^7_{\rm cont}(E(3|6),\mathbb C)=57-53-2=2 .
$$
The even restrictions distinguish the two classes. Write $P,Q$ for the two integer columns of [currents.txt](currents.txt), with [contraction rules](currents.md). Their even restrictions are the four-wave evaluations of $48n^2$ and $12(c_2n-c_1c_3)$. Hence the stack class is uniquely fixed by the even anomaly as
$$
 \frac{Q_5^3}{1152}[P]-\frac{Q_5}{288}[Q].
$$
The actual four-gon equals $(P-4Q)/1152$ on **every** component, including the odd slots. For the [independent frame](ward/frame.in), its first two columns after the seven input labels are the lifts of $16n^2$ and $4(c_2n-c_1c_3)$. The tensor four-gon gives the first divided by $384$ minus the second divided by $96$. The [tree square](M5_GS.md) is $-1/8$ of that first column. Combining the loop and tree with the [matched squared coupling](branch.md#tensor-branch-charges) gives the first column times $Q_5^3/384$ minus the second times $Q_5/96$. This last equality holds before passage to cohomology in that frame.

### From a separated brane to a line

In the [unit-flux source calculation](M5_TRANSFER.md) the $i$th brane in decreasing position has $dH_i=\rho_i n$ with $\rho_i=(Q_5+1-2i)/2$. On a primitive tensor mode the free two-point function fixes the field conversion $b$ and the local gauge variation fixes the linear coefficient $\lambda_i$,
$$
 b^2=-\hbar(2\pi i),\qquad
 \frac{\lambda_i}{b}=-\frac{\rho_i}{2(2\pi i)^2},\qquad
 \lambda_i^2=-\frac{\hbar\rho_i^2}{4(2\pi i)^3}.
$$
The last equality reproduces the required tree coefficient independently of stack anomaly matching. This uses the abelian Bianchi law, the coupled chirality and the linear current ansatz. A nonlinear transfer from coincident branes is open.

For nonzero transverse weights $x,y$, [compact descent](M5_LINE.md) gives the level $\kappa$ of the line current in each orthonormal direction and the total Heisenberg stress tensor central charge of the stack,
$$
 \kappa=\frac{\hbar xy}{(2\pi i)^3},\qquad
 c_L=Q_5+(Q_5^3-Q_5)\frac{(x+y)^2}{xy}.
$$
[Independent cutoffs and modes](radial.md) give the same answer. Removing the free centre subtracts one. At equal weights $c_L=4Q_5^3-3Q_5$, and at opposite weights the current improvement vanishes but extra constant modes survive.

### Oriented M2 endpoints

On the separated branch let $\alpha_i=e_i-e_{i+1}$ be the charge direction from the incoming end on sheet $i$ and the outgoing end on sheet $i+1$. With $\lambda_0=-b/[2(2\pi i)^2]$, the [Bianchi law and the surface exponential](M2_CHARGE.md) both give simple-pole charges $-2\lambda_0 y\,\alpha_i$ and $-2\lambda_0 x\,\alpha_i$ for boundaries on planes $z_1$ and $z_2$. Their [screening residues](screening.md) fix the ordered Miura product
$$
 :\!\prod_{\substack{1\le j\le Q_5\\\mathrm{sheet\ order}}}
 (d\partial+J_j)\!:,\qquad d=-2\lambda_0(x+y).
$$
Here $J_j$ is the current on sheet $j$ and derivatives act to the right. Both residues also annihilate the [fractional product](fractional.md) at every order. At $x+y=0$ the [neutral joint kernel](resonance.md) in the Heisenberg vacuum has exactly the ordered basis of derivatives and normal products of the $Q_5$ ordinary coefficients.

For three sheets with the free centre removed, the [cubic current](spin3.md) has a sixth pole in its self-product with coefficient $\kappa(12d^2-\kappa)(15d^2-4\kappa)/9$. At $x/y=-5/3,-3/5$ only poles two and one survive. At $x/y=-4/3,-3/4$ the fourth pole also survives. These calculations use the charged Heisenberg factor of the boundary and impose no simple quotient.

### Compact M2 chains

For the $z_1$ boundary put $N=Q_5$ and $a=-1-y/x$. Take a chain of adjacent endpoints with opposite total charge at the origin. If $\ell=Na+1$ is an integer at least two and $a$ is nonintegral, its [compact period](PERIOD.md) equals the [$\partial^{-1}$ coefficient of the fractional operator](chain.md) divided by the rising factorial $(-(N-1)a)_\ell$. This is a nonzero singular state in the [vacuum radical](radical.md). A contour keeping every insertion distinct exists for this state exactly when $\gcd(N,\ell-1)=1$.

At [positive integer order](INTEGER.md) the same chain instead produces $N-1$ independent highest states outside the ordinary vacuum algebra. In a basis of successive differences, the same-plane screening matrix is the type-$A_{N-1}$ Cartan matrix. The opposite-plane screenings all vanish.

At $y/x=-(N+M)/N$ with $M$ a positive integer, [exchange $x$ and $-x-y$](rank.md) and use $M$ sheets. Dividing each ordinary current algebra by its single fractional residue gives isomorphic algebras before taking simple quotients. At integral order that ideal is zero. The maps preserve the centre and the stress tensor. With the centre removed,
$$
 c_L=-\frac{(M-1)(N-1)(M+N+MN)}{M+N}.
$$

### Ground charges

The quotient is simple at [coprime ranks](zhu.md) and [arbitrary common divisor](descent.md). The latter proof uses the [affine presentation](simple.md), [integral reflections](twist.md) and [the reduced adjoint](adjoint.md). With the centre removed, the [zero-mode spectrum](common.md) is reduced of dimension $\gcd(N,M)-1$. It has $\binom{N+M}{N}/(N+M)$ distinct irreducible ground characters in the coprime case. The [integer segment test](segments.md) gives the allowed charges, their lowest weight and the two distinct plane spectra at ranks four and six.

At $g=\gcd(N,M)$ the [vacuum growth exponent](growth.md) is $(NM-N-M+g^2)/(N+M)$. Generic charges on each component give a product of $g$ primitive simple characters and $g-1$ boson characters. For stacks of sizes six and ten, the real ground minimum lies $1/32$ below the minimum accessible with integer segments.

### Fusion of endpoint sectors

At coprime ranks the [sheet determinants](fusion.md) give the fusion rules at every level and the number of incoming charges needed in each channel. The exchanged stack takes complementary roots of unity with a fixed sign. For three sheets the [two orders](channels.md) give independent three-point amplitudes in the repeated highest-root channel. The half turn exchanges the orders with phase $\exp(\pi\mathrm i(2-9/(M+3)))$. At $M=4$ the two distinct cubic charges of equal weight both have exchange $-1$.

For one reversed segment on every adjacent pair, the [ordered periods](valleys.md) give all three-point intertwiners with an arbitrary second input. The [finite representation bound](bound.md) and [wall tests](walls.md) give one amplitude per allowed root step and the number of positive affine labels minus one at unchanged charge. The [three-sheet formulas](general.md) evaluate the boundary ratios directly.

### Exchanges of several lines

The [two-line exchange](exchange.md) fixes the phases and the first multiplicity of every charge. [Braid matrices](braid.md) at any number of insertions follow from the two screened unit steps. The [four-point recoupling matrix](scatter.md) at every coprime pair is determined by two columns in the charge-even sector and a fixed three-dimensional charge-odd block when both ranks exceed two. The [two-sheet four-point function](recouple.md) also has a direct two-screening calculation. At all coprime $N,M\ge2$ the [four-point vacuum space has infinite projective braid image](infinite.md). The [charge-even braid image](closure.md) has full projective complex Zariski closure. For positive channel form it is dense in the projective unitary group. The odd image is finite. At $(2,3)$ the commutator of the first full turn and the next half turn has determinant one and trace $2+\sqrt5$.

### Gauging and higher levels

For the [shifted cotangent theory](M5_HEAT.md#local-perturbative-equation) of $E(3|6)$ with free tensor matter and the stated classical currents, a connected contact has at most one loop. The shifted adjoint cancels exactly 26 tensors. The [two higher classical currents](M5_HEAT.md#explicit-correction-at-arbitrary-gauge-functions) are needed off shell. At 26 tensors the flat local graph master equation holds at every order. An interacting tensor-branch anomaly of nonzero total squared Weyl vector cannot be cancelled by changing the number of these ghosts or free tensors.

Each [supergravity level](tower.md) $p\ge2$ contributes $-2(6p(p-1)+1)$ free four-gons in its shifted cotangent system. The result is an identity of local cochains. Its even restriction agrees with [Beccaria–Tseytlin (4.7)–(4.8)](https://arxiv.org/abs/1510.02685v4). The finite tower of such ghosts is distinct from the interacting M5 anomaly.

### Recompute

Run `bash replay.sh` here. The checks use Python 3, python-flint, SymPy, the repository's `htk` package and a C++17 compiler. Assertions must be enabled. [Ward check](ward.log), [word reconstruction](words.log) and [independent audit](ward/check.log), [heat](heat.log) and [field-strength replay](m5_heat.log), [cycle tests](cycles.log), [linear current](branch.log) and [sign control](m5_gs.log), [finite tower](restriction.log), [inflow](inflow.log), [source and line](transfer.log), [separate cutoffs](radial.log), [M2 source](m2_charge.log), [screenings](screening.log), [cubic](spin3.log), [fractional product](fractional.log), [singlets](resonance.log), [compact contours](period.log), [local currents](chain.log), [integral orders](integer.log), [quartic](radical.log), [rank exchange](rank.log), [ground states](zhu.log), [common divisors](common.log), [integer segments](segments.log), [maximal ideal](simple.log), [two rows](twist.log), [adjoint modes](adjoint.log), [all ranks](descent.log), [growth](growth.log), [fusion](fusion.log), [ordered amplitudes](channels.log), [three-sheet boundary ratios](general.log), [arbitrary rank](valleys.log), [first appearance](exchange.log), [braids](braid.log), [contour connection](recouple.log), [growing word](infinite.log), [four-point matrices](scatter.log), [closure and signatures](closure.log). The independent audits are AI calculations. [Source versions](sources.sha256) can be checked against the respective arXiv PDFs.
