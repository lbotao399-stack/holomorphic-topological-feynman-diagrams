# Independent review of the all-order transverse equation

**Verdict.** I find the [transverse proof](../../explore/physics/anomalies/ks-exchange/transverse.md)
valid for the specified integrated holomorphic local contact equation
on flat $\mathbb C^3$. This includes arbitrary external gauge letters,
arbitrary divergence-free primary vector letters, and every string
order for the calibrated action. The argument applies to a complex
simple gauge algebra whose adjoint quartic is a nonzero multiple of
the square of the chosen metric. It includes $\mathfrak{so}_8$ with
the defining trace. In particular, a nonzero correction to a pure
vector cubic is essential in the $\mathfrak{so}_8$ calculation.

I reviewed the consistency equation, normalization and allowable
local terms separately from the [four-open check](2026-12-13-exchange-scope.md).
I also recomputed the mixed partitions and every four-vector tree
and box coefficient.

## Why the restriction survives sewing

The [type-I fields and Poisson kernel](https://arxiv.org/pdf/1905.09269)
in (28) and (76) permit only two primary rank-one polyvectors at
the ends of an internal closed line. The extra closed tensor at
momentum $y$ is $\rho\det(\cdot,\cdot,y)$. Fix either covector
input. The resulting vector annihilates $y$, including at $y=0$.
Thus any substitution into the inner graph gives an allowed input,
independently of what was contracted at the far end. Derivatives
of a polynomial vertex are already included as half-edge momenta
before taking any boundary value. A term containing the divergence
of one vector argument gives zero there. This also explains why
different extensions of the corrected sphere away from transverse
waves have identical restrictions throughout the proof.

The linear differential $\bar\partial+u_{\rm desc}\partial_\Omega$
vanishes on the holomorphic ghost waves in question. Neither
descendant propagation nor a linear insertion of a descendant
can occur in this restricted equation. Interactions containing
external descendants or other background letters require additional
tests when those letters are turned on. The proof uses the fixed
kinetic and heat prescription. It does not determine an off-shell
action on all closed fields or a global quantization.

## Integrated Stokes and its order filtration

The required identity is the consistency of the **first potentially
nonzero** obstruction. It does not require a previously nilpotent
quantum operator.

* On a connected five-label graph with $L$ cycles and $3L+2$
  edges the current form has degree $3L$ on a domain of dimension
  $3L+1$. The polynomial factor may depend on all currents. Its
  differential is a combination of cotree current differentials
  and wedges to zero. The ordered-ratio compactification used in
  the [three-dimensional current proof](../../explore/six-d-Q3/direct-color/README.md)
  extends to every such polynomial. Greedy trees saturate every
  prefix forest rank simultaneously. After removal of the common
  monomial the denominator is bounded away from zero on the cube.
* A surviving inside block with $b$ cycles must have $3b+1$ edges.
  Forest restriction and quotient tree selection factor the current
  solutions there. Quotient currents have no inside derivatives.
  Two nontrivial inside components lose a relative scale, while an
  omitted internal edge gives a quotient self-loop. Both yield zero.
  Connected induced cuts include the one-edge trees and the
  complementary terminal cubic. Omitting either family would
  invalidate the recursion.
* In face-adapted order the outward sign $(-1)^{3b+2}$ cancels the
  sign $(-1)^{b(2h+1)}$ of crossing the inside cotree with the outer
  tree, where $h=L-b$. The current-to-kernel conversion is
  $(-1)^{L(L+1)/2}$, so including the heat sign leaves the multiplicative
  current-form factor $(-N)^L$, $N=1/(8\pi^3)$. Moving the outer
  $2h+1$ odd triples before the first $2b+1$ inside triples gives
  one common minus. This is independent of the species. The closed
  pairing is symmetric under reversing both the endpoints and $y$.
  Labelling vertices first gives
  $\binom{2L+3}{2b+2}/(2L+3)!=1/[(2b+2)!(2h+1)!]$.
  All edges crossing the cut bind to distinct inside flags. These
  counts give the polarizations of the inner and rooted outer sums.
* For clarity, let $d,v,t$ count outer disks, spheres and corrected
  spheres, with $t$ included in $v$. Let $s$ count closed spokes and
  $j$ count ordinary exterior vectors. The added power of the string
  coupling is
  $h+(d+v+j-s)/2+t$. If deleting the root left $r$ ordinary
  components, the edge inequality applied to each with the root
  restored gives $2(3h+1)\le3(2h+1)-r$. Hence $r=1$ and $s\le h+1$.
  For $h>1$ the added power is positive. At $h=1$ equality would
  require $s=2$ with no vertex carrying a closed flag. At $h=0$
  the only zero-power operations are the gauge cubic on an open
  spoke and a disk on a closed spoke.

Thus, after lower orders have vanished, there are two possible
leading variations. One inserts a gauge bracket. The other inserts
the response of a disk on two gauge letters into a vector slot. On
a covector $z$ its scalar is
$\rho H\kappa(X,Y)\det(q-p,z,p+q)$.
At fixed $p+q\ne0$ varying $p$ spans the full annihilator plane.
All signs of the first operation agree with the ordinary alternating
gauge differential up to a common sign. The two operations never
need to cancel against one another in the induction because the
one- and three-vector coefficients vanish separately.

## Homogeneous local vertices and starting coefficients

For a four-letter graph with $m$ external vectors and string order
$n$ the holomorphic momentum degree is $3n-2m$. For a cubic action
at power $\lambda^r$ with $m$ vectors it is $3(r+1)-2m$.
Only cubic actions occur on these degree-one holomorphic ghosts
under threefold integration. Three conserved momenta span at most
two dimensions, so every derivative beyond the vector contractions
would require a zero momentum determinant. This excludes higher
open and disk corrections. Two vectors and a single gauge letter
are excluded by colour. For three vectors the primary determinant
has degree zero at $r=1$. At $r=2$ each vector must pair once with
a momentum, and transversality leaves only one such product up to
sign. At $r>2$ there is no further cubic in this homogeneous model.

In the notation of the proof the adjoint quartic is
$48a\kappa(X,X)^2$, and $C_A$ is the adjoint quadratic index in
the same metric. The [tree calibration](2026-12-13-exchange-scope.md)
gives $\rho H^2=2aN$. The [mixed calculation](../../explore/physics/anomalies/ks-exchange/mixed-check.md)
gives the remaining equations
$$
 -4H^2+2\rho B H=0,\qquad
 -NH^2 C_A/6-2\rho T H=0 .
$$
Consequently $B=2H/\rho$ and $T=-NH C_A/(12\rho)$ for the
**polarized** sphere. The last term is an action correction at
$\lambda^2$. Taking the bare sphere alone misses the mixed box.
These are relative normalizations in this prescription, with
freedom to rescale the closed field.

## Completeness of the induction

A three-vector term has one gauge label and vanishes by simplicity.
A one-vector term has three gauge labels. I checked the root argument
in the proof, including the need for invariance under the Chevalley
involution in addition to infinitesimal invariance. The metric is a
multiple of the Killing form, and every gauge contraction has this
stronger invariance. Thus the only possible colour is the bracket
cubic. Symmetrizing the momentum factor against it gives either
the vector applied to its own momentum or an alternating linear
combination of three momenta. Both vanish.

For zero vectors, after the order-one calibration, the ten
complementary minor powers are independent at every $n\ge2$,
including $n=2$. For two vectors at $k,l$ the leading gauge
identity makes the remaining scalar $g(p)$ additive. It is polynomial
and therefore linear. At $n\ge4$ the factor $\det(k,l,p)^{n-2}$
then forces it to vanish. This uses simultaneous frame covariance
of the polynomial and its vector arguments. At four vectors the
spanning property of the disk response finishes the argument.
These steps first apply on independent frames and extend by
polynomial continuity. Zero individual momenta can be perturbed in
their annihilator and compensated at a nonzero momentum while its
polarization varies continuously. Derivative-free identities at
zero momenta are the ordinary tree identities.

## Independent gravity replay

The [separate check](2026-12-13-transverse.py) contracts the two
epsilon tensors at each closed vertex and outgoing edge separately.
It evaluates every labelled sphere tree before dividing by eight.
For the boxes it uses 35 strictly positive simplex points
$x_i=(1+j_i)/8$ with nonnegative integer $j_i$ summing to four.
At the integer-scaled points $8x$ the weights for the five sorted
patterns $0004,0013,0022,0112,1111$ are
$(79,-68,142,-12,2)/860160$. The script checks the moment
$\prod_i m_i!/840$ on all 35 degree-four monomials. This determines
every box product because the four currents are linear on the
normalized simplex. All sixteen independent polarization tests
agree entry by entry with the
[primary-vector receipt](../../explore/physics/anomalies/ks-exchange/transverse.json).

For the defining trace on $\mathfrak{so}_8$ the multipliers in units
$NH^4$ are $28$ for the open box, $16$ for the closed box, and
$2$ for the double correction. With $R$ the unscaled corrected
tree tensor they give $(-28/15-16/120+2)R=0$. For the general
simple factorized case the replacement of $2$ by
$(\dim\mathfrak g+2)/15$ follows from the adjacent and separated
Casimir contractions in the proof.

Run `python -B 2026-12-13-transverse.py` here with NumPy.

## Subsequent minimal-sector lift

I also reviewed the [minimal extension](../../explore/physics/anomalies/ks-exchange/minimal.md)
and replayed `minimal.py` and `koszul.py` in that directory.
The restriction above is lifted for the **entire minimal type-I
threefold complex** by a separate argument. The bound
$k+l\le2$ from [the minimal theory, p. 14](https://arxiv.org/pdf/1606.00365#page=14)
and odd $k+l$ from [type-I parity, (76)](https://arxiv.org/pdf/1905.09269#page=28)
leave precisely the primary vector $\mu$ and the scalar descendant
$u_{\rm desc}\phi$. This additional result permits arbitrary
divergences, all scalar multiplicities and independent moving
scalar momenta subject to the one total conservation equation.

In the notation of the extension, varying the scalar in vertex $i$
of $V$ ordinary vertices has sign $(-1)^{i-1}$. Bringing its new
even word to the last vertex changes only the grounded determinant
by $(-1)^{V-i}$. The product is $-1$ since $V=2L+2$. Any attempted
spoke on the new divergence is zero. This proves
$dF(I)=-D_I(dI)$ including the scalar assignments. Stokes applies
to $D_I F(I)$ with each assigned scalar momentum included in its
vertex source. Thus $E=dI+F(I)$ satisfies $(d+D_I)E=0$.
A scalar cannot be consumed by a propagator. If multiplicities below
$s$ have vanished, this identity at multiplicity $s-1$ gives
$dE_s=0$. At zero one needs exactly the transverse vanishing instead.

The [labelled polynomial proof](../../explore/physics/anomalies/ks-exchange/koszul.md)
resolves the scalar differential after momentum conservation,
including the all-closed case. The coordinate choice there changes
no physical field. It supplies a local primitive with the required
derivative degree. Equivariance follows on each finite homogeneous
piece, and the exponent bounds ensure only finitely many terms at
each fixed string order. This is a formal recursion, with no claim
of convergence.

For an independent check of the leading scalar distributions, set
$z=\lambda\phi$. The three generating functions in the extension
satisfy
$$
 f'=fg,\quad 2f'g=fg',\quad \rho b=2g,\quad g'=2g^2,
 \quad b'=\rho b^2 .
$$
For a given scalar label the weight at either end of the one-vector
tree is proportional to $f'g$ or $fg'$, hence its weighted shares
are $1/3$ and $2/3$. This kills the moving scalar term
$2Q_f-Q_g$. On identical weighted vertices the mean shift is half
the total momentum for the tree and one quarter for the box.
Terms with two shifts in the same determinant cancel by interchanging
those two assignments. The two resulting multipliers obey
$g^2=f^4/4$, preserving the calibrated four-gauge cancellation.
The sphere coefficient $b^{(s)}(0)=s!/\rho$ agrees with the
genus-zero multinomial at three primary vectors and $s$ scalar
descendants. The first two polarized gauge coefficients at one and
two scalars are $1/2$ and $3/4$, matching the
[repository disk convention](../../explore/type-i/descendant-second-disk/README.md).

For the first quantum mixed term, retain the divergence in each
disk momentum difference. At vectors $u,v$ of momenta $k,l$ the
sum of the mixed box and the alternated sphere correction is
$$
 \frac{NH^2C_A}{12}\,\kappa(X,Y)
 \big(u(k)v(k)+u(l)v(l)\big)\det(k,l,p).
$$
The two placements in the scalar differential of the displayed
local correction in the extension give its negative. This checks
the sign away from the transverse subspace. The seven scalar
multiplicities and nine unrestricted vector coefficient checks
passed independently of the all-arity exactness proof.

The verdict for this extension is affirmative in the minimal flat
holomorphic local problem. Higher nonminimal string towers, curved
backgrounds and the distinct twistor and eleven-dimensional
requirements remain outside this review.
