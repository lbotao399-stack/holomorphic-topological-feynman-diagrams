# Higher currents as operators on the chiral Laurent modes

There is a constructive alternative to assigning a regular vector
field to each higher current. It applies at every finite $U(N)$
rank and on the entire chiral single-trace sector of lengths at
least two. It uses the [original factorial pairing](protected.md)
at both ends.

The result is an action by **external linear operators** on the
punctured fivefold. For a homogeneous divergence-free polynomial
vector field
$$
 Y=\sum_{i=1}^3 Y_i(\eta)\partial_{\eta_i},\qquad
 \deg Y_i=d\ge1,\qquad \sum_i\partial_{\eta_i}Y_i=0,
$$
the operator on a chiral mode of degree $p$ is
$$
 \boxed{\displaystyle
 {\cal R}_Y=-\frac{p!}{(p+d-1)!}\sum_i Y_i(\partial_w) w_i .} \tag{1}
$$
Here $w_i$ multiplies first. At $d=1$ this is the regular
[flavour action](protected.md). At $d\ge2$ the degree factor in
(1) is a radial integral. A single regular finite-order holomorphic
differential operator cannot implement even the shear
$Y=\eta_2^d\partial_{\eta_1}$ for all $p$. The construction
does not modify the [obstruction](higher.md) to an ordinary
unmarked cyclic operation. It supplies a different type of input.

## All normal one-fermion currents on the brane

For a commuting homogeneous polynomial $f$ of degree $p\ge2$
write $\operatorname{Sym} f(\gamma)$ for its matrix polynomial
with all orders of each monomial averaged, including repeated
letters. Set
$$
 O_f=\operatorname{Tr}(\operatorname{Sym}f(\gamma)),\qquad
 J_Y=\frac1\tau\sum_i\operatorname{Tr}
       (\beta_i\operatorname{Sym}Y_i(\gamma)),\qquad \tau=\tfrac12.
$$
Use the [matter and odd derivative conventions](../../../../sources/LLC_main.tex#L192)
and normal differential $d_\theta=\sum_i\eta_i\partial_{\theta_i}$.
The generating forms are $\operatorname{Tr}((d_\theta C)^q)$.
Moving the odd variables to the left before extraction, the label
for $O_f$ is $f(\eta)/p!$. To find the current label put
$$
 F(Y)=\sum_{i,j,k}\epsilon_{ijk}\theta_j\eta_kY_i(\eta).
$$
At $q=d+1$ the exterior-degree-one term of the generating form
is $qF(B)$ with
$B_i=\operatorname{Tr}(\beta_i(\sum_j\eta_j\gamma^j)^d)$.
Indeed a left derivative on the quadratic part of the superfield
has precisely the sign $\epsilon_{ijk}\theta_j\eta_k\beta_i$.
Cyclicity gives the $q$ identical choices for its position.
The factorial pairing gives
$$
 (F^*F(Y))_i
 =\sum_k\partial_{\eta_k}(\eta_kY_i)
   -\sum_j\partial_{\eta_j}(\eta_iY_j)
 =(d+2)Y_i-\eta_i\sum_j\partial_{\eta_j}Y_j .
$$
Thus $J_Y$ has label
$$
 \frac{F(Y)}{\tau(d+2)(d+1)!}. \tag{2}
$$
This label is closed by antisymmetry. The vector-field divergence
onto the homogeneous polynomials of degree $d-1$ is surjective
by termwise integration. Its kernel has dimension
$3\binom{d+2}2-\binom{d+1}2=(d+1)(d+3)$, exactly the dimension
of the closed labels with one exterior variable at $q=d+1$.
The displayed adjoint formula proves injectivity on the kernel.
Consequently (2) accounts for every normal one-fermion label in
these degrees before matrix trace identities.

## Exact physical action

On chiral single traces the full secondary operation satisfies
$$
 \{J_Y,O_f\}_{\mathcal I}=O_{Y f}\qquad
 \text{in quantum cohomology}, \qquad
 Y f=\sum_i Y_i\partial_{\eta_i}f. \tag{3}
$$
Both inputs are single gravitons. Thus the positive-order
secondary brackets vanish by the [common odd-difference argument](protected.md#absolute-secondary-bracket).
The first input is odd, giving a positive matter contraction.
Taking a trace derivative of a symmetrized polynomial gives
the symmetrization of its ordinary first derivative. Full matrix
completeness cancels the factor $1/\tau$ and yields the sum
$$
 \sum_i\operatorname{Tr}\big(
   \operatorname{Sym}Y_i(\gamma)\,
   \operatorname{Sym}(\partial_{\eta_i} f)(\gamma)\big).
$$
Only the relative order of the two groups of letters is left
to check.

Polarize each group separately as a power. Such powers span
the symmetric tensors in characteristic zero. There are now
only two scalar letters
$L=\sum_i a_i\gamma^i,\ M=\sum_j b_j\gamma^j$.
For an adjacent swap the difference $[L,M]$ is the classical
variation of $-\sum_{i,j,k}\epsilon_{ijk}a_i b_j\beta_k$
inside the trace. This follows from $Q_0 C=C^2$ in matrix
notation. All gauge terms cancel by cyclicity. Every such
primitive is exact for the required exchange also at positive
orders. In the [superfield derivative](../../../../sources/LLC_main.tex#L4797)
the odd factor from the fermion is the linear form with components
$\sum_{i,j}\epsilon_{ijk}a_i b_j$. Its product with either scalar
complement is zero by orthogonality to $a,b$. Two scalar complements
already have total exterior degree four in three variables.
The [fan formula](../../../../sources/LLC_main.tex#L4079) therefore
annihilates the primitive at all strictly positive orders.
Averaging all shuffles proves (3), including the full quantum
boundary statement.

Equation (3) describes a Lie action **on chiral classes**. The
commutator on these classes acts by $[Y,Z]$ because the ordinary
polynomial derivations do so, and their bracket preserves
divergence zero. No assertion about the cochain bracket of two
one-fermion currents is needed. The action is faithful in every
$U(N)$ rank. If $Y_i\ne0$, use $f=\eta_i^2$. Evaluating the
image at scalar matrices $\gamma^j=x_j{\bf1}$ gives
$2N x_iY_i(x)$, a nonzero polynomial. Set the other letters
and all jets to zero. Every classical boundary vanishes there,
which also precludes a formal quantum boundary with this constant
term. For $SU(N)$ the tree result additionally contains
$$
 -\frac1N\sum_i\operatorname{Tr}(\operatorname{Sym}Y_i(\gamma))
    \operatorname{Tr}(\operatorname{Sym}(\partial_{\eta_i} f)(\gamma)).
$$
The single-trace comparison above uses $U(N)$.

## The residue operator and its radial factor

Keep $P=\xi_{z_1}\xi_{z_2}$ and
$U=-2s^{-3}\iota_{\bar E}d^3\bar w$, where
$s=\sum_i w_i\bar w_i$ and
$\bar E=\sum_i\bar w_i\partial_{\bar w_i}$. The chiral label
corresponds to
$$
 L_f=\frac{1}{p!}\,f(\partial_w)U P.
$$
Consider fields independent of the tangent coordinates, with
polyvector factor $P$ and arbitrary normal barred forms.
On this subcomplex
$D=\bar\partial+t\Delta+N\{UP,-\}$ reduces to $\bar\partial$.
There are no normal vectors to differentiate, and the repeated
tangent bivector kills the flux bracket. Keep the direct sum of
the homogeneous spaces on which dilation $w\mapsto r w$
for $r>0$ acts by $r^{-3-p}$ on the entire barred form, $p\ge2$.
The modes $L_f$ have precisely these degrees.

The Weyl relations give the ordered substitution
$$
 \eta_i\longmapsto\partial_{w_i},\qquad
 \partial_{\eta_i}\longmapsto-w_i,\qquad
 [-w_i,\partial_{w_j}]=\delta_{ij}.
$$
In particular $-\sum Y_i(\partial_w)w_i$ preserves the operator
brackets and increases $p$ by $d-1$. Moving each $w_i$ to the
left gives the same sum since $Y$ has zero divergence.
For $Y_i=\sum_j A_{ji}\eta_j$ this operator is $V_A$.
To retain the **given** factorials at input and output one
must conjugate the substitution by multiplication by $1/p!$
on degree $p$. This gives (1). For $d\ge2$ the scalar in (1)
is itself a single operator independent of the chosen input
degree. With $\delta_r(w)=rw$, apply first
$$
 \int_0^1 \frac{(1-u)^{d-2}}{(d-2)!}\,
            u^{-3}\delta_{1/u}^*\,du.
$$
On such a form this integral has multiplier
$\int_0^1 u^p(1-u)^{d-2}du/(d-2)!=p!/(p+d-1)!$.
The radial integral and the holomorphic operator commute with
$D$ on the indicated subcomplex. For a second field $Z$ of
degree $e$, either order of the two operators contributes
$p!/(p+d+e-2)!$. The Weyl commutator thus gives the cochain
identity
$$
 [\mathcal R_Y,\mathcal R_Z]=\mathcal R_{[Y,Z]}.
$$

## The explicit boundary

For each normal coordinate put
$$
 a_i=s^{-2}\iota_{\partial_{\bar w_i}}\iota_{\bar E}d^3\bar w .
$$
It satisfies $\bar\partial a_i=w_iU$. Indeed the derivative of
the double contraction is $-2\iota_{\partial_{\bar w_i}}d^3\bar w$.
Also
$$
 \bar\partial s\wedge
 \iota_{\partial_{\bar w_i}}\iota_{\bar E}d^3\bar w
 =w_i\iota_{\bar E}d^3\bar w
      -s\iota_{\partial_{\bar w_i}}d^3\bar w.
$$
The terms with a single constant-vector contraction cancel.
Writing $m=p+d-1$, commute $w_i$ to the right through $f(\partial_w)$.
The result is
$$
 \boxed{\displaystyle
 \mathcal R_Y L_f =
 L_{Y f}
 -D\left(\frac{1}{m!}
       \sum_i (fY_i)(\partial_w)a_i\,P\right).} \tag{4}
$$
The primitive has the required scaling since $a_i$ has degree
$-2$. For $d=1$, $\partial_{w_j}a_i=
\bar w_j\iota_{\partial_{\bar w_i}}U$, reproducing exactly the
angular Cartan primitive in the [linear comparison](protected.md).
For $Y=\eta_2^d\partial_{\eta_1}$ and $f=\eta_1^p$ the
unscaled fermion current of the [higher test](higher.md)
is $\tau J_Y$. Reversing inputs gives coefficient $-p\tau$
on the symmetrized word, as required.

## Why the radial factor is necessary

Even allowing arbitrary regular holomorphic coefficients, no
one finite-order holomorphic differential operator on the
chiral coefficients has the required action for this shear
at every $p$ when $d\ge2$. Multiply the input and the desired
answer by $p!$. The desired coefficient of
$[\partial_{w_1}^{p-1}\partial_{w_2}^d U]$ on input
$[\partial_{w_1}^p U]$ is
$$
 \frac{p\,p!}{(p+d-1)!}.
$$
Take a Taylor term $w^\delta\partial_w^\alpha$ of a putative
operator. Laurent multiplication requires
$\delta=(\alpha_1+1,\alpha_2-d,\alpha_3)$, so the coefficient
is zero unless $\alpha_2\ge d$. Otherwise the multiplier is
$$
 (-1)^{|\delta|}
 \frac{(p+\alpha_1)!}{(p-1)!}\,
 \frac{\alpha_2!}{d!}\alpha_3! .
$$
Only finitely many derivative multi-indices occur. Thus even
for an infinite Taylor series the total is polynomial in $p$.
The required function is not polynomial for $d\ge2$ because
the factor $p+1$ in its denominator does not cancel. The
argument also gives the minimum derivative order $d$ if one
allows a degree-dependent scalar as in (1). Any correction
by a full $D$-boundary at the chosen primary Laurent degree
has zero residue there by the [pole argument](protected.md#normal-laurent-modes-and-their-coefficient-pairing).

This proves a precise distinction between the given external
operators and an unmarked bulk interaction. The radial integral
implements a change of degree in the fixed linear dictionary.
No extra coupling, dynamical exchange, or value of a new graph
has been inferred from it.

## Exact checks

[Program](fourier.py) · [Receipt](fourier.json)

The program uses monomial divergence-free bases through degree twelve.
At each degree these consist of $Y_i=\eta^\alpha$ with $\alpha_i=0$,
and two differences over each monomial in the image of divergence.
It checks the closed labels and their adjoints. For ranks one
through four it evaluates 128 matrix derivatives in the ordered
matrix-unit basis, then 10,408 adjacent exchanges. The correction
is nonzero on 972 words.

For an independent angular check write $v=\bar w$. Every
holomorphic differentiation of $s^{-a}$ multiplies by a component
of $v$ and lowers the radial power by one. After clearing
$m!s^{p+d+3}$ in (4), the program compares every coefficient in
$w,v$, using the barred curl of the proposed primitive. On
15,440 pairs this agrees with a separate calculation on Laurent
monomials. It also checks 1,694 radial compositions by expanding
the radial integrand and 35,344 Lie identities.

~~~sh
python3 -B fourier.py | cmp - fourier.json
~~~
