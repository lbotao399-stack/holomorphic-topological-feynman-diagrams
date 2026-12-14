# Quadratic currents and the obstruction to lifting their action

Two commuting physical currents act on every single-graviton
generating form by regular symmetries of the punctured bulk.
This action **does not lift to a Lie algebra map** to the primary
bulk symmetry cohomology at nonzero flux. Even an arbitrary
change of the regular symbols is allowed if it preserves the
actions on the generating forms. The test already works with
polynomial tangent labels of degrees two and one.

There is also a second test, for the convention that maps
individual coefficient extractions back to states by the
factorial pairing. In that convention **one quadratic current**
requires a length denominator. We give its exact radial
formula on the chiral sector below.

Throughout use the perturbative unitary theory at every $N\ge1$.
On the bulk side we use the differential, bracket and lift
of [the symmetry extension](extension.md). The comparison
requires the given linear action on the single gravitons and
a bracket of charges in bulk cohomology. There is no obstruction
here to comparing only the action modulo angular modes, or
to a map that changes the linear dictionary or the bulk
operations. No claim about the full quantum bulk differential
is needed.

## Physical operations

Use the [ordered superfield](../../../sources/LLC_main.tex#L4772)
with constant term $c'=\mathrm i g c$, top coefficient
$b'=b/(\mathrm i g)$, and $\tau=1/2$. For each cyclic order
$(i,j,k)$ of $(1,2,3)$ take
$$
 J_i=\frac1\tau\operatorname{Tr}(\gamma^i b'+\beta_k\beta_j)
     = [\theta_j\theta_k]\,
       \frac{\operatorname{Tr}((\partial_{\theta_i}C)^2)}{2\tau}.
                                                               \tag{1}
$$
Extract in the indicated cyclic order with odd coordinates on
the left. The normalization gives, for any tangent polynomial
$h(x)$, the following signed rooted bracket on a single
graviton of length $p$. Set $y_i=d\theta_i$ and
$d=\sum y_i\partial_{\theta_i}+\sum dx_a\partial_{x_a}$. Then
$$
 G_p=\operatorname{Tr}((dC)^p),\qquad
 \boxed{\displaystyle
   \{J_i(h),G_p\}_{\mathcal I}
              =-d(h\partial_{y_i}G_p),\qquad
   \{J_i(h),J_j(l)\}_{\mathcal I}=0 .}                        \tag{2}
$$
A tangent polynomial at the first insertion denotes Taylor
coefficients of the [rooted plane-wave convention](../annular-handle/unmarked/regular-action.md#momentum-and-the-marked-jacobi-identity).
At a moving root the wave includes its value there. Thus every
derivative of a letter at the root differentiates the whole
replacement, including $h$. No integral over a noncompact
plane is implicit.

In fact (1) is even. The
[inverse pairing](../../../sources/LLC_main.tex#L1563)
gives the odd substitution
$$
 (c',\gamma^j,\beta_j,b')
    \longmapsto h\big(\gamma^i,\sum_k\epsilon_{ijk}\beta_k,
                       -\delta_{ij} b',0\big).
$$
Here $\{b',c'\}=1$ in a normalized color component and the
left derivative in the matter pair has a minus sign. The
metric in the trace cancels $1/\tau$. The substitution on
$C$ is $h\partial_{\theta_i} C$. Passing through $d$ costs one
minus sign. The result on $G_p$ is
$-p\operatorname{Tr}(d(h\partial_{\theta_i} C)(dC)^{p-1})$,
giving (2). On $J_j$ the two terms cancel by cyclicity.
Every positive order vanishes by the
[common odd-difference proof](../annular-handle/unmarked/protected.md#absolute-secondary-bracket),
since both inputs are coefficients of single gravitons.
This also handles jets and the plane-wave parameters. The
substitution preserves independence of the undifferentiated
ghost.

## Faithfulness on the angular states

For the comparison of **generating forms**, use
[the Laurent convention](../annular-handle/unmarked/bulk-gravitons.md#the-three-slots).
Here angular derivatives of $U$ are recorded by $y$,
$P=v_1v_2$ is recorded by $1$, and $\Delta$ becomes $d$.
Multiplication by a regular symbol $A$ acts by the following
operator $I_A$ on forms, keeping the given order:
$$
       x_a\mapsto x_a,\quad \theta_i\mapsto\theta_i,\quad
       w_i\mapsto-\partial_{y_i},\quad
       v_a\mapsto\partial_{dx_a}.
                                                               \tag{3}
$$
The $w$ rule follows by differentiating $w_i U=0$ in angular
cohomology. The tangent rule follows from the images
$P,v_2,v_1,1\mapsto1,dx_1,-dx_2,-dx_1dx_2$.
For even divergence-free $A$ its bracket on closed angular
forms is $-d I_A$. Its flux correction has barred degree one,
so its bracket with an angular input has barred degree three
and is exact. Extra angular terms act trivially. A scalar also
acts trivially. In particular (2) is exactly the action of
$$
                            A=-h w_i.                          \tag{4}
$$

We prove that these are the **only** symbols with this action
modulo a scalar. This also proves the all-degree faithfulness
test left at finite weights in [Section 3 of the earlier
calculation](REPORT.txt). We allow all divergence-free
regular primary symbols in that calculation, including ones
of arbitrary degree in $(w,v)$.

First the physical generating forms test all homogeneous closed
polynomial forms of every degree $p\ge2$. At coincident scalar
color values let $C$ take values in the center, with arbitrary
jets and independent exterior coefficients. The classical
differential then vanishes. Every positive fan has surviving
interaction letters contracted with structure constants, hence
also vanishes on central jets. Alternatively for identities
regular in the perturbative parameter it suffices to take the
classical coefficient. The resulting $G_p$ is $N(dC)^p$.
Polarize $C$ into arbitrary homogeneous polynomial functions
with independent parameters making each summand odd. Extracting
the parameter product gives $N p!$ times their exact one-forms
multiplied in order, up to the sign of ordering the parameters.
Every closed form of positive degree is exact by contracting
the Euler vector field and dividing by total degree, including
differentials. Differentiating a coefficient times a product of
coordinate differentials expresses it in this span. Constants
of $C$ need never be used. Thus no assumption about independence
of multitraces at finite rank enters.

Take a symbol of degree $m\ge1$ in $(w,v)$. Different degrees
have distinct output form degrees, since the action shifts
degree by $1-m$. On closed forms of sufficiently high degree,
the output cannot be removed by any flux boundary. Indeed the
regular-to-angular bracket with $PU$ differentiates $U$ at
most once, and contributes at most one $dx$ when differentiating
$P$ instead. Thus all outputs of degree at least two survive
at $t=0$. The minimal primary rank imposes no further
restriction on closed forms, as in the Laurent convention
above. A zero action therefore implies
$$
                          d I_A d=0                            \tag{5}
$$
on forms of arbitrarily high degree, more precisely on every
form above a fixed degree. This forces the polynomial
differential operator itself to vanish. Commute repeatedly with
multiplication by the commuting $y_1$ to isolate its highest
$\partial_{y_1}$ order. The resulting operator still vanishes
on the high degrees, and now commutes with multiplication by
$y_1$. Multiplying any input by a high power of $y_1$ proves
vanishing on all inputs, since multiplication by $y_1$ is
injective. Descend in the derivative order.

For the last step write $z=(\theta_1,\theta_2,\theta_3,x_1,x_2)$
and $Y=dz$. Normally order coordinate multiplications before
derivatives. Multiplication and differentiation in the odd
variables are independent in this order, since for one variable
$1,\theta,\partial_\theta,\theta\partial_\theta$ form a matrix
basis and one can take tensor products. In (5) keep order two
in the base derivatives $\partial_z$. The term from moving
$I_A$ past $Y_i$ without contraction vanishes by $d^2=0$.
The remaining terms, up to individual signs, are
$$
                  Y_j [I_A,Y_i]\partial_{z_j}\partial_{z_i},
                                                               \tag{6}
$$
with the graded commutator. The coefficients of that commutator
have no $Y$
multiplications other than the indicated $Y_j$. For any
$i$ choose $j\ne i$ among the three commuting $y$ slots.
The coefficient of the indicated base derivative with this
specific left multiplier $Y_j$ isolates $[I_A,Y_i]$. This
holds even for an odd $Y_i$. It follows that every such
commutator is zero. Hence $I_A$ has no derivatives, impossible
for nonzero $A$ of degree $m\ge1$. At degree zero the only
regular symmetry is a constant, since the flux condition
requires $dA=0$. The proof works degree by degree for formal
sums whenever the action is defined.

An enlargement to unrestricted Schouten cycles at $t=0$ also
cannot help. If $A$ has nonzero divergence, the extra term on
closed angular forms is $I_{\Delta A}$ for even $A$.
The zero-operator test becomes $(d I_A-I_{\Delta A})d=0$.
The new term has at most one base derivative on the input,
so (6) is unchanged. In the flux condition $[F,A]=0$ in
angular cohomology, the degree-one output is still $-dA_0$
for $A_0$ of degree zero in $(w,v)$, as all positive degrees
give outputs of degree at most zero on the label $1$ of $F$.
Thus the only remaining ambiguity is still scalar. The same
argument works in odd parity with the overall bracket sign.

Consequently a Lie comparison on the commuting physical
currents with action (2) would lift (4), up to constants, through
the regular-symbol map. Take $i=1,h=x_1^2/2$ and $j=2,l=x_2$.
The two signs in (4) cancel. The inevitable component of the
bracket of their lifts at $x=0$ is
$$
                        \frac{N^2}{2}dx_1\,d\theta_3,
$$
by [the section obstruction](extension.md#splitting-and-failure-of-splitting).
This contradicts (2). In particular no higher nonnegative
descendant or formal quantum terms can fix a comparison with
these constant terms. This argument compares charges as bulk
classes. The action on angular states alone factors through
the quotient by the abelian angular ideal and is consistent.

## Extracting a state with the factorial pairing

In the [coefficient convention](../annular-handle/unmarked/fourier.md#all-normal-one-fermion-currents-on-the-brane)
a homogeneous polynomial $f(y)$ of degree $p\ge2$ labels
$\operatorname{Tr}\operatorname{Sym} f(\gamma)$ by $f/p!$.
Apply the **constant** current $J_i$ to this physical operator.
Its one-fermion vector coefficient is
$Y_k=\sum_j\epsilon_{ijk}\partial_j f$. It is divergence-free
and of degree $p-1$. The one-fermion pairing gives the exact
output label
$$
            \frac{\theta_i p f-y_i\sum_j\theta_j\partial_j f}
                 {(p+1)p!}.                                   \tag{7}
$$
Indeed the sum over the two alternating tensors leaves precisely
the numerator, and there is no $1/\tau$ on this one-fermion
trace. The labels are detected even at rank one by using
arbitrary central scalar and fermion values.

One regular operation produces the numerator. Put
$$
            B=\theta_i\Big(\sum_a x_a v_a-\sum_j w_j\theta_j\Big).
$$
Its two divergences cancel. Multiplying the chiral label
by this symbol gives $\theta_i\sum_j\theta_j\partial_j f$
in (3), so $-d I_B$ gives exactly the numerator of (7).
The missing factor $1/(p+1)$ is implemented by evaluating the
result at $t y$ and integrating $0\le t\le1$. Thus one radial
integral suffices for all the lengths in this chiral test.

No fixed regular Schouten symbol acts as (7) simultaneously
at all lengths. In fact in the $y$-degree-preserving output
on chiral inputs only a symbol of degree one in $(w,v)$ can
contribute with no $dx$. For such a divergence-free symbol
on $f=y_2^p,i=1$, its
$\theta_1 y_2^p$ coefficient after stripping $1/p!$ is a
constant times $p$. Equation (7) gives $p/(p+1)$, already
different in the ratio to $p$ at lengths two and three.
More generally any finite-order polynomial differential
operator on the labels would give a polynomial in $p$,
by the falling factorial derivative rule. This also applies if
a nonzero divergence adds a term of order zero. Even holomorphic
coefficients regular at the origin give this same test by
extracting the degree-preserving terms. No polynomial has
these values on all integers $p\ge2$.

The distinction between the two tests is essential.
In (2) the bracket acts on the generating form before
any extraction. In (7) the operator is extracted first
and the resulting trace is then assigned its state label.
These use different linear actions, as in the
[flavour calculation](../annular-handle/unmarked/protected.md).

The [integrated algebra](integrated.md) identifies a second
obstruction in the opposite direction, from the central relative
ghost charge on the brane.

## Exact replay

Run `python3 -B current-extension.py | cmp - current-extension.json`.
The script differentiates (1) in individual matrix units with a
fresh odd variable where appropriate, applies the inverse pairing
and varies ordered products. The 36 tests use noncommuting
two-by-two matrix polynomials, lengths two to four, all three
currents and four tangent polynomials. In a separate check the
factorial adjoint of the numerator of (7) recovers $(p+1)Y$ and
the projective generator gives that same numerator, on all 846
monomial and current pairs through length ten.
