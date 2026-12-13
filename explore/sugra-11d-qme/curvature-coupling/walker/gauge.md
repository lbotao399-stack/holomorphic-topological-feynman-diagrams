# Removing the flat metric mixing by a local homotopy

The elliptic normalization and the agreement of classical cubic
actions in the [flat criterion](local.md) follow from weaker hypotheses.
Use a local equivariant tree morphism as there. Assume its derivative
at zero momentum induces an injection on cohomology. To compare the
two cubic coefficients assume that this zero-momentum map matches
the Batalin–Vilkovisky pairings on cohomology in the normalizations
of the two exponents. In fact one complementary pair suffices for
this last test. Retain the hypotheses on the physical correction,
its gradings, the volume and any first-order change of the map.

Then, after an explicit local equivariant homotopy, the metric
conversion on the elliptic polarization is zero and the three-form
conversion is multiplication by a common $a\ne0$ on the entire
mixed sector. The metric conversion on the symmetric surface
sector is nonzero. At the same time
$$
 \frac{g}{\hbar}=-\frac{\sigma a^3}{2\kappa_{11}^2},\qquad
 \lambda=\frac{\sigma\hbar a\beta}{2\kappa_{11}^2\,24}.
$$
Here the physical phase $\sigma$, the source expansion parameter
$\hbar$, and the two coefficients $g,\lambda$ are those of the
[phase calculation](calibration.md). This result needs neither
a nonlinear symplectic change of fields nor an equality of actions
through the cubic term. It uses the tree morphism equation including
its nonlinear terms. The existence of that morphism and of the
specified comparison of pairings are separate from the
[linear character test](../linear/zero.md).

## The homotopy

Use the twisted and physical differentials $Q_{\rm tw},Q_{\rm ph}$
on functions of jets. The physical origin includes the fixed
spinor ghost. For a map $T_s$ let $H_s$ be an odd derivation along
its pullback. This means
$$
 H_s(fg)=H_s(f)T_s^*g+(-1)^{|f|}T_s^*f\,H_s(g)
$$
on homogeneous $f$, with $|f|$ its parity. Prescribe the values of
$H_s$ on field coordinates by a fixed linear operator on source
fields, extended to jets by commuting with total derivatives.
Starting at the given morphism solve on coordinates
$$
 \frac{d T_s^*}{ds}=Q_{\rm tw} H_s+H_s Q_{\rm ph}.
$$
The chosen operator lowers combined mass by $1/2$ and charge by
five on coordinate functions. Thus the equation preserves the
gradings. Since it has no constant field term, the base point
stays fixed. At each positive arity the nonlinear part of
$H_sQ_{\rm ph}$ uses only smaller arities of $T_s$, and the
linear part uses just the prescribed operator. Integration hence
gives polynomials in $s$ with finite jet order at each arity.

The equation holds on all functions and preserves the morphism
identity. Indeed, if the defect
$Q_{\rm tw}T_s^*-T_s^*Q_{\rm ph}$ is zero modulo $s^k$, the right
side is a derivation along the map modulo $s^k$, by the Leibniz
rule. The derivative of the defect then vanishes to that order
by the two square-zero identities. Induction starts with the given
morphism at $s=0$. This also proves the comparison for integrated
cocycles. Applying the equation to a physical cocycle modulo total
derivatives gives a $Q_{\rm tw}$ boundary modulo total derivatives.
The two endpoints therefore induce the same classes. On tangent
cohomology their linear parts agree by the linearized homotopy
formula. We use $s=1$.

An optional change of the tree map at first order in the physical
correction can be disposed of **before** the homotopy. Its action
term on the original map has the form
$\omega_{\rm ph}(DT_0 Q_{\rm tw},T_{\rm change})$ up to a common
sign. The solution and variation argument of
[the flat test](local.md#4-changes-of-the-comparison-at-the-first-correction-order)
is entirely on the source side. It writes the variation as
$\int P^j H_j c$ in its notation, regardless of the original
metric conversion. The three-metric test makes this coefficient
zero. Here the change is homogeneous and equivariant and its action
term must give a cocycle as stipulated in the flat criterion.
Equivalently subtract the substituted physical cocycle from the
changed cocycle first. The component classification and the
boundary calculation apply directly to the difference.

## Signs and independent metric shifts

Use the [minimal metric convention](cubic.md#one-conversion-for-both-types)
of the supersymmetry variations in
[Haupt, Lukas and Stelle, (2.8)](https://arxiv.org/pdf/0810.2685#page=7).
Let $\epsilon$ be the vacuum. Normalize its spin pairing with the
top exterior vector $D=e_1\wedge\cdots\wedge e_5$ to one. Use
$\Gamma_i=e_i\wedge$, $\Gamma_{\bar i}=2\iota_{e^i}$ and
$\Gamma_t=\tau(-1)^{\rm exterior\ degree}$ with $\tau=\pm1$.
Both signs give the linear rank statement below. In the ordered
complex frame with volume coefficient one the physical choice
matching the negative three-form cubic is $\tau=-1$.
The [orientation audit](../../../../notes/reviews/2026-12-13-cyclic-symbol.md)
derives it from the eleven-dimensional Clifford product. The
Clifford sign and the cubic sign must be chosen together.
Write $D_i=\iota_{e^i}D$. The only prescribed nonzero values of
our homotopy on field coordinates are
$$
 H_s\psi_{\bar j}=\sum_i m_{i\bar j}D_i,\qquad
 H_s\psi_t=qD.
$$
Here $m$ and $q$ are equivariant linear functions of the source
mixed potential $\gamma^{1;1}$ of mass and charge zero. These
gravitino components have mass $1/2$ and charge five.
At zero momentum the source linear differential is zero. Hence
the shifts on metric and potential are obtained just by putting
this gravitino into the physical variations
$$
 \delta g_{MN}=2\langle\epsilon,\Gamma_{(M}\psi_{N)}\rangle,
 \qquad
 \delta C_{MNP}=-3\langle\epsilon,\Gamma_{[MN}\psi_{P]}\rangle .
$$
The supersymmetry ghost is commuting, so no additional sign occurs from
the odd derivation passing through the ghost. In the metric
variation $\Gamma_i D_k=\delta_{ik}D$ and $\Gamma_tD=-\tau D$.
In the alternating variation,
$\Gamma_{i\bar j}D=\delta_{ij}D$ and
$\Gamma_{ti}D_k=-\tau\delta_{ik}D$.
The resulting shifts are
$$
 \delta g_{i\bar j}=m_{i\bar j},\quad
 \delta g_{tt}=-2\tau q,\quad
 \delta C_{i\bar j t}=\tau m_{i\bar j}-q\delta_{ij}.
$$
All other metric and three-form shifts vanish by exterior degree.
The [replay](gauge.py) checks all 26 independent choices and, for
both orientations, the last identity in metric variables against
every vector-spinor component. These same relations for the three
indicated outputs hold for a general incident gravitino, since only
the displayed exterior degrees can enter them.

Thus the two metric shifts are independent. The trace of the
three-form shift is fixed by them. More explicitly, on this input
let $G_{i\bar j},G_{tt},C_{i\bar j t}$ denote the original
algebraic linear outputs. The choices
$$
 m_{i\bar j}=-G_{i\bar j},\qquad q=\tau G_{tt}/2
$$
remove both metric components and leave the mixed three-form
$$
 C_{i\bar j t}-\tau\left(G_{i\bar j}
                              +\tfrac12G_{tt}\delta_{ij}\right).
$$
These are all possibilities for the metric and three-form on
the mixed input by mass and charge. Coefficients on the matrix
and its trace are allowed independently in $m$. No choice of
a third variable for the three-form trace has been made.

## Why the remaining trace is fixed

By equivariance the resulting mixed three-form map can only be
$a\gamma+b\,\operatorname{tr}(\gamma)\operatorname{Id}$.
Apply the linear morphism equation to the gauge input
$\gamma^{0;1}=dz^1\wedge dt$ at momentum $dy_1$. Its source
differential is the first diagonal mixed matrix up to a common
nonzero sign. For every $i\ne1$ the derivative of a physical
diffeomorphism ghost contributes zero to $g_{i\bar i}$ and
$g_{tt}$ at this momentum. The corresponding metric outputs
have just been set to zero. The supersymmetry contribution to
$C_{i\bar i t}$ is consequently zero by the metric relation
above. The derivative of a two-form ghost also gives zero in
that component. The background three-form vanishes, and these
bosonic equations have mass $1/2$, below all antifield masses.
It follows that $b=0$. The [two other gauge inputs](cubic.md#one-conversion-for-both-types)
then identify $a$ on the trace-free two-antiholomorphic sector.

The zero-momentum source complex has zero differential since
the linear terms all have derivatives. On the off-diagonal
mixed input $dz^1\wedge dy_3\wedge dt$ the only mass-zero
outputs with its torus weight are the corresponding metric and
three-form slots. If $a=0$ both vanish, contradicting injectivity.
On the symmetric vector input with just $X^{11}$ nonzero, the
unique possible zero-momentum lift is the corresponding metric
component. Indeed the two required positive unit indices coincide,
which rules out every alternating output and the degree-two
spinor. Its metric coefficient is therefore nonzero. This supplies
the two algebraic hypotheses in the flat criterion.

## The cubic comparison by the tangent pairing

For a stationary classical action $S$ use its pairing $\omega$
with sign convention $DS[w]=\omega(w,Q)$. At the stationary
background denote the linearized differential by $d$ and the
second derivative of its vector field by $Q''$. On even linear
cycles $w,u,v$ one has
$$
 D^3S[w,u,v]=\omega(w,Q''(u,v)).
$$
Indeed derivatives of the pairing multiply the vanishing vector
field or the linearized equations on the inputs. The right side
uses only the cohomology classes. Indeed $Q^2=0$ implies $Q''(u,v)$
is closed, and linear boundaries pair to zero with cycles by
the symmetry of the quadratic action.

Write $L$ for the derivative of the resulting tree map.
Differentiating the morphism equation twice on $u,v$ gives
$$
 Q_{\rm ph}''(Lu,Lv)=L Q_{\rm tw}''(u,v)
                          -d_{\rm ph}D^2T[u,v].
$$
The last term drops out of the pairing with $Lw$. Thus equality
of tangent pairings on the classes tested by these inputs
suffices to compare cubics. This calculation is in the
zero-total-momentum symbol, so that the adjoint relation for
the linear equations includes precisely the required integrations
by parts.

Choose $w,u,v$ to be respectively inputs one, two and three of
[the primitive test](cubic.md#complete-linearized-tests).
They are even linear cycles. The source second derivative on
$u,v$ lies entirely in the vector component $\mu^{4;0}$, from
the two holomorphic field strengths. The two entries paired
on the source side therefore have combined masses zero and
$-1/2+4/2=3/2$. In either linear lift, a term with $j$ derivatives
uses a physical slot of mass the source mass plus $j$. The
flat physical pairing is algebraic with complementary masses
summing to $3/2$. Hence **only derivative-free parts** of the
two lifts can pair in this comparison. This is why matching at
zero momentum suffices, even though all three momenta in the
primitive test are nonzero.

Precisely, let $L_0$ be the linear lift at zero momentum, and
strip the common physical factor $1/(2\kappa_{11}^2)$ from both
the physical action and its pairing. Assume
$$
 \frac{\sigma}{2\kappa_{11}^2}
   \omega_{\rm ph}(L_0 w,L_0 h)
   = \frac{1}{\hbar}\omega_{\rm tw}(w,h)
$$
on the complementary constant slots of the test. Here $h$ is
the vector polarization of $Q_{\rm tw}''(u,v)$, with its scalar
momentum polynomial evaluated on the test. Both sides use the
same orientation, and the equality refers to the pairing on
algebraic cohomology. The [polarized calculation](cubic.md#the-polarized-action)
now evaluates the two cubic actions as $-a^3$ and $+g$.
This gives the stated relation. Homotopy preserved the pairing
test on cohomology, and no derivative or nonlinear change of
the symplectic form was identified in the argument.

~~~sh
python -B gauge.py | cmp - gauge.json
~~~

[Receipt](gauge.json)
