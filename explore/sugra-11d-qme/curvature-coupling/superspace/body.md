# The mass-eight component action on stationary jets

Use the classical fields of
[Michishita, (2.1)–(2.13)](https://arxiv.org/pdf/1606.08171#page=3),
writing $C$ for the three-form, $G=dC$ and $\widehat G$ for the hatted
four-form. By stationary jets we mean local expressions modulo the
classical Euler equations **and all their differential consequences**.
Keep the full gravitino in this quotient.

There is a local mass-eight density with the following properties.

* It is invariant modulo a divergence on stationary jets under all
  classical gauge transformations, including local supersymmetry with
  unrestricted parameter.
* Its only explicit three-form is
  $-\beta C\wedge P(R)/192$ in the action with the factor
  $1/(2\kappa_{11}^2)$ removed. Here the polynomial on the vector curvature is
  $P(R)=\operatorname{tr}R^4-(\operatorname{tr}R^2)^2/4$.
* One can choose representatives before imposing the equations whose
  remaining bosonic terms are natural polynomials in curvature, flux
  and covariant derivatives. In particular the response linear in $C$
  on zero-flux backgrounds is fixed by
  [the metric argument](../walker/README.md).

This is a component realization of the action principle in
[Souères and Tsimpis, §3](https://arxiv.org/pdf/1612.02021#page=10)
and their [§4.2, (4.18)–(4.23)](https://arxiv.org/pdf/1612.02021#page=16).
We supply the missing spinor identity in [invariant.md](invariant.md).
To control the fermions and the dictionary of signs, the proof below
realizes the differential forms directly in the classical component
gauge algebra. It does not require an independent assumption about
extending all stationary jets to solutions in superspace.

## The differential and the two curvatures

Use a left odd gauge differential $s$. Denote the diffeomorphism ghost
for **positive** Lie derivative by $b^\mu$, the Lorentz ghost by
$\lambda^a{}_b$, and the commuting spinor ghost by $u$. Thus $b$ is the
negative of the diffeomorphism parameter in Michishita (2.7). Place
the odd parameter on the left when extracting the differential from
an even transformation. The bar of a commuting spinor is the same
linear row as in (A.3) and following (3.15). For any Lorentz matrix
$M$ write $M_{\mathrm s}=M_{ab}\Gamma^{ab}/4$ for its spin action.
Set
$$
 P_a=\frac{1}{288}(\Gamma_a{}^{cdef}-8\delta_a^c\Gamma^{def})
                \widehat G_{cdef},\qquad
 P_\mu=e_\mu{}^a P_a,\qquad
 v^\mu=-\frac{\mathrm i}{8}\bar u\Gamma^\mu u,
$$
where the five-index Clifford product is antisymmetrized. Define the
symmetric bilinear $H$ by its quadratic value
$$
 H^{ab}(u,u)=\frac{\mathrm i}{1152}
 \bar u\big(\Gamma^{ab cdef}
       +24\eta^{ac}\eta^{bd}\Gamma^{ef}\big)u\,\widehat G_{cdef}.
$$
Use (2.3)–(2.9) for the fields and the following ghost equations
$$
 \begin{aligned}
 sb^\mu &= b^\nu\partial_\nu b^\mu+v^\mu,\\
 su&=b^\nu\partial_\nu u+\lambda_{\mathrm s}u-v^\mu\psi_\mu,\\
 s\lambda&=b^\nu\partial_\nu\lambda+\lambda^2
                  +v^\mu\widehat\omega_\mu-H(u,u).
 \end{aligned}
$$
These are the polarized brackets of
[(2.14)–(2.27)](https://arxiv.org/pdf/1606.08171#page=4).
For a sign check, the terms with $\partial_\mu u$ in $s^2e_\mu{}^a$
fix $v$, and the torsion
$2D_{[\mu}(\widehat\omega)e_{\nu]}{}^a
=\mathrm i\bar\psi_\mu\Gamma^a\psi_\nu/4$ from (2.2)
fixes $-v^\mu\psi_\mu$. In the flux term
$\mathrm i\bar u\Gamma^a P^b u/4$ only ranks six and two survive
by (A.6) and the spinor symmetries there. Swapping the first two
flux indices changes $-8\cdot3$ into $+24$.

Work on expressions invariant under three-form gauge transformations.
The commutator terms (2.25) act trivially, and (2.26)–(2.27)
vanish by the full equation (2.13). The ghost Jacobiators are a
reducibility term in the omitted two-form ghost and an equation term
in the Lorentz ghost by
[(3.23)–(3.32)](https://arxiv.org/pdf/1606.08171#page=9).
Consequently $s^2=0$ in this stationary algebra. Gauge invariance of
the action ensures the Euler ideal is preserved. No condition on
$\partial_\mu u$ follows from the Euler ideal.

Anticommute $s$ with the exterior differential $d$, place coordinate
one-forms to the left of coefficients, and set
$$
 D=d+s,\quad q^\mu=dx^\mu+b^\mu,\quad E^a=q^\mu e_\mu{}^a,\quad
 S=u+q^\mu\psi_\mu,\qquad
 W=q^\mu\widehat\omega_\mu-\lambda .
$$
The $E$ are odd and the $S$ even. Direct substitution gives
$$
 \begin{aligned}
 DE+WE&=-\tfrac{\mathrm i}{8}\bar S\Gamma S,\\
 DS+W_{\mathrm s}S&=-E^a P_a S+
   q^\mu q^\nu\big(D_\mu(\widehat\omega)+P_\mu\big)\psi_\nu,\\
 \mathcal R=DW+W^2&=\tfrac12 q^\mu q^\nu R_{\mu\nu}(\widehat\omega)
                   -q^\mu\delta_u\widehat\omega_\mu+H(u,u).
 \end{aligned}
$$
Here $\delta_u$ contains just the supersymmetry transformation.
Indeed $Dq^\mu=q^\nu\partial_\nu b^\mu+v^\mu$, and
$\bar S\Gamma^a S=\bar u\Gamma^a u+2q^\mu\bar u\Gamma^a\psi_\mu
-q^\mu q^\nu\bar\psi_\mu\Gamma^a\psi_\nu$.
The absence of derivatives of $u$ in $\delta_u\widehat\omega$
is precisely (2.10), including its terms cubic in the gravitino.
The ordinary Bianchi identity for $D$ gives $DP(\mathcal R)=0$.
With bidegree counting powers of $E,S$ respectively, one has
$\mathcal R_{0,2}=H(S,S)$.

Define the total four-form
$$
 \mathcal G=\tfrac1{24} E^a E^b E^c E^d\widehat G_{abcd}
       +\tfrac{\mathrm i}{16} E^a E^b\bar S\Gamma_{ab}S .
$$
Its expansion is
$$
 \mathcal G=\tfrac1{24}q^\mu q^\nu q^\rho q^\sigma G_{\mu\nu\rho\sigma}
      +\tfrac{\mathrm i}{8}q^\mu q^\nu q^\rho\bar u\Gamma_{\mu\nu}\psi_\rho
      +\tfrac{\mathrm i}{16}q^\mu q^\nu\bar u\Gamma_{\mu\nu}u .
$$
In particular the gravitino square cancels the $3\mathrm i/2$ in
(2.2). For $\mathcal C=q^\mu q^\nu q^\rho C_{\mu\nu\rho}/6$,
the ghost degrees zero and one in $D\mathcal C$ equal those in
$\mathcal G$ by (2.5), temporarily omitting the two-form gauge
transformation. Indeed $-q^\mu q^\nu q^\rho\delta_u C_{\mu\nu\rho}/6$
has the indicated positive coefficient. No assertion about $s^2C$
with the two-form ghost omitted is used.

Here is a short check of $D\mathcal G=0$ in **all** degrees.
By (2.11) and the formulas for $DE,DS$, the five-form
$A=D\mathcal G$ is a polynomial in $q,u$ with no Lorentz ghost or
derivatives of ghosts. Its term of degree zero in $u$ is zero by
$dG=0$ and the expansion above. Also $DA=0$ by stationarity.
If its first nonzero degree in $u$ were $j>0$, the coefficient
of $\partial_\mu u^\alpha$ in $DA$ at degree $j-1$ in undifferentiated
$u$ would force $q^\mu\partial A_j/\partial u^\alpha=0$ for each
$\mu,\alpha$. Only $Du$ can lower that degree with this derivative.
The intersection of the kernels of multiplication by all eleven
$q^\mu$ has exterior degree eleven. Here the degree is $5-j$,
so $A_j=0$, a contradiction.

## Solving the descent inside the stationary algebra

Call a Lorentz tensor coefficient supercovariant here if its
supersymmetry variation on stationary jets has no derivatives of
the parameter. Expressions in $E,S$ with supercovariant tensor
coefficients and contracted Lorentz indices form a differential
algebra. In fact $D$ of such an expression again has an expansion
in $E,S$, with ghost derivatives absent by the displayed formulas.
Applying $D$ once more gives zero. Comparing coefficients of
derivatives of $u$ shows that every new coefficient is itself
supercovariant, since $E,S$ are independent generators over the
jet algebra. For tensors use $D+W$ and its square $\mathcal R$,
which also has no such derivatives. This proves in particular that
$\mathcal G,\mathcal R$ have supercovariant coefficients by their
Bianchi identities. The differential component lowering the number
of $E$ factors is exactly
$$
 \tau=-\tfrac{\mathrm i}{8}(\bar S\Gamma^a S)\frac{\partial}{\partial E^a}.
$$

Set $Y=P(\mathcal R)$. The [spinor calculation](invariant.md)
gives $Y_{0,8}=\tau U_{1,6}$ for polynomial $U$. In each homogeneous
bidegree the linear splitting of $\tau$ on its image can be taken
Lorentz equivariant by complete reducibility. It is a constant map
of the exterior and symmetric tensor indices, so it preserves
supercovariance. The same calculation gives codimension nine for
the eleven spinor quadrics. Koszul homology thus vanishes in
exterior degree above $11-9=2$ by the grade sensitivity of the
Koszul complex over a polynomial ring. Tensoring with stationary
coefficient spaces over the ground field preserves this vanishing.

We construct a gauge-invariant total eleven-form $K$ with
$$
 DK=\mathcal G Y .
$$
Take $K_{3,8}=\mathcal G_{2,2}U_{1,6}$ and all lower exterior
components zero. This solves exterior degree two since
$\tau\mathcal G_{2,2}=0$ by closure. At each successive exterior
degree $p\ge3$, the first residual coefficient of $\mathcal GY-DK$
is $\tau$-closed by $D^2=0$. Take its $\tau$-primitive as
$K_{p+1,10-p}$ for $3\le p\le10$. For $p=11$ the kernel itself
is zero. All steps are finite linear splittings and local
differentiations. The initial coefficient has at least four field
strengths. Successive covariant differentiations and variations
preserve order at least four around the zero-flux flat vacuum,
since the constant-parameter supersymmetries fix that vacuum.

## Body, signs and scope

Give $q$ mass $-1$, $u$ mass $-1/2$, $\psi$ mass $1/2$, $e,C$ mass
zero and $\partial$ mass one. Then $D$ has mass zero,
$\mathcal R$ mass zero, and $\mathcal G,K$ mass $-3$.
At ghost degree zero the eleven-form $K$ therefore has coefficient
of mass eight. Write $[\,\cdot\,]_j$ for ghost degree $j$ and set
$$
 L=\mathcal C Y-K,\qquad s[L]_0=-d[L]_1 .
$$
The second identity follows from ghost degree one of $DL$.
It holds for arbitrary fermions on stationary jets. The omitted
three-form gauge variation gives a divergence separately by the
ordinary Bianchi identity. In particular
$$
 [L]_0=C\wedge P\big(R(\widehat\omega)\big)-[K]_0 .
$$
The pullback $[K]_0$ includes all replacements $S=dx^\mu\psi_\mu$.
For exclusively Levi-Civita curvature in the explicit $C$ term,
write $P(R(\widehat\omega))-P(R(\omega(e)))=dT_7$ using
$T_7=4\int_0^1 P(\widehat\omega-\omega(e),R_t,R_t,R_t)\,dt$,
with the symmetric polarization of $P$ and the affine segment of
connections. Modulo a divergence this adds $G\wedge T_7$, which
vanishes at zero fermions.

The coefficients of $K$ have local tensor representatives before
quotienting by the equations. Start with the displayed curvature
and flux tensors. At each differentiation or variation use covariant
jets, writing derivatives of the parameter as symmetrized covariant
derivatives plus curvature commutators. Discard the coefficients of
positive symmetrized derivatives only after they vanish in the
stationary quotient, as proved above. The remaining expressions use
the metric frame, curvature, $G$, gravitino and covariant derivatives,
with the contorsion a tensor by (2.2). Equivariant linear splittings
add no dependence on a connection or potential. At zero fermions
the remaining invariant contractions use the metric and volume
tensor. Thus one obtains the stated natural representatives, with
no inverse differential operator and no inverse flux. At $G=0$
the bosonic remainder is entirely metric dependent. Terms linear in
$G$ vanish modulo divergence by [the seven-form argument](../walker/README.md#why-the-covariant-completion-cannot-change-this-answer).

Finally take the oriented Clifford convention $\sigma=-1$ of
Michishita (A.2). The conversion to
[Haupt, Lukas and Stelle, (2.2)–(2.8)](https://arxiv.org/pdf/0810.2685#page=7)
is detailed in [the linear audit](../../../../notes/reviews/2026-12-13-cyclic-symbol.md#physical-conventions).
It preserves $C$ and $G$ and gives the classical cubic coefficient
$-1/6$. Their [(2.9)–(2.12)](https://arxiv.org/pdf/0810.2685#page=8)
fix $(2\pi)^4 X_8=P(R)/192$ and the sign of the correction.
Accordingly the component functional is
$$
 S_{\beta}=-\frac{\beta}{192\cdot2\kappa_{11}^2}\int [L]_0 .
$$
This uses the specified physical coefficient as input. The result
is a first-order stationary invariant. The extension to antifields
and the equivalence of actions beyond first order are separate questions.

## Sign checks

Run the [component replay](body.py) from this directory.

~~~sh
python -B body.py | cmp - body.json
~~~

The spin module uses creation, twice contraction, and minus exterior
parity in the null frame. The code antisymmetrizes Clifford words by
recursion on their first letter. It verifies the Clifford and pairing
relations, lower volume $+1$, and all eleven quartic identities
$(\bar u\Gamma^a u)(\bar u\Gamma_{ab}u)=0$. For all
$\binom{11}{4}\,11^2=39930$ entries, the symmetric spin polynomial
$\mathrm i\bar u\Gamma_a P_b u/4$ is compared to $H_{ab}(u,u)$
on a unit flux blade. Dividing both sides by the same $4!$ in the
contraction turns $8\cdot3!$ and $24\cdot2!$ each into $2$.
There are $1680$ entries where both Clifford ranks contribute.

The other calculation uses an exterior algebra with independent odd
$q,\psi$ and commuting $u,\partial u$. Four world labels suffice by
alternation for the displayed identities through degree four. Testing
one off-diagonal symmetric spinor pairing suffices by polarization
and relabeling, including identification of the two spinor labels.
It checks the full bilinear expansion in the torsion, the expansion
of $\mathcal G$, and cancellation of the parameter derivatives in
$D\mathcal G$. The [receipt](body.json) also records the cubic and
characteristic-polynomial coefficients as reduced fractions.
