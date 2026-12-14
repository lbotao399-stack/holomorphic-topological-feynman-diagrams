# Punctured backreaction of the marked D3 annulus

For the [normalized D3 source](README.md) the gauge response can be
obtained by two classical bulk brackets and a linking measurement.
Its rank-zero tangent output is a nonzero primary class of the
fixed-flux punctured complex. The term with one bracket cancels in
the traceless color sum. In particular this computation needs no
regular scalar bulk state for a single external ghost.

The input is the resolved, equivariant **marked annulus**. We use
its disk Chern character with unit line winding, its normal trace
and its [local heat prescription](contact.md). We solve for the
punctured field sourced by this charge. The bulk equations alone
would leave the choice of charge at the missing locus open. This
distinction matters for a source whose classical variation is nonzero.
The earlier [two-scalar bracket](../quantum_bulk_effects/bulk/REPORT.md)
establishes the basic tangent tensor. Here we also give the actual
boundary condition, the finite classical field, the normalization
on traceless colors and its bulk odd translations.

## 1. The bulk boundary condition

Use the flat [fixed-flux complex](../NOTE.md#2-bulk-single-particle-states-drv-chk-at-t0)
with bulk coordinates $z_1,z_2,w_1,w_2,w_3$ and odd polyvector
variables $\xi_x$ for the coordinate vectors $\partial_x$.
Use left derivatives, including through odd coefficients. In the
Schouten convention $[v,f]=v(f)$ put
$$
 \Delta=\sum_x\partial_x\partial_{\xi_x},\qquad
 \{a,b\}=(-1)^{|a|-1}\left(\Delta(ab)-(\Delta a)b
                            -(-1)^{|a|}a\Delta b\right).
$$
Here parity includes the coefficients. At zero descendant fields,
the classical nonlinear primary term on divergence-free fields is
the polarized product followed by divergence, up to the suspension
sign. All such quadratic terms below vanish before that sign is used.
We keep the full free differential $\bar\partial+t\Delta$.

Write $P=\xi_{z_1}\xi_{z_2}$ and use the unit angular form $U$ with
Laurent class $1/(w_1w_2w_3)$. For an explicit regulator take
$s=\sum|w_i|^2$, the antiholomorphic radial vector
$\bar E=\sum\bar w_i\partial_{\bar w_i}$ and a smooth radial cutoff
$\chi$ vanishing near zero and equal to one outside a small ball.
Then
$$
 U=-2s^{-3}\iota_{\bar E}d^3\bar w,\qquad
 F_\chi=\chi UP,\qquad
 (\bar\partial+t\Delta)F_\chi=J_\chi P,\qquad
 J_\chi=\bar\partial\chi\wedge U .
$$
Our residue order is
$\int J_\chi\wedge d^3w/(2\pi\mathrm i)^3=1$ in complex orientation.
Indeed on the unit sphere one can drop $s^{-3}$ and apply Stokes on
the ball. The integral is
$(-2)3[-(2\mathrm i)^3]\pi^3/6=(2\pi\mathrm i)^3$.
The same value holds at every radius by homogeneity.
The Laurent comparison here is normalized by this ordered residue.
For the Čech totalization $\delta+(-1)^p\bar\partial$ and partition
$\rho_i=|w_i|^2/s$, the unadjusted map of $1/(w_1w_2w_3)$ gives
$2\bar\partial\rho_2\wedge\bar\partial\rho_3/(w_1w_2w_3)=-U$,
as in the earlier angular probe. We compensate this degree-two
comparison sign. Equivalently one can keep the earlier angular form
and negate the linking integral. The sign is common to the entire
normal degree-two row and commutes with holomorphic derivatives.
The field
outside the shell is $F=UP$. Two such fields, including any
holomorphic derivatives, multiply to zero because they each have
two normal antiholomorphic differentials. This statement also holds
inside the shell, before taking any singular limit.

A tangent line with odd parameter connection $A$ supplies a precise
charge. For instance take $A=h^{-1}d_{\rm par}h$ and no connection
in holomorphic directions. Its only curvature is
$d_z A=\sum dz_a\,\partial_{z_a} A$, where $d_z$ is the holomorphic
exterior derivative. At the identity the first variations are
arbitrary. In the [line normalization](README.md#2-two-boundary-characters-and-the-punctured-diagonal)
with $q=2\pi\mathrm i$, the source on the shell has tangent form
$$
 J_\chi \exp(d_z A/q).
$$
The constant term is fixed by the unit residue. A line transition
of winding one fixes the coefficient $1/q$ by its logarithmic
integral. Tensoring two lines adds their connections and multiplies
their characters. Applying this to two independent mixed curvatures
fixes the coefficient of the square to $1/(2q^2)$. These are the
only terms in two tangent directions. This argument fixes a source
using line charges, with no one-loop supercharge as input.

## 2. Hamiltonian solution and a nonzero second response

The tangent complement map on the polyvectors of a source or a field is
$$
  (P,\xi_{z_2},\xi_{z_1},1)\longmapsto
  (1,dz_1,-dz_2,-dz_1dz_2).
$$
Keep coefficients in their given order. The signs are forced by
sending $P$ to unity and intertwining $\Delta$ with $d_z$ on these
variables. For example $\Delta(f\xi_{z_2})=\partial_{z_2}f$
for even $f$, whereas $d_z(f\,dz_1)=-dz_1dz_2\,\partial_{z_2}f$.
A scalar Laurent field thus has a minus sign in its tangent two-form.

Let $\lambda=A/q$ and $H_\lambda=\{\lambda,-\}$. On these fields
$$
 H_\lambda=-\sum_a(\partial_{z_a}\lambda)\partial_{\xi_{z_a}} .
$$
This is even. Under the complement map it multiplies by $d_z\lambda$,
since the odd coefficient crosses a tangent differential. It commutes
with $\bar\partial$ and $\Delta$. The full sourced classical solution
and its two nonconstant terms are
$$
\begin{aligned}
 e^{H_\lambda}F_\chi
 &=F_\chi+H_\lambda F_\chi+\tfrac12 H_\lambda^2 F_\chi\\
 &=\chi U\left[P-(\partial_1\lambda)\xi_{z_2}
      +(\partial_2\lambda)\xi_{z_1}
      +(\partial_1\lambda)(\partial_2\lambda)\right].
\end{aligned}
$$
Indeed the free differential gives $e^{H_\lambda}(J_\chi P)$,
which has exactly the prescribed charge. The nonlinear term
vanishes by normal form degree. Equivalently the second response
to the line charge follows by applying the actual primary operation
$\Delta(\lambda\,{-})$ twice, with coefficient $1/2$. Both inputs
to the operation are divergence-free on each application. This is
a Hamiltonian deformation of a disk flux. Applying one common
gauge transformation to the total stack would omit the individual
line labels.

For a sum of lines take the sum of the displayed solutions. On
traceless inputs the linear term vanishes. Beyond the charge $NF$
one obtains the scalar
$$
 U\,\operatorname{Tr}_E(\partial_1 A\,\partial_2 A)/q^2
$$
outside the shell. The trace extends the formula to arbitrary
colors. At order two the coefficient depends on an invariant
symmetric bilinear form on the two color labels. Polarizing commuting
line inputs determines this form, since the quadratic polynomial is
known on all diagonal matrices and diagonalizable matrices are dense.
This does not assume simultaneous diagonalizability of two given
waves.

The displayed scalar is closed for the full linearization at $NF$.
The background term vanishes by normal degree, and both divergence
and the Dolbeault differential vanish. A nonzero coefficient gives
a nonzero primary class. Reduce a putative primitive modulo $t$.
A bracket with a bivector leaves at least one vector, so the scalar
would have to be Dolbeault exact. The linking residue rules this out.
Nor can a homogeneous solution regular across the removed locus
change that residue. Multiplication by $t$ does kill the class.
For a line, the primitive is $\lambda H_\lambda F/2$ since
$\Delta(\lambda H_\lambda F)=H_\lambda^2 F$ and the flux bracket
vanishes. These statements distinguish the primary class from both
a variation of the background rank and a change of its gauge.

## 3. The marked two-boundary measurement

For the two line labels $a,b$ the dual reverses the second charge.
Use $\lambda=(A_a-A_b)/q$ in the same solution. This sews at the
single normal diagonal, so there is one $U$, never $U^2$.
Equivalently the two line characters multiply before the normal
residue. Summing over the labels gives the endomorphism character.
Subtract its constant term before considering the fixed-flux
perturbation. There is no change from $N$ to $N^2$ in the background.
The linear term vanishes and
$$
 \operatorname{Tr}_{\operatorname{End}E}(d_z A_{\rm ad})^2
 =2N\operatorname{Tr}_E(d_z A)^2-2(\operatorname{Tr}_E d_z A)^2 .
$$
Here $A_{\rm ad}$ acts by the commutator with $A$. The identity
also follows by expanding left and right multiplication. A central
input against any wave gives zero.

At the matter mark $\operatorname{Tr}(\gamma^i\beta_i)$ the
[normal seam](README.md#1-the-insertion-and-its-classical-companion)
has supertrace $-\tau$ for $\operatorname{Tr}_E(t_A t_B)=
\tau\delta_{AB}$, $\tau=1/2$. The tangent heat comparison reads
the oriented two-form in units $\Omega=2dz_1dz_2$. Thus with
$A=\mathrm i g c$, on traceless waves the linking measurement is
$$
\begin{aligned}
 -\frac{\tau}{\Omega}\,\frac{2N}{2q^2}
       \operatorname{Tr}_E(d_z A)^2
 &=\frac{\tau g^2N}{4\pi^2}
       \operatorname{Tr}_E(\partial_1c\,\partial_2c)\\
 &=\frac{g^2N}{64\pi^2}
       \operatorname{Tr}_E((\partial_{+\dot a}c)
                           (\partial_+{}^{\dot a}c)).
\end{aligned}
$$
The last equality uses the pinned positive dotted epsilon and
$\partial_{+\dot a}=-2\partial_{z_a}$. In particular the two
minus signs of the scalar complement and the marked supertrace
are both needed. This is the coefficient of the prescribed annulus
in the local Ward comparison. The contact and the vanishing of the
uncut changes of the source and its companion are established in
[the chain calculation](README.md#3-local-normalization-and-chain-equation).

## 4. Genuine bulk translations of the backreaction

The [brane translations](quadratic.md) are commutators with the
normal exterior multiplications $m_i$. On the corresponding
polyvectors the Hamiltonians are
$$
 T_i=\{-w_i,-\}=\partial_{\xi_{w_i}} .
$$
They kill the background and $F_\chi$ and anticommute with the
free differential. Their sign is fixed by $T_i\xi_{w_j}=\delta_{ij}$
on the normal contractions. Write $R_i$ for the brane derivations
acting on the component fields. The unique extension of the line
generator independent of $w$ and of the tangent polyvector variables
satisfying $R_i\lambda=T_i\lambda$ and $\lambda|_{\xi_w=0}=A/q$ is
$$
 \lambda=C(z,\xi_w)/q.
$$
Indeed, differentiating successively recovers every ordered exterior
coefficient. The equality follows from $R_i C=\partial_{\theta_i}C$
with the odd derivation moved through the displayed exterior
variables. This fixes an extension along the symmetry orbit of the
mark. It does not set an absolute displacement convention for
unrelated normal brane sources.

With this generator the even Hamiltonian action is
$$
 H_\lambda=\sum_i(\partial_{\xi_{w_i}}\lambda)\partial_{w_i}
             -\sum_a(\partial_{z_a}\lambda)\partial_{\xi_{z_a}} .
$$
It still commutes with the free differential. The finite response
through order two uses the same regulator and has shell source
$H_\lambda^2(J_\chi P)/2$. In particular one must differentiate the
cutoff as well as the angular form. Every term still has two normal
antiholomorphic differentials in the field, so the nonlinear
terms vanish. Acting with $R_i$ on the field is the same as acting
with $T_i$. Both anticommute with $\Delta$ and kill the bare flux,
and they agree on the generator. The assertion follows at every
Hamiltonian application by the product rule.

Outside the shell take the normal Laurent class. Extend the
tangent map by $\xi_{w_i}\mapsto\theta_i$ and
$\partial_w^\alpha U\mapsto(d\theta)^\alpha$. This is the
factorial dictionary since $\partial_w^\alpha(1/(w_1w_2w_3))$
has coefficient $(-1)^{|\alpha|}\alpha!$ on its pole.
It intertwines $\Delta$ with the full exterior differential $d$.
The formula for $H_\lambda$ shows that it acts by multiplication
by $dC/q$, including all normal derivative terms.
The second response of the two boundaries therefore has form
$$
 \frac1{2q^2}\operatorname{Tr}_{\operatorname{End}E}(d C_{\rm ad})^2 .
$$
This form is $d$-closed. Its color expression is also classically
closed since $Q_0 C=C^2$ varies $dC$ by a commutator. Color
polarization is valid as before since the entries of $dC$ are even.

For a translated mark apply the corresponding $T_i$ to the field
and read the tangent residue, with one minus per translation from
the odd Ward operation. More explicitly, for a word
$R_{i_1}\cdots R_{i_k}O$ on the matter mark $O$, the same ordered
bulk derivatives $T_{i_1}\cdots T_{i_k}$ on the response have factor
$(-1)^k$. For two derivatives the first physical derivative crosses
one odd bulk derivative, then the two bulk derivatives anticommute,
so there is no extra sign. Induction gives the stated order.
Equivalently one reads the Taylor coefficients of the pure tangent
part of the last form. This gives all thirteen nonzero rows of the
[quadratic table](quadratic.md), including the two-fermion test.
The remaining twelve rows vanish by the separate exterior-weight
selection rule there.

This classical field and the marked annular trace use the same
normalized charge, with the actual boundary character at the
puncture. They do not derive that boundary condition from an
unmarked closed action, or give a handle or a separated two-loop
observable.

## Exact replay

[Verifier](backreaction.py) and [receipt](backreaction.json).
The replay computes the bracket from the full product and divergence
on five Laurent coordinates, including independent odd coefficient
variables. It checks 5,184 polarized pairs, 15,552 normal translations
and the trace in a traceless basis plus the center through rank six.
For 4,096 multipole pairings it compares the linking integral with
the Laurent residue. On the unit sphere the normalized moments of
$w^b\bar w^a$ vanish unless $a=b$, and otherwise are
$2a!/(|a|+2)!$ by integrating the three independent complex
Gaussians radially. The derivative of the angular form supplies
$(-1)^{|a|}(|a|+2)!/2$.

~~~sh
python -B backreaction.py | cmp - backreaction.json
~~~
