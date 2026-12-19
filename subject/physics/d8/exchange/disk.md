# The primary disk and the two-closed-field test

Use the [D8 trace metric and volume](../roots/README.md#the-equation-with-the-original-signs).
The bulk has one more normal coordinate $y$. The brane is $y=0$,
and increasing $y$ goes from left to right. Keep the primary,
meaning the coefficient $\alpha_0$ of $t^0$ in the closed field
of [Costello–Li, §10.2](https://arxiv.org/abs/1606.00365).
It is even in total degree. Use the integration convention of
[the open calculation](../../ninedim/NINEDIM.md). Coefficients are
on the left of the ordered odd variables. The tangential form
variables are $d\tau,d\bar z^1,\ldots,d\bar z^4$. Write $\eta_i$
for the odd generator of polyvectors corresponding to
$\partial/\partial z^i$. They follow the form variables in
coordinate order. Bulk extraction places $dy$ first among all these
variables. The trace on polyvectors extracts the coefficient of
$\eta_1\eta_2\eta_3\eta_4$ and integrates with the given volume.

The closed kernel is the divergence in the first argument of the
diagonal. In these coordinates the divergence is
$$
 \partial_\Omega=\partial_i\frac{\partial}{\partial\eta_i},
$$
using left odd differentiation. Here the derivative with respect
to $\eta_i$ carries the dual, upper coordinate slot.
The closed cubic is $g\operatorname{Tr}(\alpha_0^3)/3!$.
The $3!$ is the genus-zero three-point factor in
[Costello–Li, Classical BCOV interaction](https://arxiv.org/abs/1505.06703).
Keep the coefficient $g$ visible.

## Linear disk

The primary coupling is [Costello–Li, Eq. (16)](https://arxiv.org/abs/1905.09269).
That display gives the tensor with an unspecified coefficient.
For each polyvector degree $k$ call its coefficient $d_k$ when
the alternating $k$-derivation is normalized by $1/k!$ and its
cyclic Hamiltonian by $1/(k+1)$. This bookkeeping leaves each
coefficient free until the equation below. Only divergence-free
insertions are needed. A coupling through $\partial_\Omega\alpha_0$
vanishes at an end carrying the closed divergence kernel, as do
positive powers of the descendant parameter.

Let $c$ denote the odd open superfield in the jet calculation.
For an increasing subset $I$ of the four coordinate labels write
$(\partial c)_{[I]}$ for the product of its first derivatives,
antisymmetrized in those slots with the averaging factorial. Keep
the matrix order inside each summand. An empty product is the
identity. Write $\eta_{I^c}$ for the ordered product on the
complement and $\varepsilon(I,I^c)$ for the sign of the indicated
permutation. The rank-$k$ disk is the wall trace of $\alpha_0$
times $d_k J_k$ with
$$
 J_k=\frac{(-1)^k}{k+1}
 \sum_{\substack{I\subseteq\{1,2,3,4\}\\|I|=k\ \mathrm{coordinate\ subsets}}}
 \varepsilon(I,I^c)\,
 \operatorname{tr}\big(c(\partial c)_{[I]}\big)\eta_{I^c}.
$$
Indeed a closed monomial $\mu^I\eta_I$ has coefficient of
parity $k$ and gives
$\operatorname{tr}(c\,\mu^I(\partial c)_{[I]})/(k+1)$
for that ordered component. At $k=1$ this is the variation of
the kinetic term under deformation of the differential.

For $r$ differentiated open fields put
$$
 \Phi_r=(-1)^r
 \sum_{\substack{I\subseteq\{1,2,3,4\}\\|I|=r\ \mathrm{coordinate\ subsets}}}
 \varepsilon(I,I^c)\,
 \operatorname{tr}\big((\partial c)_{[I]}\big)\eta_{I^c}.
$$
Then
$$
 \partial_\Omega J_k=\Phi_{k+1}\quad(0\le k\le3),
 \qquad \partial_\Omega J_4=0,\qquad
 \partial_\Omega\Phi_r=0 .
$$
The second derivatives cancel in pairs by antisymmetry. Moving
the odd derivative across the $k+1$ letters contributes
$(-1)^{k+1}$. Inserting the new differentiated letter into
the orientation moves its index past the $k$ previous indices.
The $k+1$ choices of that letter implement full
antisymmetrization and cancel the denominator. The
[component calculation](current.py) checks these statements
before any commuting restriction.

On one diagonal entry, replacing the trace by that entry,
$\Phi_r$ is the term with $r$ derivatives in the ordered product
$$
 (\eta_1-\partial_1 c)
 (\eta_2-\partial_2 c)
 (\eta_3-\partial_3 c)
 (\eta_4-\partial_4 c).
$$
Multiplication by the full product followed by top extraction
substitutes $\eta_i=\partial_i c$. Translate all four odd variables
to verify this identity. In particular the source $\Phi_0$ for
the whole stack is $N\eta_1\eta_2\eta_3\eta_4$. It does **not**
come from a linear disk with an open leg.

## What fixes the relative couplings

Test the local mixed equation with two divergence-free primary
closed inputs on a diagonal open field. Assume the rank jump is
represented by the fixed background
$$
 b=q\,\nu(y)\,\eta_1\eta_2\eta_3\eta_4,\qquad
 \nu(+0)-\nu(-0)=N,
$$
in the cubic $g\operatorname{Tr}(\alpha_0+b)^3/3!$. Here $q$ is the
closed field per unit flux. The identification of this background
with physical Romans flux is a hypothesis. No value at the wall
is needed yet.

Let the two closed inputs have polyvector degrees $i,j$ with
$i+j\le4$. On one diagonal colour, the first variation of the
disk with a closed input $\mu$ of degree $i$ gives $d_i$ times
$\mu$ evaluated at $\eta=\partial c$. Integrating a varied
derivative by parts gives the undifferentiated variation once
more. Terms differentiating $\mu$ vanish by zero divergence,
those differentiating another first jet by symmetry. All $i+1$
contributions coincide. An off-diagonal variation has vanishing
trace. Pairing the two variations with the open kernel therefore
gives coefficient $-d_i d_j$. This is the
[open tree sign](../../ninedim/NINEDIM.md) in the convention
where the superfield integral evaluates with $+v_4$.

For $i+j>0$ contract the cubic with the disk through the closed
kernel. The wall source in bulk notation is
$dy\,\delta(y)\,d_{i+j-1}J_{i+j-1}$. Applying the odd divergence
gives $-dy\,\delta(y)\,d_{i+j-1}\Phi_{i+j}$.
The remaining top tangential coefficient has odd parity. Moving
$dy$ past that coefficient removes this minus sign. By the
substitution identity the same two inputs now give coefficient
$+g d_{i+j-1}$. The factor $1/2$ left from the cubic cancels on
polarizing its remaining legs.

For $i=j=0$ the free differential on the shifted cubic gives
$$
 -\frac g2\operatorname{Tr}\big((d b)\alpha_0^2\big),
 \qquad d b=qN\,dy\,\delta(y)\,\eta_1\eta_2\eta_3\eta_4 .
$$
Here $d$ is the bulk free differential on the fixed background.
Indeed only the fluctuating fields vary. Integrate the derivative
of the full cubic by parts and use $b^2=0$. Moving $dy$ to
its extraction position again gives a plus. The open trace
contributes $N$ for the two scalar variations.

These tests use closed waves independent of the normal coordinate,
with vanishing free differentials. For the scalar against degree $k$
one may take the latter polyvector constant on a coordinate
$k$-plane and give the scalar momentum opposite to the sum of the
$k$ independent open momenta. For two scalars use constant inputs.
Distribute the top tangential form among the external fields.
The tensor tested is then nonzero. The free variation of a regular
local disk with two closed insertions vanishes on such waves and
its classical open differential vanishes on commuting inputs.
With no other wall source in this sector the necessary equations
are therefore
$$
 d_0^2=gq,\qquad d_0 d_k=g d_{k-1}\quad (1\le k\le4).
$$
For $g d_0\ne0$ they imply
$$
 d_k=d_0(g/d_0)^k,\qquad
 d_i d_j=g d_{i+j-1}\quad(1\le i+j\le4).
$$
All two-input coefficients on this commuting test cancel.
Deleting the open centre removes the two scalar variations and
leaves $gqN$. Thus a traceless-only wall with nonzero jump
requires another source of this variation. This test concerns the
field content of the stated model. It does not determine the
physical mass spectrum of a Stückelberg system.

## Absolute scale in D8 units

For the constant top polyvector at flux $\nu$ the disk with $k=4$
has coefficient $q d_4\nu/5!$ of the single-trace transgression.
Using the [Green–Hull–Townsend normalization](../roots/phase.md#a-wall-carrying-a-bundle)
of the gauge term, this is $\pm\nu/(1920\pi^4)$, so
$$
 q d_4=\frac{g^3}{d_0}=\frac{\pm1}{16\pi^4}.
$$
This matching uses the gauge-field coupling per unit of homogeneous
flux, independent of the subsequent anomaly test. In particular
$$
 \begin{aligned}
 d_k d_{3-k}&=q d_4\qquad(0\le k\le3),\\
 g d_0 d_2 d_3=g d_1^2 d_3=g d_1d_2^2=g q d_3^2
 &=(q d_4)^2,\qquad
 \frac{(q d_4)^2}{4}=\frac1{1024\pi^8}.
 \end{aligned}
$$
The last three-disk comparison thus uses no fit to the two-loop
open coefficient. The mixed equations and flux identification are
independent conditions on a proposed coupling. The twisted IIA
proposal alone does not supply the numerical $d_k$.
