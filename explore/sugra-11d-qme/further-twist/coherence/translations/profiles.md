# A holomorphic coupling with a local divergence symmetry

Start with any solution $A_*$ of the [local equation](README.md)
with differentiated vectors in its corrections. The two new
couplings of order four can be **arbitrary holomorphic functions**
with independent jets, constant along the real direction.
One can change the profile by a divergence with a local compensating
flow. No inverse spatial derivative is used. For a field-strength
background the deformation can preserve $V=\int\nu$ exactly.

The assertion is formal in the couplings on the puncture $f\ne0$,
at fixed $g\ne0$. The profiles are external fields with no Wick
contractions. The result concerns their local response, including
all contact terms. It assumes no convergence or global integral
of a noncompact source.

## Which infinitesimal couplings admit profiles?

Give a single even profile $\phi$ signed arity and weight zero.
An integrated term linear in $\phi$ has a unique form
$\int\phi Z$ after integration by parts. Its coefficient $Z$
is an **absolute** jet expression. Indeed the Euler derivative
with respect to the free source recovers $Z$. At tree level the
differential of that expression is $D=d_\Delta+Q_g$.
At constant $\phi$ the resulting map on cohomology is precisely
the exterior-zero injection in [the translation splitting](groups.md#exterior-degree).

Thus if a closed linear response at a lower order is trivial on
constants, it is already exact with its profile. Remove it by a
source-linear flow, then repeat. The first nontrivial response
must be in the exterior-zero action group. Only **order four**
occurs. In particular adding derivatives of an external coefficient
cannot promote either the third-order scalar class or the
fifth-order integrated Metoki class. This test is for a first
infinitesimal variation with the original parameters fixed.

Count an occurrence of the new source as order four. Take its
leading $Z$ from the absolute class of arity eleven and weight
35 in [the group calculation](groups.md#computation-of-the-extra-summand).
Let $D_*=D_{A_*}$ be the quantum linearization on integrated
terms with one source, also acting on their unique coefficients
after integration by parts. The equation $D_* Z=0$ can be solved
to all orders with this leading term. The error at subsequent
order $k>4$ is $D$-closed by $D_*^2=0$. It is an **absolute**
defect of arity $4+2k$ and weight $10k-5$, hence exact. When
$A_*$ uses field strengths above $I$, the same vanishing holds
before adjoining the scalar. Indeed in the first row of (2)
of the group calculation with $e=1$ there is no surviving
entry for $k>4$.

To justify the operator with sources, treat the profile jets as
uncontracted flags. One may adjoin a conjugate absent from all
vertices. The polynomial contact identities use just the original
pairings and total differentiation on the remaining flags.
They still hold. At fixed orders and density count the
[Laurent argument](../quantum.md#closure-under-the-heat-contacts)
uses only finite jet derivatives. In a term multilinear in
distinct sources one may test the residual by the Euler
derivative of any one of those sources. This also proves the
integration injection for field strengths, since the remaining
absolute field-strength jets embed in potential jets.
For field-strength inputs the polarized Euler current of
$\gamma$ is still divergence-free, including derivatives of the
source. This excludes $\beta$ in the graph by the
[contracted divergence test](../README.md#differentiated-vector-representatives).
The remaining Chern variations retain only field strengths.
These arguments apply to multiplication of the chosen
field-strength **density** before integration.

## Five-step descent

Take external alternating tensors $\phi^{a_1\ldots a_j}$
of arity $j$, principal weight $-2j$ and parity $j$ modulo two,
with $\phi$ for $j=0$. Use the source differential
$$
 \delta\phi^{a_1\ldots a_j}=D_b\phi^{b a_1\ldots a_j}
       \quad(j<5),\qquad
 \delta\phi^{a_1\ldots a_5}=0 .
$$
Here $D_b$ takes total holomorphic derivatives.
Commuting derivatives and alternating slots give $\delta^2=0$.
In the source equation replace $d_\Delta$ by $d_\Delta+\delta$.

For one source encode its ordered components by exterior labels
$\xi^{i_1}\cdots\xi^{i_j}$ to the left of the dynamical
coefficients. These labels encode **one** tensor, not a product
of profiles. Write $D_i$ on coefficients for dynamical total
derivatives. The [affine insertions](../quantum.md#closure-under-the-heat-contacts)
$\mathcal I_i$ satisfy
$$
 \{D_*,\mathcal I_i\}=-D_i.
$$
At tree level this is the insertion identity on jets. In the
polarized Wick operations the two linear endpoint changes cancel.
The variation of the background is $\mathcal I_iA_*=P_i$,
the quadratic translation Hamiltonian. In a heat contact it
vanishes by the unsourced bivalent test, since the spectator
belongs to another vertex. At tree level $P_i$ differentiates
just the dynamical coefficients. This last derivative must be
retained in the presence of the source.

After integration by parts the full unary operator is
$D_*-\xi^iD_i$. With $U=\xi^i\mathcal I_i$ even,
$$
 [D_*,U]=\xi^iD_i,\qquad [U,\xi^iD_i]=0,\qquad
 D_*-\xi^iD_i=e^U D_*e^{-U}.
$$
Thus use $e^U Z$ for the complete linear term. It ends in
exterior degree five. The label contraction $h_i$ is the left
derivative in $\xi^i$. Since $[h_i,U]=\mathcal I_i$, we have
$$
 (\mathcal I_i-h_i)e^U Z=0 .                                    \tag{1}
$$

## All nonlinear contact terms

Polarize $b\ge2$ occurrences of this one external system,
then take graded symmetric invariants under permutations of
the $b$ source slots. For slot $s$ write $p_{s,i}$ for the
momentum representing its derivatives and $\xi_s^i$ for its
exterior labels. Write $P^{\rm tot}_i$ for the sum of the
momenta and $\bar\xi^i$ for the arithmetic mean of the labels.
Modulo total derivatives one eliminates $P^{\rm tot}_i$ by
$-D_i$. The five commuting operators give a unique normal form,
by polynomial division one direction at a time. The independent
relative momenta are the components of
$q_{s,i}=p_{s,i}-P^{\rm tot}_i/b$ subject to zero sum.

A polarized contact with a single distinguished input carrying
all $b$ slots sees just the total momentum of their product.
Each total derivative of the source product multiplies by
$P^{\rm tot}_i$. Before elimination this is independent of
every relative momentum. After elimination it acts by $-D_i$
on the dynamical part. Thus the unary operator $D_*$ commutes
with both multiplication and differentiation in the independent
relative momenta.
The full differential here is
$$
 D_*-\bar\xi^iD_i+d_{\rm rel},\qquad
 d_{\rm rel}=
 \sum_{\substack{1\le s\le b\\\mathrm{source\ slots}}}
       q_{s,i}(\xi_s^i-\bar\xi^i)\wedge .
$$
Choose dual coordinates for the sum-zero part, so that
$d_{\rm rel}$ wedges by $q_i\eta^i$ in $m=5(b-1)$ independent
directions. Let $\iota_i$ delete the exterior label $\eta^i$.
Use the joint contraction $\sigma=(\partial/\partial q_i)\iota_i$.
With $E_q,E_\eta$ counting relative polynomial and exterior degrees,
$$
 \{\sigma,D_*-\bar\xi^iD_i\}=0,\qquad
 \{\sigma,d_{\rm rel}\}=E_q+m-E_\eta .
$$
For one direction the latter identity reads
$q\partial_q+1-\eta\partial_\eta$.
Its sole zero eigenvalue requires constant relative polynomial
and top relative exterior degree. This exterior line transforms
by $\operatorname{sgn}^5=\operatorname{sgn}$, since permutations
act on five copies of the sum-zero representation. The diagonal
labels and dynamical coefficients have trivial permutation action.
There is **no invariant** on the exceptional line. Consequently
$$
 h=\sigma(E_q+m-E_\eta)^{-1},\qquad
 \{h,D_*+\delta\}=1
$$
on the graded symmetric terms of degree $b$. This inverse only
divides by positive integers. It preserves weight and lowers
arity by one.

For the first unsolved source degree $b$ let $R_b$ be the
residual. The signed identity gives $(D_*+\delta)R_b=0$.
Use the actual local correction
$$
 A_b=-hR_b .
$$
It changes no smaller source degree. This gives all contact
terms recursively. For fixed complete unary data the same
contraction removes a first difference by a source-dependent
flow. These assertions use **one** source type. Several types
can carry an additional alternating representation.

For the two arbitrary independent profiles substitute, in
every alternating degree including zero,
$$
 \phi^{a_1\ldots a_j}\longmapsto
 \lambda^4\phi_1^{a_1\ldots a_j}
 +\lambda u\,\phi_2^{a_1\ldots a_j}.
$$
This commutes with all total derivatives, source differentials
and contractions. Thus existence for two profiles follows
without assuming a vanishing theorem for several source types.
On a field-strength background the entire construction stays
in field strengths and preserves the linear volume. Each source
occurrence has order four, so only finitely many degrees enter
at any parameter order.

## Exact translation response

On products $h_i$ acts by the sum of the label contractions.
It commutes with source jet differentiation. Equation (1)
persists on every $A_b$. In fact $\mathcal I_i-h_i$ is a graded
derivation through the Wick sum. In $R_b$ each nonlinear term
has at least two source-bearing inputs. A variation hitting
the background would insert $P_i$ in a positive-loop contact,
hence gives zero. A tree bracket already uses both slots.
The operator $h$ anticommutes with $\mathcal I_i-h_i$ because
its contraction uses only relative labels. This proves the
claim by induction.

Now set $\phi=c$ constant, with $c$ of order four, and all
higher external tensors zero. Denote the action by $A(c)$.
Let $K_i(c)$ be the coefficient of a constant odd first
descendant $\phi^i$ on the left at this background.
The original constant Hamiltonians obey
$$
 \boxed{\quad D_{A(c)}T_i=P_i+c K_i(c),\qquad
              D_{A(c)}K_i(c)=0 .\quad}                           \tag{2}
$$
Indeed the total insertion identity gives
$\mathcal I_i A=P_i+h_i A$, and $h_i$ at this specialization
replaces only the first descendant by $c$. The second identity
is the coefficient of the constant odd descendant in the master
equation. The leading class of $K_i$ is the insertion of $Z$,
nonzero in every nonzero direction by the [exterior splitting](groups.md).
In particular $[P_i]=-c[K_i(c)]$ in this representative, and
the [leading obstruction](README.md#ordinary-translations-and-their-inner-action)
detects both coefficients of $c$.

Finally take a path of profiles $\phi(s)$ and a supplied vector
$\psi^a(s)$ satisfying $\partial_s\phi=D_a\psi^a$. Set
$\phi^a=ds\,\psi^a$ and all higher tensors zero. This
substitution takes $\delta$ to the interval differential.
Writing the interaction as $A(s)+ds\,H(s)$ gives
$$
 \partial_s A(s)=D_{A(s)}H(s).
$$
This is a local flow in the given $\psi$ and its jets. Producing
a constant shift by an explicitly coordinate-dependent vector
would leave the translation-invariant equivalence problem.
Thus the flow does not identify the constant parameters in
the [classification](README.md).

The [exterior test](descent.py) checks the sign on all 1024
unary words, the relative contraction on 15296 words and the
top character on 5912 permutations. The opposite unary sign
fails in 2560 cases. [Output](descent.log).

~~~sh
python3 -B descent.py | cmp - descent.log
~~~
