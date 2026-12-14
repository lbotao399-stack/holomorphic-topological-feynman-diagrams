# The two flat actions of a single curved solution

Use the [forward solution](all_orders.md) and the two standard
affine charts with coordinates $y=(z,v_1,v_2)$ and
$P(y)=(-1/z,v_1/z,v_2/z)$. In either chart write
$p=\partial\log(1+|y|^2)$ for the projective connection
covector in that chart. Write $\psi_i=\bar\partial p_i$.
All expressions in these variables are in the polynomial form
of the forward construction. Scalar fields retain their
arbitrary multiplicities.

**Result.** Extract the trivalent local density and set $p=0$
in its own affine frame, **including all its pure holomorphic
jets**. Each of the two resulting actions solves the corresponding
[flat contact equation](../../../physics/anomalies/ks-exchange/minimal.md)
at every order, with no alteration of either flat operation.
In the first frame, the second value pulled back is obtained
instead by setting $p=\partial\log z$ with its full jets.
The jump is computed by a polynomial formula below. In
particular the two extractions do not give strictly identical
interactions on the overlap. This is a comparison of local
equations. The finite-time propagation in the construction
uses the curved metric throughout.

## Flat evaluation is compatible with the four-slot equation

Use $p=0,\psi=0$ as a substitution in the coefficients of a
local expression written with the exterior factors of the
inputs separate. It commutes with pure holomorphic derivatives:
$\partial_i p_j=-p_i p_j$ and
$\partial_i\psi_j=-p_i\psi_j-p_j\psi_i$.
Other holomorphic coefficient functions, in particular
derivatives of $F$, stay in the calculation. Holomorphic
integrations by parts are respected. Equivalently eliminate
one active test momentum by moving all holomorphic derivatives
off that test, and work with the resulting independent jets.
The evaluation does not set any of the moving fields to zero.

At four active slots, (3) of the [forward proof](all_orders.md#one-weight-calculation-for-all-graphs)
selects trivalent vertices and curvature order zero.
It follows that every heat graph needed here is computed by the
leading Euclidean Gaussian with all the vertex multipliers and
their holomorphic derivatives. The pure holomorphic derivatives
of normal frame changes at the centre, when moved back to the
affine frame, use the projective connection and its derivatives.
These corrections all vanish upon the same substitution.
The single heat sewing is already tensorial. A term with a
fixed positive exterior degree cannot be needed in this
equation. The free scalar variation preserves the substitution.
The integrated four-slot identity holds before evaluation as
a polynomial identity after anchoring. Thus its evaluation
is a four-slot identity for precisely the extracted vertices.

We check that the remaining operation is the flat one in the
project's normalization. This step is needed because an equality
of principal symbols would by itself lose lower derivatives on
the multipliers.

## Ordered sign, arbitrary cycles and all derivatives

Take a connected trivalent graph of loop number $\ell$ with
four active external flags. Its numbers of vertices and edges
are $2\ell+2$ and $3\ell+1$. Ground the last vertex. Use
[the incidence convention](../../../../code/htk/CONVENTIONS.md#1-graph)
with $B$ positive at the tail, $C_T$ the fundamental cycles
of a tree $T$, $\sigma_T$ its incidence sign including the
edge shuffle, $C$ with first cycle oriented by $\sigma_T$,
and $U=\det(C_T\operatorname{diag}(t)C_T^{\mathsf T})$.
At zero loops orient the edge into the ground, with $U=1$.

At each site take a wave for the **entire** site multiplier,
so in particular it includes any moving scalar and coordinate
weight assigned to that site. Holomorphic derivative placements
on individual local factors can be recovered by keeping separate
wave variables for their jets. The vertex source is the sum
of the local wave covectors. Eliminate the ground source by
conservation. At positive edge times $t$ the Gaussian average
replaces the barred displacement of each edge divided by
$2t_e$ by the current $y_e$ determined by
$$
                   B^{\mathsf T} y=\text{source},\qquad
                   t y=B(B^{\mathsf T}t^{-1}B)^{-1}\text{source}.
$$
Here $t$ acting on columns means the diagonal matrix.
This follows by shifting the Gaussian with that linear
holomorphic source. There are no barred-barred covariances,
so products use those same currents jointly. A kernel
derivative at a tail supplies $-y_e$ and one at a head
$+y_e$. In the closed pair the intrinsic derivative is at
the head on propagation of the tail covector, hence gives
$\rho\det(\alpha,\beta,y_e)$ on the ordered covectors
$\alpha,\beta$. This rule applies on the heat mark too.
It accounts for all derivative distributions by the product
rule, since no holomorphic derivative hits a barred difference.

Use the exterior-left order of
[the direct heat check](../../../../notes/reviews/2026-12-14-box-heat.md#shift-and-order).
Both types of propagating letters are odd. The sign from
moving them to ordered pairs and external letters is precisely
the odd permutation sign. Scalar letters are even. To see
that no additional relative sign depends on the species
or mark position, write a flag as $\theta^I\psi_I$ with
coefficient parity $1+|I|$ for a propagating letter. Moving
a pair operation of parity $b$ to its two coefficients and
the first coefficient past the second exterior factor gives
$(-1)^{b(|I|+|J|)+(1+|I|)|J|}$. Thus the shifted coefficient
pairs of the direct heat check become the ordinary exterior
kernels. Pair the even lines first. They leave even exterior
blocks, and the heat pair comes last. Top exterior extraction
at every vertex commutes with the pairs as a whole since
$3(2\ell+2)$ is even. Each extracted initial vertex has
even coefficient. This allows the extraction to be made once
on the complete product.

Let $j$ be the heat edge numbered from zero. In edge order
the exterior factors are the three-dimensional volume on the
differences at the mark and its contraction by $2y_e$ at
each other edge. Replace nonroot variables by differences
from the root. This change of exterior basis has determinant
one. The edge forms saturate the relative generators, so all
external factors are transferred to the root. To compute the
remaining scalar remove the factors two temporarily. Append
one column per unmarked edge to the matrix $B\otimes I_3$
of differences. In row $(e,a)$ of edge-major order the entry
of column $f$ is $\delta_{ef} y_e^a$. Call the appended
matrix $Y$. Then the relative exterior scalar is
$$
                       (-1)^j\det[\,B\otimes I_3\mid Y\,].             \tag{1}
$$
Indeed insert an auxiliary odd generator per appended column
at its own edge in the product of volumes. Extracting the
generators gives exactly the interior contractions. Each
generator before the marked volume crosses one odd volume,
and all the remaining two-forms are even. This gives the sign.

Moving the tree blocks to the front and eliminating the
incidence columns gives the cycle-major minor of
$(C_{T,re}y_e^a)_{(r,a),e\ne j}$ times $\sigma_T$.
The shuffle exchanges blocks of odd size three and the
tree determinant occurs cubed. For $\ell>0$ the incidence
sign is absorbed by $C$ since the changed cycle has three
rows. Passing to coordinate-major order now contributes
$(-1)^{3\binom\ell2}$. Thus (1) is
$$
             (-1)^{\binom\ell2}\,t_j U^3 D(t),                       \tag{2}
$$
where $D$ is the [reduced scalar density](../../../../code/htk/CONVENTIONS.md#2-reduced-kernel).
The zero-loop formula follows directly. In positive loops
the Gaussian determinant cancels $U^3$: the product of
edge times times $\det(B^{\mathsf T}t^{-1}B)$ is $U$ by
the tree formula. The remaining normalization with the
$3\ell$ factors two restored is
$$
       2^{3\ell}\,8^{-\ell}(2\pi)^{-3\ell}
                         =(8\pi^3)^{-\ell}.
$$
Here a scalar heat kernel in the ordered volume uses a
factor $1/8$ and each relative integration restores one.

Fix the heat time to one by simultaneous scaling. The
remaining times range from zero to one. By (2) and homogeneity,
each such chart integrates the projective density over the
region where its heat edge is largest. The tie boundaries
are null sets and the tested integrals converge by the
[short-time theorem](all_uv.md). A bridge in a positive-loop
graph has zero marked minor: the corresponding column in
the cycle matrix is zero, and when it is the omitted column
the other columns have the positive time relation. Such
a graph contributes zero, consistently with the requirement
that cutting the distinguished heat pair leave a connected
graph. Therefore the heat sum fills the complete projective
domain, with normalization
$(-1)^{\ell+\ell(\ell+1)/2}(8\pi^3)^{-\ell}$ since the sign
exponents differ by $2\ell$. In an unlabelled graph one may
sum all positions before dividing by its symmetry order:
each orbit contributes the reciprocal order of the stabilizer.
The one-edge sewing comes from the bracket instead. These
are exactly the [flat pair signs and weights](../../../physics/anomalies/ks-exchange/README.md#derivatives-signs-and-calibration).

## Change of the flat action

Let $J_3(p)$ denote the resulting trivalent polynomial in
the **first** frame before flat evaluation. It contains no
$\psi$. Put $q=\partial\log z$. The affine metric potential
at the transformed point changes by $-\log |z|^2$. Thus after
pullback the other chart's zero connection means $p=q$.
In particular $\partial_i q_j=-q_i q_j$, so this substitution
commutes with pure holomorphic differentiation as well.
Transform all input jets, including those of the uncontracted
scalar, before evaluating. One obtains the following exact
comparison of the two flat **solutions**:
$$
                   I_0=J_3(0),\qquad P^* I_1=J_3(q).                \tag{3}
$$
The subscripts here refer to charts. On either divisor an
extra logarithmic normal costs one zero. The count in
[the regularity argument](all_orders.md#lower-valences-and-regularity)
therefore also applies after either substitution. For the
negative orders use the intrinsic leading vertices and the
same globally chosen corrected sphere in both charts.
This proves regularity of (3) at all orders.

There is a formula for the difference that uses only lower
active valences and earlier topology degrees at every new
$r\ge2$. Compute the three-slot local defect **before** adding
a trivalent vertex at $r$. Anchor and write the fixed one-form
as $\sum_i\psi_i B^i(p)$ in front of the holomorphic volume,
including the weights and moving inputs in $B^i$. Then
$$
        (P^*I_1-I_0)_r
            =\int_0^1\sum_i q_i B^i(tq)\,dt                         \tag{4}
$$
with the original density, sum over monomials and integration
over space understood. All pure derivatives have been
evaluated symbolically before taking the segment $tq$.
Indeed the geometric trivalent term is precisely (5)
of the forward proof at $d=3$, with $p_0=0$. The remaining
trivalent addition is holomorphic and cancels from the
difference. The expression is polynomial integration. A
homogeneous term of degree $j$ in $B^i$ has divisor $j+1$.
It does not mean that intermediate $tq$ for $0<t<1$ define
flat projective connections. More generally one can use any
two nonvanishing affine linear denominators locally and take
the difference of the corresponding evaluations. The
one-form is closed in $p$ by the three-slot equation, so
the prescription has the endpoint composition law.

## What already changes on the disk

For the adjusted disk at $r=0$ take $U=GV$ as before and
write $D_U=\operatorname{div}_{dy}U$, $f_U=q(U)$.
In the [two-form units](closed_next.md#affine-disk-choice)
against the second weighted gauge input and the derivative
of the first, the only connection-dependent term is
$$
  \tfrac12(q-2p)\wedge
       \partial\big(D_U-2 f_U+(q-2p)(U)\big).
$$
At the two endpoints, its values are
$\tfrac12q\wedge\partial(D_U-f_U)$ and
$-\tfrac12q\wedge\partial(D_U-3f_U)$ respectively.
The derivative uses the endpoint jet rule above. The
second minus the first is
$$
                 -q\wedge\partial\operatorname{div}_{\Omega}U .
                                                                    \tag{5}
$$
In particular this jump need not wait for one scalar.
With no spectator we have
$\operatorname{div}_{\Omega}V=z^2\operatorname{div}_{dy}u$
for the regular representative $\iota_u dy=\eta$.
At $z=1$ take $u=(0,v_1^2/2,0)$, first weighted gauge
input $v_2$, and set $v_1=v_2=0$. The coefficient against
the second gauge input and $dy$ in (5) is $-1$, in units
$\lambda N/4$, $N=1/(8\pi^3)$. No total derivative can
remove it. On divergence-free inputs at this multiplicity
the jump vanishes. It is exact for the linear scalar
differential: replace the divergence of the regular vector
in (5) by the regular scalar and keep the vector variation
first. This is why (3) need not be the
[triangular comparison with a fixed off-shell scalar-free value](../auxiliary/transport.md#moving-a-partial-solution).
That construction fixes an additional choice of representative.

For example with $s$ labelled scalars $\Phi_i=F^2\phi_i$
put $M_S=\prod_{i\in S}\Phi_i$ for any subset of the
labels, including $M_\varnothing=1$. Use $A_*,B_*$
for the two intrinsic gauges $FX,FY$, and write
$\delta V=\operatorname{div}_{\Omega} V$. Removing
$\lambda^{s+1}N/4$ from the difference gives the fully
polarized formula
$$
 -\sum_{S\sqcup R=\{1,\ldots,s\}} |S|!\,|R|!\!
   \int B_* q\wedge
   \partial\big(M_S\delta V+V(M_S)\big)\wedge
             \big(M_R\partial A_*+\tfrac12 A_*\partial M_R\big).
                                                                    \tag{6}
$$
Indeed $\operatorname{div}_\Omega(GV)=G\delta V+V(G)$
and $\sqrt G\,\partial(\sqrt G A_*)=
G\partial A_*+\tfrac12 A_*\partial G$. Each of the two
copies of $G$ gives precisely the factorial of the set
assigned to it. For the displayed jets at $z=1$ and
constant intrinsic scalar labels equal to one, the answer
in these units is $-(s+1)!$. This tests the off-shell
difference separately from the previously normalized
transition.

The [exact checks](flat_values.py) compare (1) with the
projective minor, including repeated derivative insertions,
and test (6) against the direct metric endpoints.

~~~sh
python3 -B flat_values.py | cmp - flat_values.json
~~~
