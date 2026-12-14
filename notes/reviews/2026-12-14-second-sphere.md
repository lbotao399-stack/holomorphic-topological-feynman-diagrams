# Independent check of the second sphere on four unrestricted vectors

This calculation starts from an ordinary cubic action without
polarization factors. It computes both box tensors by interior
cubature, contracts both first corrections with an alternating
tensor, and differentiates the cubic by the left product rule.
The check is at the holomorphic reference connection of the
[cubic construction](../../explore/twistor-type-i/twistor/heat/cubic_primitive.md)
using the [single-chart choice](../../explore/twistor-type-i/twistor/heat/mixed_ward.md#a-version-adapted-to-a-single-affine-chart).

## The action checked

Use the flat coefficient convention of the
[first scalar solution](../../explore/physics/anomalies/ks-exchange/first_scalar.md).
Write $U=GV$ and $T=\log G$ in the flat model. In the first
twistor chart $G=(1-\lambda F^2\phi)^{-1}$, retain $U=GV$ but
use $\partial T=\partial\log G+2\partial\log F$. This change
accounts for the volume $\Omega=F^{-2}d^3z$. Indeed, after
removing the Dolbeault part, the scalar rule in that chart is
$$
 d\log G=\lambda G\operatorname{div}_{\Omega}V
        =\lambda(\operatorname{div}U-U(T)).
$$
The second divergence is for the ordinary affine volume.
The corresponding vector rule is
$dU=-\lambda U\cdot\partial U$. Both follow as well from
the cancellation of variations of the weighted vectors in
the first scalar solution. Only derivatives of $T$ are needed.

In the following expressions $p,q,r$ act on the three
consecutive copies of the total odd vector, and $h,u$ on one
or two copies of the even scalar $T$. All are incoming
holomorphic derivative symbols. Subscripts $a,b,c$ mean
contraction with the first, second and third vector directions
respectively. The three vector factors stay in that order
when multiplying out, including when the written coefficients
are commuted. The determinants give top forms in that order
of covectors. With $N=1/(8\pi^3)$ the action checked is
$N\lambda^3/1152$ times the integral of the following sum,
with **no further factorials**.
$$
 \begin{aligned}
 &\det(p,q,r)\big[
 p_a p_b(18p_c+54q_c+9r_c)
 -13p_a q_b r_c+66p_a r_b q_c
 +72q_a p_b p_c-8q_a r_b p_c\big]\\
 &+\det(p,q,h)\big[
 -18(p_a+q_a)p_bu_c-27q_a h_bu_c
 +9q_a u_b(p_c+q_c-u_c)\big].
 \end{aligned}                                                       \tag{1}
$$
The first line has one undifferentiated scalar factor $T$.
Interpret its determinant as
$-\det(p,q,h)$ by total momentum conservation, so the formula
requires no logarithm branch. This same substitution holds
after differentiating the action since a product takes the
sum of the momenta at that slot. Polarizing (1) amounts to
alternating over the three vector labels and summing over
permutations of the scalar labels. Thus a coefficient in
the [distinct signed orbit convention](../../explore/twistor-type-i/twistor/heat/closed_ward.md#a-local-cubic-with-thirteen-coefficients)
with denominator 384 is the coefficient in (1) multiplied by
the stabilizer size and divided by three.

## Four-slot signs and scales

We record integers in units $N\lambda^4/5760$.

1. **Action variation.** Varying an even slot in (1) crosses
   three odd inputs and has sign minus. Its terms are therefore
   minus the divergence and plus the coefficient derivative
   along the new vector. For the vector in position $l$,
   starting at zero, insert the ordered pair $i,j$, with
   coefficient $-(-1)^l k_j(U_i)$, direction $U_j$, and momentum
   $k_i+k_j$. Here $k_i$ is the incoming momentum of the
   corresponding external vector. In both rules sum all
   permutations of the four labels with the sign of their
   final written order. Permute any remaining scalar labels
   without signs. Multiply by five for the units above.
2. **Tree.** On the first pair $i,j$, the twice-normalized
   trace at a test vector $X$ is
   $\operatorname{Tr}(M_i[M_X,M_j])$ for Jacobians with the
   vector index on the left. The current $Q$ from this pair
   to the other is the sum of the two incoming momenta and
   any scalar momentum there. In the last Jacobian slot
   the first correction contains
   $e^{-T}\partial(e^T X)=\partial X+X\,\partial T$.
   Thus use $-Q$ in this slot without a scalar, and the scalar
   momentum when present. There can be at most one scalar at
   each end. At the other end the current is reversed. Sum
   over directions $a,b$ of the two test vectors with
   $\epsilon_{abc} Q_c$, positive for the reference
   word consisting of two inputs, the two ends of the edge,
   and the other two inputs. The change of sign on reversing
   the current cancels the one exchanging $a,b$. The four
   labels are alternated and the result divided by eight
   for the two pair orders and two choices of first end.
   The overall factor is
   $5760\cdot(-1/2)^2\cdot(1/2)\cdot(1/2)^2=180$ from the
   two first-correction coefficients, the closed edge and
   the two halves in the traces.
3. **Boxes.** On the three independent momenta choose the
   unit frame, so the ordered determinant is one. Use all
   24 orderings and the 35-node degree-four rule of the
   [earlier interior cubature](2026-12-13-transverse.py),
   allowing all three directions at each slot. Each of the
   four open factors there is the evaluated sum of the two
   adjacent currents. Since $y_i-y_{i-1}=k_i$ this is
   $-2(k_i/2-y_i)$ evaluated on the vector. Thus the open
   output, including $24/48$, is $8O$ in the
   [heat normalization](../../explore/twistor-type-i/twistor/heat/closed_uv.md#unrestricted-four-vector-coefficient).
   The alternating matrix products on the sphere give $C/2$.
   The even marked divisor is $1/2$ and the four negative
   couplings have positive product. Hence the two returned
   outputs get factors $360$ and $5760$ respectively. The
   first is multiplied by the colour dimension 28 when
   taking the sum. Neither box has explicit $T$ after using
   the weighted vectors.

## Exact scope of the check

Fixing the first three vector momenta to the unit covectors
is sufficient. All six contributions are multilinear in the
four external vector directions and transform by the same
determinant character. In particular, in the tree both
variational derivatives are covectors and the third covector
is the current. The matrix traces transform by conjugation.
Every independent triple is obtained by a change of basis.
The identity on that open set extends to all triples by
polynomiality. Take the fourth momentum to be the negative
sum of the other three and the explicit scalar momenta.
The latter are independent polynomial variables, up to six.
The test therefore checks the entire local identity modulo
total derivatives, including nontransverse jets.

The [replay](2026-12-14-second-sphere.py) runs through
$3^4$ basis entries for each scalar count. The table counts
nonzero integer coefficients including their vector labels.

| Explicit scalar count | Disk before colour | Sphere | Trees | Divergence | Scalar transport | Vector variation |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 21 | 36 | 57 | 69 | 0 | 0 |
| 1 | 0 | 0 | 516 | 495 | 1533 | 1416 |
| 2 | 0 | 0 | 972 | 0 | 6702 | 6624 |

All sums vanish identically with the indicated colour.
Higher counts cannot occur in these independent variables.
The identity permits arbitrary moving scalar multiplicities
upon substituting the series for the weighted inputs and the
scalar derivatives. It tests the reference equation. The
short-time estimates and the passage from that equation to
the global action are separate steps.

The [record](2026-12-14-second-sphere.json) includes the
absolute coefficient sum and a digest of the ordered list
for every entry. From this directory run

~~~sh
python3 -B 2026-12-14-second-sphere.py | cmp - 2026-12-14-second-sphere.json
~~~
