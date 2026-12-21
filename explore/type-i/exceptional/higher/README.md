# Six higher primitive disks together through order five

Take the [exceptional primary solution](../order5.md) on the flat fivefold. Keep its two ordinary closed fields and the full gauge jets of the two simple factors. The following primitive first disks may be turned on **simultaneously through order five**, with independent coefficients on each factor. Exchange symmetry identifies the two coefficients in each row.

| Adjoint trace degree $m$ | Level $\ell=m-6$ | Gauge slots | Undifferentiated slots $s=2m-11$ | Constant Lie cochain degree |
|---:|---:|---:|---:|---:|
| 12 | 6 | 18 | 13 | 23 |
| 14 | 8 | 22 | 17 | 27 |
| 18 | 12 | 30 | 25 | 35 |
| 20 | 14 | 34 | 29 | 39 |
| 24 | 18 | 42 | 37 | 47 |
| 30 | 24 | 54 | 49 | 59 |

The [degree-eight obstruction](../octic/) still excludes the primitive at level two. The result here includes the equations with products of distinct constant modes. It is a local existence result for the indicated heat contacts, with no sixth-order claim on these six disks.

For the [full criterion](#criterion-for-all-ordered-trace-disks) on the specified family, only the primitive octic on either factor must be removed. A single [genuine representation](trace.md) of dimension $8091$ supplies all six higher primitives. Its traces appear in the [first positive Fourier level](series.md) of one exceptional block with the given oscillator factor. [Independent check of the mixed identity](equivariant.md).

## Nonzero integrated disks

On one simple factor take the symmetric polarization $T_m$ of
$P_m(X)=\operatorname{Tr}_{\rm ad}((\operatorname{ad}X)^m)$, with its diagonal value unchanged. Use the odd gauge field $A$, $Q_0 A=A^2$, $F=dA$ for holomorphic exterior differentiation $d$ and the [closed-coefficient-first convention](../descent.md#the-ordered-disk-and-its-transgression). The constant coefficient dual to the rank-five polyvector $B_{0,\ell}$ is an odd scalar with length $-s$ and no propagator. The disk is
$$
 \frac{(m-1)!}{5!(2m-6)!}
   \int B_{0,\ell}\,T_m\big(A,F^5,(A^2)^{m-6}\big).
$$
Indeed the cyclic word sum has $\binom{m-1}{5}$ choices of five derivatives among the derivatives and pairs, each of weight $(m-6)!/(2m-6)!$. The five one-forms are wedged. The transgression with its five-form coefficient taken is $-\operatorname{CS}(P_m)^{(5)}/m!$.

Include the two lower degrees $2,8$ before the six displayed degrees. For the [240 roots](../fourth.md#two-cartan-tests) and Cartan coordinates $x=(1,2,4,8,16,32,64,128)$ the [Jacobian test](check.log) gives
$$
  \det\left(
     m\sum_{\substack{\alpha\\ E_8\ \mathrm{roots}}}
               \alpha_i\,\alpha(x)^{m-1}
           \right)_{i,m}=261\pmod{1009}.
$$
Thus the eight traces are algebraically independent. Their degrees are the fundamental degrees of $E_8$. The polynomial subalgebra they generate and the full invariant ring have the same Hilbert series, so all eight are basic invariants. In particular the corresponding degree-$2m-1$ exterior generators in [Lie algebra cohomology](../octic/unrestricted.md#at-a-point-and-after-total-derivatives) are nonzero. The zero-form term of the transgression is
$$
        \operatorname{CS}(P_m)^{(0)}
          =\frac{m!(m-1)!}{(2m-1)!}\operatorname{Tr}_{\rm ad}(A^{2m-1}).
$$
As in the [first-order octic test](../octic/unrestricted.md#nonexactness-of-the-first-octic), this detects the integrated five-form. A boundary in the total horizontal resolution would at form degree zero require a constant Lie cochain boundary. Taking horizontal homology first, possible higher homology at weight five requires purely closed factors and has total length at most five. It cannot affect length $2m-6$ here. Thus each displayed disk is nonzero as an integrated cohomology class even allowing the two primary fields.

## Adding a constant adjoint parameter

For each gauge factor adjoin a constant even adjoint parameter $\phi$, of weight zero and length two, with no propagator. Work on simultaneous gauge invariants. Let $\iota_\phi$ be the odd derivation sending $A$ to $\phi$ and killing positive gauge jets, $\phi$, and all closed fields. It commutes with total derivatives since $d\phi=0$. The [leading differential](../columns.md#passing-to-the-integrated-equation) becomes
$$
 q_\phi=Q_0+\delta+\iota_\phi,\qquad
 q_\phi A=A^2+\phi,\quad q_\phi\phi=0 .
$$
Here $\delta$ acts on the primary closed fields by the two positive currents. Thus
$$
 q_\phi^2 A=\phi A-A\phi,\qquad q_\phi^2\phi=0.
$$
On all jets this square is the infinitesimal adjoint action with parameter $\phi$, zero on simultaneous invariants since $[\phi,\phi]=0$.

For the [total product](../descent.md#the-ordered-disk-and-its-transgression) put $D x=q_\phi x+(-1)^{|x|}dx$ with coefficient parity $|x|$, and $\mathcal A=-A$. Then $D^2=[\phi,\cdot]$. Along $t\mathcal A$ use the curvature
$$
 F_t=\phi+tD\mathcal A+t^2\mathcal A^2
      =(1-t)\phi+tF-t(1-t)A^2 .
$$
Direct differentiation gives
$$
 D F_t+[t\mathcal A,F_t]=0,\qquad
 \frac{d F_t}{dt}=D\mathcal A+[t\mathcal A,\mathcal A].
$$
Invariance of $T_m$ gives the transgression
$$
 \operatorname{CS}_\phi(P_m)
 =m\int_0^1 T_m(\mathcal A,F_t^{m-1})\,dt,\qquad
 D\operatorname{CS}_\phi(P_m)=P_m(F)-P_m(\phi).
$$
The right side has no five-form term for $m>5$. Hence the integrated disk with $\operatorname{CS}_\phi$ in place of $\operatorname{CS}$ is $q_\phi$-closed. The top term of $-\operatorname{CS}_\phi/m!$ is explicitly
$$
 \sum_{\substack{0\le h\le\ell\\\phi\ \mathrm{slots}}}
 \frac{(-1)^h(5+r)!\ell!}{5!\,r!\,h!\,(6+2r+h)!}\,
 T_m(A,F^5,(A^2)^r,\phi^h),\qquad r=\ell-h .
$$
Indeed the integral is that of $t^{5+r}(1-t)^\ell$ and $\ell$ is even. Each term has length $6+2\ell$ before multiplying by the odd constant. Setting $\phi=0$ gives exactly the prescribed disk.

## The integrated identity with the parameter

Let $K$ be the gauge cubic, $I$ the whole interaction including $K$, $\mathcal O(I)$ its integrated curvature, and $\mathbf Q_I$ the [contact operation with one marked input](../../../../subject/foundations/bv/marked/README.md#the-signed-identity-before-imposing-the-equation). Use
$$
 \mathcal O_\phi(I)=\mathcal O(I)+\iota_\phi(I-K).
$$
For the ordinary solution this changes nothing. Above order one the gauge slots are positive. In each ordinary first disk inserting $\phi$ on the undifferentiated slot gives a total derivative since the closed coefficient is closed and the remaining gauge factors are exterior derivatives.

The exact integrated identity is
$$
   (\mathbf Q_I+\iota_\phi)\mathcal O_\phi(I)
        =-\mathbf Q_I(\iota_\phi K)=0 .
$$
Indeed $\iota_\phi$ differentiates the surviving letters in each graph and anticommutes with differentiation in an odd input. Each edge pair is even in dimension five. For loop number $l$ the curvature has $4l+2$ odd input densities. Moving the even varied input to the last position contributes a minus sign per swap from the ordered kernel. The preceding input signs therefore give $(-1)^{4l+1}=-1$ for every position. This yields $\iota_\phi\mathcal O(I)=-\mathbf Q_I(\iota_\phi I)$ with the marked factorial. Now use $\mathbf Q_I\mathcal O(I)=0$ and $\iota_\phi^2=0$.

The marked input $\iota_\phi K$ has two gauge flags. Its tree bracket is the infinitesimal adjoint action up to the order of the two entries, since the anticommutator of $\iota_\phi$ and $Q_0$ acts by $[\phi,A]$. This vanishes on invariant $I$, including its $\phi$ dependence. In a loop a single incident edge is a bridge. With both flags incident the momentum at the site is zero. Its two consecutively oriented edges have identical cycle columns and currents, killing the projective cofactors by the [zero-momentum test](../third.md#the-three-loop-obstruction). This proves the identity with arbitrary products of the new disks.

## The length bound after integration

Remove the passive odd constants in a fixed monomial. At weight $w>5$, the invariant integrated cohomology of $q_\phi$ in the remaining length $t$ satisfies
$$
                       H^t(q_\phi)=0\qquad(t>w).
$$
For a term with $a$ undifferentiated gauge letters and $j$ parameters $\phi$, filter by
$$
                         p=t-a-2j .
$$
This counts length of the positive gauge jets and primary closed fields only, so $0\le p\le w$. Total differentiation preserves or increases $p$. Its leading action differentiates only those positive jets and closed fields. In the exterior resolution of translation, give each exterior letter weight one. The [positive homology bound](../columns.md#passing-to-the-integrated-equation) is five for the leading translation differential, with $A,\phi$ treated here as undifferentiated constant coefficients. Thus at $w>5$ taking the associated graded of the integrated quotient gives exactly the quotient by this leading translation. Invariant projection is exact.

At fixed $p$ the leading field differential consists of $\iota_\phi$, the variation $A\mapsto A^2$ of undifferentiated letters, and the action of those letters on the positive jets. All other variations increase $p$. Filter further by $a+j$. Only $\iota_\phi$ preserves it. The odd derivation taking $\phi$ back to undifferentiated $A$ and killing all other generators commutes with the leading translations and is equivariant. Its anticommutator with $\iota_\phi$ multiplies by $a+j$. Thus the leading cohomology requires $a=j=0$, so $t=p\le w$. Both filtrations are finite in each required length. The homotopy was used only after passing to the leading translation quotient.

## Solving the contacts

Keep the ordinary solution fixed and include the equivariant first disks. The [order estimate](../top.md#the-correction-at-higher-orders) still holds. Neither $\phi$ nor any new odd constant contracts. Each internal closed edge costs six units of weight, and a first disk has at most one contractible closed flag. A loop at the current order uses only lower terms. In a tree the gauge cubic and the first disks through a closed edge give exactly $Q_0+\delta$ on the new term. Including $\iota_\phi$ gives $q_\phi$ both for changing the interaction and for the leading variation of a residual contact.

At order $n$, suppose the lower equations solved. The integrated identity makes the residual $q_\phi$-closed. Repeated odd constants vanish. For a nonempty set of distinct passive modes let $S$ be the sum of their $s$ values in the table. After factoring them out, the weight and contact length are
$$
       w=5n,\qquad t=2n+4+S,\qquad
       t-w=S+4-3n\ge17-3n .
$$
At $n=2,3,4,5$ the lower bounds are $11,8,5,2$. Thus a local invariant primitive of the negative contact exists in length $2n+3+S$. Reinsert the odd constants with the differential sign. This argument applies coefficientwise, including the terms with different levels on opposite gauge factors. For symmetric coefficients take the exchange projection at every step. Finally set $\phi=0$. The extra term in $\mathcal O_\phi$ vanishes, so the result solves the original equation through order five.

For the primitive octic the same arithmetic gives $s=5$ and $t-w=0$ at order three. Its [nonzero fifteen-jet obstruction](../octic/) is allowed by the bound.

## Criterion for all ordered trace disks

Fix the primary vector and trivector disks and the field content of [the descendant complex](../descendants.md). On each diagonal starting at rank five and even level $\ell\ge0$, prescribe the ordinary [ordered one-disk operation](../../../taxonomy/10d-order-three/exchange/primary/onedisk.md) for a linear combination of orthogonal traces, continued on that diagonal with its prescribed signs. The constant restriction uses the same combination of trace polynomials of degree $m=6+\ell$. For this family **an extension through order five exists if and only if both primitive octic coefficients vanish**. Under exchange symmetry these two coefficients are equal.

Indeed restrict first to the two primary fields and $B_{0,2}$ alone. No discarded constant is ever contracted. The [octic test](../octic/) gives the necessary condition on each factor separately. For sufficiency use the six primitive disks just constructed and the following decompositions in the invariant ring.

* At degree six all invariants are cubics in the two quadratic forms. Use [the primary top generator](../top.md).
* At degree eight the permitted products are quartic in the two quadratics. Split each into degrees two and six.
* At degree ten every monomial is a product of five quadratics or one quadratic times a primitive octic. Both split into degrees two and eight. The latter uses the octic as one factor of a degree-ten invariant, without turning on a primitive level-two disk.
* In any higher decomposable monomial split off a factor of least degree. The remaining degree is at least half the total, hence at least six. The only indecomposables at these degrees are the six rows above on each factor.

For every such split into two positive degrees with the second at least six use the [explicit marked generator](../descent.md#an-explicit-primitive) after setting $\phi=0$. It has no contractible closed flag. Even when a primitive with the same constant is already present, the generator adds its prescribed first disk, and terms with two copies of the odd constant vanish. The primary top generator also preserves the new first disks since they have no contractible closed site. The [finite-colour bound and relative lifting theorem](../descendants.md#after-integration) then give the full descendant solution. They allow a coefficientwise choice over all the diagonals. This criterion is for the specified local equation and one-disk prescription. It does not impose the same condition on theories with additional propagating fields.

Every homogeneous invariant colour polynomial used here can in fact be realized by a linear combination of orthogonal traces. To see this, let $V_i$ be the adjoint of factor $i$. Write $\psi^d V_i$ for the virtual representation with character $g\mapsto\operatorname{Tr}_{V_i}(g^d)$. For $d=0$ take $\dim V_i$ copies of the trivial representation. For $d>0$ Newton's identities express the power sum in the elementary symmetric functions, hence in the characters of exterior powers of $V_i$. Exterior powers and tensor products preserve the orthogonal forms, so these are finite integral combinations of orthogonal traces.

For a monomial with degrees $n_j$ on factors $i_j$, $1\le j\le k$, let $m$ be their sum. Let $X$ act in each indicated representation and denote its components by $X_i$. Finite differences give
$$
 \prod_{j=1}^k \operatorname{Tr}_{V_{i_j}}(X_{i_j}^{n_j})
  =\frac1{m!}
   \sum_{\substack{0\le d_j\le n_j,\ 1\le j\le k\\
                     \mathrm{finite\ differences}}}
    \left(\prod_{j=1}^k(-1)^{n_j-d_j}\binom{n_j}{d_j}\right)
    \operatorname{Tr}_{\bigotimes_{j=1}^k\psi^{d_j}V_{i_j}}(X^m).
$$
Expand the character at $\exp(tX)$. It is the product of the characters at $\exp(t d_j X_{i_j})$. The difference in $d_j$ kills each power below $n_j$ and gives $n_j!$ at that power. At total power $m$ only the indicated monomial remains. This gives existence of the trace prescription, with no assertion that different choices stay independent after evaluation on odd jets.

The [replay](check.py) tests the eight traces, the equivariant identity in the free graded cyclic algebra through degree eight, the top coefficients of all the displayed disks, the bounds for all 63 nonempty subsets and the finite differences of the basic degrees. Run <code>python3 -IB check.py | cmp - check.log</code> here with the [parent dependencies](../README.md#replay).
