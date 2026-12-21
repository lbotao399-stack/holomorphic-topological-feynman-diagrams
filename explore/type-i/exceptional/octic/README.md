# Which exceptional octic disks survive?

Keep the [exceptional primary vertices](../README.md#order-two) in the flat fivefold heat equation. Turn on the constant odd rank-five descendant $B_{0,2}$ of length $-5$, retaining the [closed-coefficient-first sign](../descent.md#the-ordered-disk-and-its-transgression). Write $T$ for the symmetric polarization of an invariant degree-eight polynomial, with unchanged diagonal value. With $A$ the odd gauge field and $d$ holomorphic differentiation, prescribe the pure gauge part of its first disk to be
$$
        \frac1{86400}\int B_{0,2}\,T(A,(dA)^5,A^2,A^2),
        \qquad A^2=\tfrac12[A,A].
$$
The five one-forms are wedged in coefficient order. Gauge jets may be undifferentiated.

On factor $i=1,2$ write $P_8(X_i)=\operatorname{Tr}_{\rm ad}((\operatorname{ad}X_i)^8)$ and $a_i=B_i(X_i,X_i)/2$ for $B_i=\operatorname{Tr}_{\rm ad}/30$. The [reflection test](index.md#the-two-invariants) gives the unique decomposition
$$
       T(X^8)=c_1P_8(X_1)+c_2P_8(X_2)
                  +\sum_{\substack{0\le j\le4\\\text{quadratic products}}}
                    d_j a_1^j a_2^{4-j}.
$$

* Every such first disk admits a second-order correction.
* **An extension through order three exists precisely when $c_1=c_2=0$.** In that case the [two-parameter transgression](../descent.md#an-explicit-primitive) extends the disk through order five and through any higher order solved on the primaries. Each product splits into invariants of degrees two and six.
* In the exchange-even problem $c_1=c_2$, $d_j=d_{4-j}$. The allowed space has dimension three out of four. Without exchange it has dimension five out of seven. These are dimensions of the colour polynomials. All the allowed disks here are integrated marked variations.

## Measuring the two coefficients

Use two disjoint rotation triples in one chosen factor. Put the first triple on $r$ of six nonconstant gauge waves and use the two brackets on the remaining four constant waves as in [the ten-wave test](waves.md). The polarized disk readings for $r=1,3$ are
$$
                  \frac{c_i}{8}+\frac{d}{252},
                  \qquad
                  \frac{c_i}{8}+\frac{d}{420},
$$
where $d$ multiplies $a_i^4$. Twenty times the second minus twelve times the first gives $c_i$. For triples in opposite factors the mixed adjoint tensor product instead gives $50,36$. For the [heterotic index colours](index.md) the extracted coefficient on either factor is the weight-four Eisenstein series $E_4$.

## Why the obstruction survives

1. The [first-order comparison](review.md) uses the degree-fifteen gauge cocycle. Fifteen rotations evaluate the descent to $315/16$. Extra mixed first-order vertices at fixed pure gauge disk give only exact changes. The [unrestricted comparison](unrestricted.md) gives zero cohomology in lengths $7,12,13$ at weight ten. This gives existence and independence of the lower choices. At weight fifteen and length fifteen exactly one pure positive line remains per factor.
2. In [two conserved probes](primitive.md#two-conserved-probes) take fifteen open waves on that factor. Quotient by the entries of the three colour brackets. A leading boundary vanishes there. Every surviving graph has the [same colour](colour.md), denoted by $W$. For unit primitive coefficient the four theta graphs give $(35/3,7/24)W$. Every possible inserted wheel has scalar row $(-38900736000,72576000)$. The first probe plus 536 times the second eliminates this wheel and gives $168W$. An [independent exterior-algebra calculation](review.md#independent-replay) reverses the marked endpoint.
3. [Direct insertion](insertion.md) gives the two-row twelve-gauge coefficient $-1/72576000$ in the previous colour units. The wheel adds $(469/3,-7/24)W$. The sum $(168,0)W$ has the required zero when the first wave has zero momentum.
4. The [normalized colour projection](colour.md#root-evaluation) gives $240(1-\mathrm i)$, with $\mathrm i^2=-1$. The projected residual on factor $i$ is therefore
$$
                  \boxed{40320(1-\mathrm i)c_i}.
$$
   The colour vanishes at every ordinary commuting triple. Taking the radical of the bracket ideal would erase the obstruction.

This calculation concerns the indicated disk and field content. It also tests any lift whose restriction is that disk with no other active modes, by [restriction of the closed complex](../descendants.md). The string order in the equation differs from the Fourier level of the index and from the loop count of a single graph.

Run `./replay.sh` with the [parent dependencies](../README.md#replay).
