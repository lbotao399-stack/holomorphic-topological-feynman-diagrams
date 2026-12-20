# The exchange quintic and the flux seen at the wall

Use the [primary disks](disk.md) with the
[normal boundary values](normal.md#changing-the-boundary-values).
There is just one propagator between the two disks here. Its
symmetric heat part vanishes at coincident points in the normal
direction, since $h(0)=0$. Pullback of the other component
annihilates $dy$. The added constant survives.

## Two ordered disks

Use $x$ for a colour eigenvalue of the target and $y$ for a
colour eigenvalue of the source in the **invariant polynomial**.
In this calculation $y$ is a formal eigenvalue, and the separation
will be written out. For source arity $r$ the target uses the
disk $J_{4-r}$. Their coefficients multiply to $q d_4$ by
[the mixed equation](disk.md#absolute-scale-in-d8-units). Under
single-disk transgression, the ordered exchange before its
normal factor is
$$
 \frac{q d_4}{5!}(-1)^{4-r}\binom5r x^{5-r}y^r,
 \qquad 1\le r\le4 .
$$
Indeed in the product of $J_{4-r}$ and $\Phi_r$ the complementary
directions give all permutations of the four-index volume.
Moving the $r$ polyvector generators of the first factor past
the $r$ odd derivatives of the second gives $(-1)^r$.
The coefficient of the ordered derivative tensor is therefore
$(-1)^{4-r}/((5-r)!\,r!)$. An integration by parts moves the
undifferentiated field between the traces. The sign of the
integration by parts cancels the alternating slot sign, while
second derivatives vanish against the volume. Equivalently, on
five conserving waves one may omit any one momentum from the
determinant with its alternating sign. Cyclicity then gives the
ordinary symmetric polarization within each trace. This explains
why the two factors are ordinary powers in the invariant
polynomial. [All four ordered products](current.py) are checked
with the noncommuting matrix words.

For one wall multiply by $\sigma_r/2$, sum over both colour
labels and divide by two for the exchange symmetry. Including
the top background with single-trace wall level $\nu_*$ gives
$$
 \boxed{\displaystyle
 \frac{q d_4}{2\cdot5!}
 \left(2\nu_*\operatorname{tr}X^5
 -5\sigma_1\operatorname{tr}X\,\operatorname{tr}X^4
 +10\sigma_2\operatorname{tr}X^2\operatorname{tr}X^3\right).}
$$
The parameters refer to the first two source arities, with
$\sigma_3=-\sigma_2$ and $\sigma_4=-\sigma_1$.
The single-trace coupling is kept independent of this choice.

## The level condition

Let $n_{\rm L}$ and $n_{\rm R}=n_{\rm L}+N$ be the two bulk
fluxes. The [seven explicit differentials](README.md#cancellation-on-the-wall)
remove all but
$$
 \frac{4\sigma_1}{1152}
 \left(\frac{n_{\rm L}+n_{\rm R}}{2}-\nu_*\right)
 \mathcal T_{44}
$$
in the equation with common factor $-1/(1024\pi^8)$ removed.
For $N\ge2$ put $x=\operatorname{diag}(1,0,\ldots)$ and
$y=\operatorname{diag}(0,1,0,\ldots)$ on the two opposite
momentum bases of the [commuting cycle](../roots/cartan.md).
There are two assignments of the two nonzero eigenvalue labels,
each of weight $(4!)^2$. Thus $\mathcal T_{44}=1152$ on this
cycle. Exact densities vanish there. It follows that for
$\sigma_1\ne0$ cancellation in this family is equivalent to
$$
 \boxed{\nu_*=\tfrac12(n_{\rm L}+n_{\rm R}).}
$$
For $\sigma_1=0$ the level is unconstrained at this order.
At $N=1$ the eighth exterior power of four first derivatives
vanishes. The conclusion assumes the [wall currents and jump](disk.md),
a full trace propagator and the displayed quintic with no other
wall contribution to this test. In particular a point value of a
discontinuous field has not been assigned by distributional
multiplication.

Adding the [one-primary scalar equation](mixed.md#necessity-of-the-mean-and-uniqueness)
determines the mean also for $\sigma_1=0$ and $N=1$.

## Separated stacks

Consider the normal Green function on tangentially harmonic data,
or the zero tangential Laplacian symbol. For nonzero separation
take the lower cutoff to zero and the upper cutoff to infinity.
The integrated normal derivative gives half the sign of the
target coordinate minus the source coordinate. Equivalently
this is the integral of $-k_t'$ over the positive time axis.
For the choice $\sigma_1=\sigma_2=1$, the first two arities
propagate to the right and the last two to the left with negative
sign. This is a specified polarization on the line.

For a left eigenvalue $x$ and a right eigenvalue $y$ the target
on the left receives only $r=3,4$, both with sign $-1$.
The reverse assignment gives the same answer, cancelling the
symmetry factor. The left source also raises the background
rank at the right by one. In units $q d_4/(2\cdot5!)$ their
cross term is
$$
 2(10x^2 y^3-5xy^4)+2y^5
 =2(y^5-5xy^4+10x^2y^3).
$$
Half the difference between the two orderings is
$$
 (y^5-5xy^4+10x^2y^3)-(x^5-5yx^4+10y^2x^3)=(y-x)^5.
$$
These are the ordered cross term and the ordering sign of the
[Ramond–Ramond phase](../roots/phase.md#the-two-lifts-of-the-cross-term).
In particular for trivial incoming flux, summing the self terms
at the mean levels and these mixed terms gives the
[transitive solution](../roots/stacks.md#several-gauge-blocks).
In that sum count the increase of rank at each later stack
only once, as the $2y^5$ term above. For a coincident stack
at $n_{\rm L}=0$ the same polarization gives the full
[unitary polynomial](../roots/README.md) and the local marked
closed term vanishes.

The phase calculation uses the polarization retaining
$G_0,G_2,G_4$ of [Diaconescu–Moore–Witten](https://arxiv.org/abs/hep-th/0005090).
The agreement here is at the level of the flat gauge polynomial
and the chosen lift. The wall Green function, the supersymmetric
completion, gravitational terms and the global flux lattice are
distinct issues. The separated calculation concerns the harmonic
exchange. A strictly shrinking heat cutoff at fixed nonzero
separation gives no such heat contribution.
