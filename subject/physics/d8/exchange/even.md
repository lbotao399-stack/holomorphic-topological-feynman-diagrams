# Closed cubic behind the dimension restriction

Consider the same algebra of primary insertions in even holomorphic
dimension $H=2m>0$, with one normal and one tangential real
direction. This is an extension of the local algebra. The type IIA
interpretation used [for the D8](README.md) is at $H=4$.

On a diagonal input of colour $i$ and with an auxiliary scalar
$z_i$ multiply the $H$ ordered factors
$$
 \prod_{\ell=1}^H(z_i\eta_\ell-\partial_\ell c_i).
$$
The ordered product has even parity. The power $r$ of $z_i$ is
the polyvector degree at the closed cubic. It corresponds to
a source with $H-r$ open legs. The power $H$ is the rank
background. Use independent formal scalars for the three slots
even when colour labels coincide.

As in the [unitary calculation](../../../foundations/bv/heat/unitary.md#reduction-to-binary-forms),
take diagonal entries $u_i=(x_i,y_i)$ on opposite momentum bases
and $[u_i,u_j]=x_i y_j-y_i x_j$. For three colour labels put
$\xi=[u_j,u_k]$, $\eta=[u_k,u_i]$, $\zeta=[u_i,u_j]$.
Here $\eta$ without a coordinate label is the binary minor.
Extract the top polyvector from the product of the three
ordered expressions. Translate the odd variables by
$\partial_\ell c_k/z_k$. The last product now supplies all the
polyvectors, with coefficient $z_k^H$. The other two yield first
jets with colour vectors $u_i-z_i u_k/z_k$ and $u_j-z_j u_k/z_k$.
Polarizing gives the determinant
$$
 z_k^H[u_i-z_i u_k/z_k,u_j-z_j u_k/z_k]^H
 =(z_i\xi+z_j\eta+z_k\zeta)^H.
$$
Indeed the opposite momentum blocks form the two-by-two matrix
of these entries with second column negated, tensored with the
$H$-dimensional identity. Its extra sign is $(-1)^H=1$.
The identity extends by polynomiality to $z_k=0$.

Use the two-trace coefficients $w_r$ of the cited calculation.
In the [exchange description](quintic.md), $w_{H-q}=\sigma_q$
for $1\le q\le H$, with $\sigma_{H+1-q}=-\sigma_q$.
The background at mean level gives
$w_H=(n_{\rm L}+n_{\rm R})/N$.
This follows from the same transgression coefficient
$(-1)^q/((H+1-q)!\,q!)$ and antisymmetry of the propagator on
opposite source arities. The mixed disk test also applies with
four replaced by $H$. In particular the product of the closed
cubic coefficient and the three disk coefficients is
$(q_{\rm wall} d_H)^2$, where $q_{\rm wall}$ denotes the flux
jump per colour called $q$ in [the disk calculation](disk.md).
For the term with a rank insertion the same identity follows
from $d_0^2=g q_{\rm wall}$.

For a monomial of powers $r,s,t$ in the three auxiliary
variables the [normal calculation](normal.md#changing-the-boundary-values)
gives the endpoint difference
$$
 \frac{(1+w_r)(1+w_s)(1+w_t)
 -(-1+w_r)(-1+w_s)(-1+w_t)}8
 =\frac{1+w_rw_s+w_sw_t+w_tw_r}{4}.
$$
This also holds with a rank insertion by the derivative of the
background term. Consequently the marked cubic **including the
rank term**, on the commuting cycle, is
$$
 \frac{(q_{\rm wall} d_H)^2}{4}\frac1{6}
 \sum_{\substack{1\le i,j,k\le N\\\mathrm{ordered\ labels}}}
 \ \sum_{\substack{r+s+t=H\\\mathrm{multinomial\ terms}}}
 \frac{H!}{r!s!t!}\xi^r\eta^s\zeta^t
 (1+w_rw_s+w_sw_t+w_tw_r).
$$
It is exactly the polynomial of the residual open equation.
The open heat and tree have the opposite common sign to this
term when $(q_{\rm wall}d_H)^2=(2\pi)^{-2H}$ in the cited
units. At $H=4$ this value follows from the gauge coupling.
For general even $H$ the statement is conditional on the
coefficient. The same first-jet injection used in the cited
calculation upgrades equality on every plane to equality of
integrated cohomology classes.

In particular at $n_{\rm L}=0$ and with all source arities
$1,\ldots,m$ outgoing to the right, the only surviving terms
have $r,s,t<m$. They use **three** sources of arity above $m$.
There are none at $H=2,4$. For $m\ge3$ replace the three powers
by their deficits from $m-1$. The deficits sum to $m-3$, giving
$\binom{m-1}{2}$ ordered channels. At $H=6$ only $(2,2,2)$
survives. All three disks then have four fields, and the
coefficient in the open units on each distinct unordered triple is
$$
 4\frac{6!}{2!^3}=360 .
$$
Thus the first uncancelled term of the open two-trace family is
accounted for by the closed cubic whose three propagators all
select the same side.

[Independent binary products and endpoint tests](dimensions.py)
through $H=14$.
