# Positive transport primitives at nine and eight constants

Use the notation and polarization of
[positive.md](../ten/positive.md).
Take $s=9,8$ explicit constant forms, so that $p=13-s=4,5$
commuting normal fields $W$ remain. There are $e$ extra linear
labels, $k$ plane Hamiltonians and $g$ mixed linear labels, with
$g\le e$, $e+k\le2$. Work on the associated graded stabilizer
test. Use the ordinary normal transport differential $d_0$ and the
same plane and normal determinant exponents $p+k,s$ as in the
ten-constant calculation with the changed number of fields.

Suppose $B$ is an invariant polynomial on $4-e-k$ positive
vertical vectors and $p$ unrestricted $W$, of order at least two
in each Hamiltonian momentum, with $d_0B$ positive on every $W$.
There exists a polynomial with all the same conditions and the
same differential for which
$$
                  \iota_bB=0,\qquad\kappa_bB=0
                    \quad\text{for all }b\in K.
$$
Here $K$ is the normal three-space, $\iota_b$ inserts a constant
$W=b$ with all multiplicities, and $\kappa_b W=[b,X]$.
In particular the primitive vanishes if $e+k=2$. The result
does not assume a transport vanishing theorem.

## Diagonal insertions

Use $[\iota_b^r,d_0]=r\kappa_b\iota_b^{r-1}$, with the same
$b$ in every position. Set $H_r(b)=\iota_b^r B$. This vanishes
for $r>p-2-e$. Indeed there are then at most five moving labels.
If the normal momenta span, each plane row modulo shear has at
most one coordinate. This excludes the compulsory second row of
the plane determinant. With fewer than four normal momenta the
balanced normal rows cannot span. Their least required part is at
least $s-g>0$ even after taking all dual polarizations into account.
One may lift before divergence for this weight computation by
ordinary reductive projection.

Descend from $r=p-2-e$ to $r=1$. Once $H_{r+1}=0$, polarization
makes $H_r$ positive on every remaining $W$. Further,
$$
             0=\iota_b^{r+1}d_0B
                 =d_0 H_{r+1}+(r+1)\kappa_b H_r .
$$
The moving normal waves number $n=p+4-e-k-r$, and the number of
markers is $q=p-r\ge2+e$. We first prove the existence of a
positive invariant $R(b)$ on exactly these normal waves with
$q+1$ markers, homogeneous of degree $r-1$ in $b$, satisfying
$$
                      r\kappa_bR(b)=H_r(b).                    \tag{1}
$$
The construction will also lift $R$ through the $r-1$ insertions.

## Polynomial marker complex

Let $T$ be the $n$-dimensional marker space. Use the complex with
decreasing exterior degree $j$,
$$
 C_j=\Lambda^jT\otimes\operatorname{Sym}^{p-j}K^*,
 \qquad C_j\xrightarrow{\kappa_b} C_{j-1},\qquad 0\le j\le p.
$$
Coefficients are polynomials on the balanced normal incidence
$z_i(u_i)=0$, multilinear in the wave polarizations $u_i$.
As in the ten-constant proof, all slots start exterior and a
marker replaces a vector by a commuting $W$. Contraction uses
the row $(z_i(b))_i$, so never differentiates a coefficient.
Keep all labels ordered until the final symmetry projection.

We have $n\le p+3$. Only if $n=p+3$ add the incoming line at
$j=p+1$ given by contracting the $n$-marker volume by all
three normal rows. Include its determinant character. This case
requires $r=1$ and $e=k=0$. The line is necessary because the
generic kernel in degree $p$ is then one-dimensional.

First ignore positivity on the normal waves. Set any $a$ specified
wave momenta to zero, retaining their free polarizations and their
marker positions. We claim exactness in degrees $j\ge q+a$,
including the added line when present. Ignore a vacuous range.
The Hamiltonian degrees are independent spectators here, since
a remaining normal wave can absorb the plane balance. Only
$d=n-a\ge2$ remaining normal waves matter, as high normal
momentum degree kills the others.

On a fibre of normal rank $l$, split off the $l$ independent
marker directions. The homotopy given by creation times
differentiation in the corresponding $l$ coordinates of $b$
contracts every summand of positive joint degree in those
coordinates and markers. The unaugmented fibre homology in
degree $j$ is therefore
$$
 \Lambda^j\ker Z\otimes
       \operatorname{Sym}^{p-j}(K^*/\operatorname{im} Z),
 \qquad Z:T\longrightarrow K^*,\quad Z_i=z_i .
$$
At rank three the incoming line removes the possible top kernel.
If $d<4$, the generic rank is $d-1$ and $\dim\ker Z=a+1<q+a$.
Thus the asserted degrees are generically exact in every case.

To check polynomial exactness use the depth criterion for the
truncated free complex ending in $C_{q+a-1}$.
For $q+a\le j\le p$ a rank drop of the outgoing matrix at $j$
requires
$$
                         l\le2,\qquad l\le n-j .
$$
Indeed both adjacent ranks can only decrease, and a drop of
either forces fibre homology. The incidence on $d$ balanced
waves is a Cohen–Macaulay domain by the complete intersection
count in [shear.md](../normal/shear.md). For $1\le l\le2$, the rank stratum
has codimension at least $d-1-l$. With $v$ additional zero
columns the lower bound is
$$
         2v+(3-l)\max(0,d-v-1-l)\ge d-1-l .
$$
The all-zero stratum has codimension $3(d-1)-d\ge d-1$.
Consequently the outgoing rank-drop locus has codimension
at least
$$
           d-1-(n-j)=j-a-1\ge j-(q+a)+1 .
$$
The last number is the required grade at this arrow.
For the added line the rank can drop only at $l\le2$,
of codimension at least $n-a-3=p-a\ge3-a$, as required
at $j=p+1$ when $q=p-1$. This proves the claim by the
Buchsbaum–Eisenbud exactness criterion, followed by taking the
multilinear and homogeneous parts.

## Restoring positivity and shear

Resolve positivity by the alternating restrictions to $a$ zero
normal-wave momenta, including both plane and normal components
in each such restriction. The differential $\kappa_b$ commutes
with restriction. On the double complex the total degree is
$j-a$. By the preceding calculation every contribution to degree
at least $q$ vanishes on taking marker homology first. Taking
restriction cohomology first gives the desired exactness in all
degrees at least $q$ with positivity imposed.

Here and in restoring a slot below, the exactness of the
restriction resolution is the high-degree comparison of
[extension.md](../normal/extension.md), section “Positive divergence resolution
for the shear”. Off the joint normal zero eliminate a wave with
nonzero normal momentum and use independent slots. For $d$
remaining waves the support at the joint zero has normal degree
at most $2d+3$. At $C_j$ the normal momentum degree is
$3s+n+p-j-g$ including the passive zero-wave polarizations.
The added line has degree $3(s-1)+n$. These exceed the bounds,
also on all restrictions. The Hamiltonian order ideals introduce
no normal shift.

To pass to shear invariants use the positive divergence
resolution and filter the Hamiltonian momentum ideals by
Taylor degree. For two Hamiltonians the same argument uses both
plane blocks, which have no normal shift. On the associated graded
the Hamiltonian momenta are independent spectators. The moving
scalar polynomials are stable under the full linear group on
the five momentum coordinates. In the scalar shear complex let
$\mu_3$ be the least normal weight and $\lambda_1$ the largest
plane weight, including shear cochain letters. For the required
block types
$$
            \mu_3\ge s-g,\qquad \lambda_1\le p+k+g.
$$
The $b$-polarizations are dual normal indices, just as the $u_i$.
Every divergence relation removes one normal momentum and one
dual index together. On the added line the bounds are $s-1,p$.
In all cases $\mu_3\ge\lambda_1-1$ since
$s-p-k-2g\ge-1$. After the shift $(4,3,2,1,0)$ there can be
no strict inversion between the normal and plane blocks.
Kostant's shuffle calculation in [extension.md](../normal/extension.md) therefore
excludes every positive shear degree. A tie cannot contribute.
The resolution and Hamiltonian filtration preserve the vanishing.

For clarity, the needed invariant lifting follows by descending
from the uppermost term of the exact marker complex. The kernel
at that term is zero. Each successive kernel is the quotient of
the previous term by its kernel, so the long exact shear sequence
kills positive shear cohomology there and gives surjectivity on
invariants. Take the required block types throughout by reductive
projection. This proves (1) on invariant positive coefficients.

## Restoring the inserted fields

Polarize the $r-1$ copies of $b$ in $R(b)$. Restore one at a
time as an unrestricted $W$ while retaining positivity on every
original moving label. The restriction to the new zero momentum
is surjective, with kernel imposing positivity on this new label.
This is the same restriction comparison, applied to one slot.
The kernel has vanishing positive shear cohomology by the same
weights, so each lift can be taken invariant.
Use the symmetric polarization normalized to recover $R$ on the
diagonal, and divide its lifted evaluation by $(r-1)!$.
After projecting the $W$ symmetry the resulting cochain $S$
obeys
$$
         \iota_b^{r-1}S=R(b),\qquad \iota_b^r S=0 .
$$
Indeed all $r-1$ insertions must hit the restored positions.
For $r=1$ simply take $S=R$. Now $B-d_0S$ has unchanged
differential, and
$$
          \iota_b^r(B-d_0S)=H_r-r\kappa_b R=0 .
$$
All higher insertions remain zero. Descending to $r=1$ proves
positivity. The original first commutator then gives
$\kappa_b B=0$ for all $b$.

Finally when $e+k=2$, the primitive has $p+2$ normal waves.
The joint kernel of the three marker contractions on the spanning
open is $\Lambda^p$ of a space of dimension $p-1$, hence zero.
Polynomiality on the incidence gives the asserted vanishing.
The [ordinary normal transport calculation](transport.md) supplies the
initial unrestricted primitive at nine constants. At eight constants
this argument requires a separate transport calculation.
