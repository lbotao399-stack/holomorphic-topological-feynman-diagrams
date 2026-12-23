# Two vectors in sheaf degree zero

At determinant nine let $M=\mathcal H^{17}$ be the gauge cohomology sheaf with canonical twist. In the physical permutation sign the relative second transport cohomology on $H^0(M)$ vanishes. This includes the torsion at the six roots.

## The restriction complex

Use [quadratic presentation](quadratic-presentation.md) and [the third-bracket test](third-bracket.md). Take the linear-equivariant parts at the stated determinant of
$$
 M\longrightarrow\operatorname{Hom}(L_2,M)
  \longrightarrow\operatorname{Hom}(K_2,M)
  \longrightarrow\operatorname{Hom}(K_3,M).                       \tag{1}
$$
Here $L_2$ denotes divergence-free homogeneous quadratics. The $K_j$ are the kernels of alternating bracketing, and the arrows take alternating point action. Their squares vanish by the Lie identity. Each term uses the indicated spatial weight of $M$. The restriction computes relative transport in degrees zero through two. This applies also to the graded passive factors below, with linear projections taken only on passive tensors.

These four terms intertwine the [signed permutation action](descent.md#lifting-the-transport-equation-on-the-gauge-page). Indeed a cochain on the indicated quadratic restriction extends equivariantly in the linear spatial group to an alternating cochain supported on quadratic slots. Its relative differential commutes with permutation before restriction. A change of eliminated spinor momentum differentiating any vector input on restriction to quadratics would use a lower jet of the cochain or its differential, zero by relativity and translation invariance. The bracket terms on restriction of the differential vanish on the specified kernels, so higher slots introduced by permutation do not enter.

Let $\Gamma$ be this finite rotation group. To take the sign component throughout, push (1) to the quotient curve by $\Gamma$ and take its sign summand. Finite pushforward and finite group projection are exact and compute the corresponding summand of each sheaf cohomology. Thus on a skyscraper orbit it suffices to keep the sign of the stabilizer of one point. We use the same argument on sheaves supported on infinitesimal neighborhoods.

## The local calculation

Apply the [open degree filtration](axis-local.md#the-local-subcomplex) with $s,r$ closed two- and four-form currents. Denote the open letter count by $q=17-2s-4r$. On the associated calculation the full current jets remain, with nonlinear action only on those jets. The remaining factors have total size $q+\ell$. As in [the local section calculation](sections.md#the-local-factors), either they are exterior words of lengths two through five, with $\ell=0$, or they have in addition the hook
$$
                (\ell+1,1^{n-1}),\qquad 1\le n\le5
$$
from $n$ active singletons. Use its embedding into a horizontal strip of length $\ell+1$ times an exterior column of length $n-1$. In the entire calculation an $\ell=0$ hook may simply be treated as one exterior column with no additional strip. Multiplicity spaces over the local ring are passive. The filtered comparison gives the actual tensor of all currents at each open degree. In particular the [joint stabilizer bound](stabilizer.md) applies for $s>0,r\le2$ and for $s>0,r=3$ without the strip.

We use the scalar test of [separated transport](local.md#separated-transport) also at $Q=17$. The upper bound on scalar spinor order is still eight. With one kind of current $17+8<45$, and with both kinds the required plane weight $d-a\ge18-17+2r$ is strictly larger than $2r-2$. This disposes of degree zero on all passive factors.

### One or three open letters at a root

At $q=1$ all singleton terms are absent in the sign component. At $q=3$ the same holds for all $\ell>0$. To see this, work in the [root frame](axis-local.md#choosing-a-frame) and use the projection to exterior first-jet words of [the local lattice](lattice.md#from-the-open-calculation-to-principal-parts). The differential on open words is
$$
            (H-2tX)\cdot\partial_P ,
$$
where $X$ is creation in the active singleton direction, $H$ joins the fresh direction to an old word, $t$ is the parameter and $P$ the active momentum. Filter by path count $p$ plus momentum order. The first calculation is the Koszul differential $-2t\delta$, $\delta=X\cdot\partial_P$. Positive total degree on this axis gives $\ker\delta$ modulo $t$, with the [hook condition](local.md#local-calculation). The next arrow on it is induced by $H\cdot\partial_P$. It anticommutes with $\delta$ by the coefficient of $t$ in the square-zero identity.

Use a quarter turn in an equal-sign pair of the four axes **avoiding the eliminated slot**. It preserves $P$ and fixes both eigenlines of this axis. The induced rotations on the self-dual and anti-self-dual three-spaces are quarter turns about the corresponding axes. The active singleton label and the even doubleton label are fixed in the second rotation. At the root the first rotation acts on the indicated torsion quotient by the torus weight $2p-18$, including the twist. Indeed the two eigenvalues on the binary plane are $\exp(\pm\mathrm i\pi/4)$, and the coefficient is reduced modulo the local parameter at this page. Thus the scalar multiplier is $\exp(\pm\mathrm i(p-9)\pi/2)$. At $p=1$ it is one, at $p=2$ it is $\pm\mathrm i$, neither giving the required transposition sign. This eliminates the singleton at $q=1$ and the singleton times one doubleton at $q=3$.

For three singletons and $\ell>0$ the next arrow is injective. Its source is the single irreducible $(\ell+1,1,1)$. In a spatial basis its highest vector is $P_1^\ell X_1X_2X_3$, with $X_j$ the singleton in direction $j$. On applying the arrow, the coefficient of the doubleton in directions $1,2$ times $X_1 X_3$ is $\pm\ell P_1^{\ell-1}$ by the [unit join](lattice.md#colour-coefficients). No other join supplies it. The result is $\delta$-closed and nonzero modulo $t$. Hence the entire source dies. There are no other positive-momentum positions at $q=3$. The calculation takes place on the filtration before choosing any splitting of torsion extensions.

In particular $r=3,s=1,2$ with $q=3,1$ have no additional strip in the sign component. The case $r=4,s=0$ is excluded by $q=1$.

### No two-form current

Assume $s=0$. If there are $N$ unrestricted momentum strips from $r$ four-form potentials and a possible passive strip, then before those strips the first $5-N$ rows at $j=1,2$ quadratics require
$$
                 9(5-N)\le17-N+2j .
$$
When $N\le3$, equality is possible only at $N=3,j=2$. But a four-form potential has height three and loses at least one box outside the first two rows. This excludes equality. Thus only $r=3$ with a passive strip needs further attention.

Here $q=5$. Besides the passive strip there are at most two exterior columns, counting the column of size $n-1$ if present. Convert all three four-forms to unrestricted divergence-free vectors by the volume. Test the four independent momenta of the passive strip and the three vectors on a frame with the fourth row omitted. Call direction four the missing direction. The determinant exponent is six. For either one or two inserted quadratics, their total missing charge, meaning the number of lower labels four minus the number of outputs four, must be at least $6-2=4$. This proves vanishing for one insertion. For two insertions only fields $(z^4)^2 e_i$ can contribute, with $i\ne4$.

For this last test replace the two exterior columns by their complementary exterior powers of vector arguments. This removes two determinant powers. If there were fewer than two columns the charge condition would already be impossible. At residual determinant exponent four every polarization and auxiliary vector must be horizontal, where horizontal now means a label other than four. Take $Y=(z^4)^2 e_j$ and $Z=(z^4)^2e_k$ with distinct horizontal $j,k$. Among the two remaining horizontal labels choose $i$ on an active vector row and denote the last label by $u$. The three fields
$$
            X=z^i z^u e_u-\tfrac12(z^i)^2e_i,\qquad Y,\qquad Z
$$
commute. Thus the outgoing equation on $K_3$ gives the [commuting triple test](../seven-transport/five.md#the-two-contractions).

For clarity, complete the frame by a fixed fourth row. In $\mathcal L_Y G(Z,X)$ a Hessian on row $j$ changes that row by a multiple of $e^4$ and leaves both lower labels of $X$ unchanged. All vector labels have zero fourth component, so no correction survives. If $j$ is passive that Hessian is absent. Thus the missing charge is insufficient, and the same holds on interchanging $Y,Z$. In $\mathcal L_X G(Y,Z)$ neither inserted field changes. Let $\mu_i$ be four plus the number of vector labels $i$ including auxiliary vectors. The [triangular Hessian](../eleven-six/#a-quadratic-with-triangular-action) has diagonal
$$
        -\tfrac12\mu_i(\mu_i-1)-\mathbf1_{\{f_i=u\}}\mu_i
$$
with $f_i$ the active polarization. If the $u$ row is passive its mixed Hessian is absent, which does not change this diagonal. Every other entry reduces the number of labels $i$. Induction gives $G(Y,Z)=0$ on the independent frame and hence everywhere. This uses only the bracket-kernel restrictions, since all the tests commute.

## Global sections

Let $\mathscr C^j$ denote the four terms in (1) after the sign projection on the quotient curve. The [fourth-trace argument](fourth-trace.md#application-at-two-vectors) also covers every case with $r\ge3$ independently of the root signs and the frame Hessian. The preceding computation gives sheaf exactness in degrees zero, one and two. All complexes here are coherent at the fixed determinant. Indeed the local calculation on the associated factors gives exactness first in each spatial multiplicity, and the finite open-degree filtration gives it on the full complex. Consequently the degree-two cohomology of the global sections embeds into
$$
       \ker\big(H^1(\mathscr C^0)\longrightarrow H^1(\mathscr C^1)\big).
$$
This is the connecting homomorphism for $0\to\mathscr C^0\to\mathscr C^1\to\ker(\mathscr C^2\to\mathscr C^3)\to0$.

The displayed kernel is the scalar transport-invariant part of $H^1(\mathcal H^{17})$ on the sign component. In the [odd lattice](lattice-odd.md#the-only-additional-relation) both scalar and one-quadratic restrictions have no extra kernel at all. In fact the only difference occurs at four positive two-forms and passive width two, excluded already by the one-quadratic count. Thus at a first nonzero current count an invariant would lift to an invariant on the full separated current tensor. This is zero by the same $Q=17$ scalar test. This proves the claimed global vanishing.
