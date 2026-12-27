# The planar Hamiltonian bracket in eleven-dimensional twisted supergravity

Work at the [strict origin](../README.md#strict-reduction-and-translations) with $\nu=0$, volume $dw\wedge dz\wedge\omega$ and normal volume $\omega$ in three complex directions. On the normal coordinates take the linear field strength
$$
 F=\iota_{Mx}\omega,\qquad
 \partial F=(\operatorname{tr} M)\omega=0,\qquad F\wedge F=0 .
$$
Here $x$ in $Mx$ is the normal position and $M$ is any traceless endomorphism of the three-space. On the plane use Hamiltonian vector fields
$$
 X_P=(\partial_w P)\partial_z-(\partial_z P)\partial_w .
$$
Constants in the Hamiltonian have zero vector field. For exponentials $P,Q$ of planar covectors $p,q$ put $[p,q]=p_wq_z-p_zq_w$. The classical commutator is $[p,q]X_{PQ}$.

The corrected binary operation is the vector output of the action with two vector inputs and all other unvaried inputs equal to the background. Write $F(x)$ for its multiplier on $X_{PQ}$, with scalar argument $x=[p,q]$ as in the [scalar sewing calculation](../rank-four/hodge/#a-nonzero-value-at-every-order). Use the cubic coupling $g$ and [curvature coupling](../README.md#the-fourth-coefficient) $\lambda^3=g\hbar^2/(1024\cdot24^3\pi^{10})$, with canonical sign $+1$. For $d=-\operatorname{tr}M^2/2$ and $V=(\operatorname{tr}M^3)^2$ the action through order three gives
$$
 \boxed{\displaystyle
 F(x)=x+\lambda g d\,x^3+\frac3{10}(\lambda g d)^2x^5
 +(\lambda g)^3\left(\frac3{70}d^3-\frac{323}{675675}V\right)x^7
 \pmod{\lambda^4}.}                                           \tag{1}
$$

For singular $M$ the scalar equations give the Moyal commutator at every order. For invertible $M$ the binary operation fails Jacobi at order three. The five two-loop theta integrals give precisely its compensating term. The [marked integrals](marked.md) fix the coefficient multiplying $(\lambda g)^4x^9$ on this family to
$$
 \frac{d^4}{280}-\frac{6200209}{45831035250}dV .
$$
These two heat coefficients [test the one-shifted affine Yangian](comparison.md). The symmetric projection fails their ratio. The first nonlinear term admits a triangle integral and gives explicit shifts that account for the discrepancy.

## Convergence on plane waves

For $s=\lambda g$ the [full reduced master equation](convergence.md) converges absolutely and locally uniformly in the complex couplings, background parameters and four wave covectors. In particular
$$
 |c_k(d,V)|\le\frac{\max(2|d|,100|V|^{1/3})^k}{(k!)^{2/3}} .
$$
The proof takes absolute values before the graph sum. The [split currents](flow-volume.md), [directed trees](chord-count.md) and [area concentration](area-concentration.md) give order at most $6/5$ in area. Counting [crossings and separators](crossing-volume.md) sharpens the bound to **order at most one**. The [full four-input estimate](wave-packets.md) permits integration against packets with momentum decay $\exp(-b|p|^\nu)$, $b>0$, $\nu>2$. For $V=0$ and $a=\sqrt{6sd}>0$ on the real plane, the sharp common Gaussian widths for absolute convergence are $b>a/(2\sqrt3)$ for the cubic and $b>a/2$ for the separate tree channels. This controls the normalized rank-one 5D interaction as well. Extending the reduced symbols to a simultaneous eleven-dimensional quantization remains open.

For $\sigma_2=24sd\ne0$ and $a^2=\sigma_2/4$ the [Moyal zeros](resonance.md) at $x=i n\pi/a$ move when $\sigma_3^2=-1536s^3V$ is turned on. At fixed $\sigma_2$ the first two fractional displacements have opposite signs. At large harmonic number $n$ the fractional displacement per unit $\sigma_3^2/\sigma_2^3$ is
$$
 \frac38+\frac{3}{16\sqrt n}+O_\eta(n^{-1+\eta})
 \qquad(0<\eta<1/2).
$$
Consequently no nonconstant central Fourier mode of a rational Moyal lattice continues to first order, even if the lattice area varies. This tests the binary bulk action.

The [symmetric single-mode M2 projection](line-spacing.md) alone gives strictly increasing fractional displacements. The ordered Wilson integrals reverse the change in relative spacing at high harmonics. For $\delta_n$ the displacement per unit $\sigma_3^2/\sigma_2^3$ and $\delta_n^{\rm line}$ its symmetric part,
$$
 \lim_{n\to\infty}\frac{n^2}{\log n}
  (\delta_{n+1}^{\rm line}-\delta_n^{\rm line})=\frac14,\qquad
 \lim_{n\to\infty}n^{3/2}(\delta_{n+1}-\delta_n)=-\frac3{32}.
$$
The same two limits hold for the relative spacings at fixed bare Moyal parameter.

Counting one of each opposite pair of nonzero commuting areas $x_*$, with multiplicities, the [inverse power sums](zero-sums.md) determine both triality invariants,
$$
 \sum_{\substack{x_*\\\mathrm{pairs}}}x_*^{-2}=-\frac{\sigma_2}{24},\qquad
 \sum_{\substack{x_*\\\mathrm{pairs}}}x_*^{-6}=
 -\frac{\sigma_2^3}{60480}-\frac{323\sigma_3^2}{345945600}.
$$
At fixed $\sigma_2$ the complete inverse-square sum is constant. Tracking the finite Moyal zeros alone gives a derivative of $1/40$ in the dimensionless coordinate $w=ax$ per unit $\sigma_3^2/\sigma_2^3$. [Additional zeros](escaping.md) supply the difference. For $s,d>0$ and $t=|\det M|/d^{3/2}$ sufficiently small and positive, the nearest zero off the imaginary $w$ axis has $1/3<t|w|<29$. The count at a moving cutoff is fixed by the planar matrix zeros.

## M2 orientations from the diagrams

The [ordered triangle and the cubic](m2-rigidity.md) force the three allowed kinetic coefficients and the pair interaction in a local scalar differential representation with longitudinal modes acting by multiplication. A multiple root of the moment polynomial would produce an uncancelled higher derivative from the diagonal triangle. For positions of weights $h_i,h_j$ the inverse-square coefficient is $2\sigma_3/(h_i h_j)$, as in the [separated-line integral](../../../../line-defects/m2-fusion/separated.md#raising-the-transverse-degree).

## Three M2 orientations on the fused M5 pair

The [charged junction](m2-tripled.md) on $S_{0,1,1}$ intertwines every line mode. For one M2 of each kind the coefficient at oscillator level zero is
$$
 \frac{\epsilon_1 z_1+\epsilon_2 z_2+\epsilon_3 z_3}
 {(z_1-z_2)(z_1-z_3)(z_2-z_3)} .
$$
For any three stack sizes $n_1,n_2,n_3$ with $n_1>0$ and $\epsilon_2/\epsilon_1=d$ a positive integer the first nonzero oscillator level is $\max(0,n_3-dn_1-n_2)$. The [screening kernel](m2-screening.md) gives the same bound and fixes the first state. For generic ratio the [lowest homogeneous wavefunction](m2-minimum.md) in the stated branches is unique up to scale. All the lowering modes annihilate it.

## Two M2 branes ending on an M5

In the [right endpoint representation](m2-endpoint.md), four relative coefficients detect the commutator of transverse and longitudinal exponential modes at **every nonzero complex area** $pq$ for $\sigma_3\ne0$. At a bulk zero the same combination of ordered Wilson integrals is exactly $-2\sigma_3(pq)^2/(15\epsilon_1^3)$. A direct triangle calculation separates the contributions with both probes on one brane from those on different branes.

The [collision coefficient](m2-zeros.md) distinguishes which M5 the pair ends on. Take $0<-\epsilon_2/\epsilon_1<1$ and $t=\epsilon_1pq/2$. All its nonzero zeros lie in the right half-plane, one on the positive real axis and one in each upper strip $n\pi<\operatorname{Im}t<(n+1/2)\pi$ for $n\ge1$, together with their conjugates. The sum of the real parts of the reciprocal zeros is $-\epsilon_2/\epsilon_1$ for $S_{0,0,1}$ and $-\epsilon_3/\epsilon_1$ for $S_{0,1,0}$. The bulk cubic is identical in the two cases.

## Large planar momenta

The [large-area limit](planar-rank.md) of this scalar bracket recovers the **highest power of matrix rank at every order** in the original 5D Chern–Simons cubic after removing its common exponential. For curvature order $k$ on the [real normal family](line_six.md#real-normal-backgrounds) with $d=1$ and $\det M=t/k$ the relative coefficient tends, [locally uniformly in complex $t$](analytic-profile.md), to
$$
 \lim_{k\to\infty}\frac{c_k(1,9t^2/k^2)}{c_k(1,0)}
 =A(2t)
 =1-\frac{t^2}{10}
 +\left(\frac{383723}{1701000}-\frac{130727\pi^2}{5806080}\right)t^4
 \pmod{t^6}.
$$
The fourth coefficient is strictly less than half the square of the second. [Direct endpoint integrals](edge-four.md) reproduce it and fix a strictly negative transcendental combination of two bare six-loop integrals. The [sixth coefficient](edge-six.md) is negative, with between $9\%$ and $47\%$ of its magnitude from the bare six-loop term. The rest comes from insertions on two- and four-loop diagrams. The [limiting series](../../../../five-d-cs-costello/order-six/planar/triangle/entire.md) itself is entire.

At every fixed power of $\sigma_3^2$ the [resummed interaction](edge-support.md) has Fourier support in the classical Moyal interval at fixed $\sigma_2$. Only graphs whose three hard legs admit a planar completion can enter the leading large-degree limit. Combining this with the vertex condition leaves five candidates at four loops and 47 at six.

For the [five-dimensional parameters](triality.md) take real $e\ne0$, determinant $x$ and $m_e(x)=2\sinh(ex/2)/e$. The full [analytic limit](analytic-profile.md) is
$$
 \lim_{x\to+\infty}
 \frac{(J(x)/e)|_{\epsilon_1=t/x}}{m_e(x)}=A(it/2).
$$
Setting $e=0$ first after polynomial cancellation gives $2\sinh(t/2)/t$. The [complex estimate](complex-profile.md) also controls the multiplier and its derivative at imaginary $ax$, including every Moyal zero. The [two-loop limit](large-degree.md) is
$$
 \lim_{x\to+\infty}\frac{[\epsilon_1^2]\,J(x)/e}{x^2m_e(x)}
 =\frac1{160}=\frac1{288}+\frac1{360}.
$$
The [symmetric M2 commutator](line-moments.md) supplies five ninths and the ordered Wilson integrals four ninths. Taking $e\to0$ first gives $1/24$ in the normalized family.

## Testing a positive average of Moyal brackets

At nonzero $\sigma_3$ the rank-one cubic [cannot be a positive average](positive-average.md) of normalized associative translation-invariant phases. In particular on the oscillatory slice at real M2 parameters,
$$
 1+F'(2ix)-2F'(ix)^2=-\frac{323}{2471040}\sigma_3^2x^6\pmod{x^8},
$$
where every such average requires a nonnegative result. In the large-area limit the coefficients through $t^6$ *can* be represented by four positive weights on scales between $\epsilon_2$ and $-\epsilon_3$. Four is minimal. The bare four-loop contribution forces the slopes beyond $1/\sqrt{10}$ in magnitude somewhere in the distribution. The bare six-loop contribution changes the sign of the required moment determinant from negative to positive.

## Separating the loop orders with real wave packets

At the critical Gaussian width with quartic damping, [two real probes](packet-probe.md) of the same cubic agree at two and four loops. For fixed real $e\ne0$ and $\epsilon_1=t/R$ at large area scale $R$, their normalized limits satisfy
$$
 \frac{P_{D_1}(-t^2/16)}{P_{D_0}(-t^2/16)}
 =1+\frac{6L_3}{4096}t^6\pmod{t^8}.
$$
The six-loop coefficient in the second response is $5/4$ times the first. In the logarithm of the second response both the fourth and sixth coefficients in $t$ are positive. Omitting the bare contact at the respective order makes each negative. The [Laguerre calculation](packet-probe.md#selecting-any-even-loop-order) gives a real test canceling every order below a selected even loop number.

## Strict symmetries and polynomial probes

For a polynomial Hamiltonian $H$ the [cyclic left-nested bracket](symmetry.md) satisfies
$$
 \operatorname{Jac}(w^3,z^6,H)=
 \frac{31008}{715}(\lambda g)^3V\,\partial_w^5\partial_z^2 H .
$$
For invertible $M$ at nonzero coupling this reaches every planar mode. Exactly the two translations and three trace-free linear transformations survive as strict infinitesimal symmetries of the binary operation. Its complete strict invariant is $d^3/V$. Even an unrestricted linear change of polynomial labels cannot identify it with the symmetric length-one Yangian projection. The [ordered Wilson relation](interval_all.md) supplies the additional terms.

On two generators a [unique projection mixing symmetric pairs](quadratic-projection.md) reproduces the entire bulk series if all longer symmetric words are set to zero. The four-loop heat value forces a transcendental coefficient multiplying $\sigma_3^3P^{10}$ in this projection. Even arbitrarily long words with algebraic coefficients cannot reproduce the bulk universally.

Under ordinary operator commutation the [actions of $z,z^2,w^7$](closure.md) generate every skew polynomial differential operator annihilating constants for $sV\ne0$. Degree seven is sharp. For $d=0$ the highest derivative orders at two, four and six loops are exactly $7,13,19$. This describes nested transformations, independently of the unknown primitive six-loop integral.

On a real normal family one [polynomial test](contact-modes.md) isolates the bare four-loop contact by cancelling the dressed two-loop contribution. A second value makes the two graph contributions nonzero and opposite. Balanced wave derivatives measure two independent six-loop entries and one eight-loop entry of the full positive-loop sum.

For [real four-wave momenta](real-channels.md) at second order in $V$, the four-loop term divided by the alternating factor is strictly negative at $d=0$. The dressed two-loop term and the binary Jacobiator each have a single zero as the largest pair-sum square varies. On one real family the first zero is algebraic and isolates the four-loop signal. The second is transcendental and gives opposite nonzero two- and four-loop terms. Both zeros persist at small nonzero Moyal deformation. The [first marked four-loop integral](marked-angles.md) reverses the direction of the binary zero relative to the calculation with that soft term omitted. The binary zero moves more than twelve times as fast as the two-loop zero at every real shape.

The [large-area theta moments](ray-theta.md) determine both four-wave channels at order $\sigma_3^4$. On [four real configurations](four-wave-probe.md), a signed sum of Jacobiators cancels through four loops and starts with $60(7L_3-L_1L_2)v^3$. Its sign reverses if only the bare six-loop soft contact is omitted. Three lower coefficients suffice to adjust the weights for exact cancellation at large finite area.

A [four-term subtraction](loop-weights.md) cancels **every** product of two cubic vertices at each scale. It leaves a nonzero four-loop moment at area degree fourteen and a nonzero six-loop moment at large area, independent of the six-loop soft integral. With the tree normalization fixed, a constant multiplier $t$ of the two-loop kernel therefore forces the four- and six-loop multipliers to equal $t^2$ and $t^3$. This fixes the relative graph weights in the scalar equation.

The [six-loop angular bound](ray-six.md) fixes the sign of the leading bare term throughout the real chamber. Six real configurations isolate it from all lower geometric terms at sufficiently large finite area.

## From eleven dimensions to five

Set $s=\lambda g$ and write $c_k$ for the coefficient of $s^kx^{2k+1}$ in $F(x)$. The [fifth-order integrals](fifth.md) give
$$
 c_5=\frac{3d^5}{15400}-\frac{19736083}{1229799445875}d^2V .
$$

At $n=2r$ loops the [normal determinant calculation](reduction.md) removes $3n$ insertions. With $L$ the graph period matrix, the Schwinger and spinor determinants sum to $(\det M)^n(\det L)^3$. This cancels three holomorphic directions. The remaining graphs are precisely the scalar five-dimensional Chern–Simons contacts with four external legs and loop parameter
$$
 \hbar_5^2=-\frac{g^4(\det M)^2\hbar^2}{64\pi^6}.
$$
The [scalar master equation](all-orders.md) has a unique solution at fixed $c_0=1,c_1=d$. One cubic Taylor coefficient of the four-input contact suffices at each order. The [two reduced theta graphs](theta.md) give the coefficient of $d^{k-3}V$ at every $k\ge3$. The [rank-one bulk calculation](triality.md) gives the same series in the symmetric M2 line parameters $\sigma_2=24sd,\ \sigma_3^2=-1536s^3V$. It checks all seven theta coefficients through order nine independently by ribbon phases. The [ordered M2 calculation](endpoint.md) gives the same seven values by adding two endpoint contributions to the symmetric Yangian coefficient. The [two-ghost identity](interval_all.md) proves the equality at all orders in $\sigma_2,\sigma_3$ before projecting the ordered words. The [direct second-order calculation](endpoint-stokes.md) uses the individual endpoint integrals through $\sigma_3^2$.

The [ordered interval trees](path-heat.md) determine the [maximal symmetric length](highest.md) at every power of both parameters. In the classical limit the central Poisson matrix has finite rank $2N$ precisely at positive triangular M2 charges $N=k(k+1)/2$. The [Calogero–Moser calculation](triangular.md) constructs the unique rotation-fixed orbit at each such charge. The [quantum calculation](quantum.md) determines the first correction below maximal length and the linear degree-thirteen line coefficient at $\sigma_3^4$. The [fourth-order Wilson calculation](interval_four.md) determines all terms with two folded cycles and all 44 pairs at four cycles, comprising [two series-parallel](interval_sp.md), [seven tetrahedral](interval_k4.md), [four same-edge](interval_pairs.md) and [31 distinct-edge](interval_distinct.md) pairs. The [three-probe integral](interval_collision.md) gives all six graphs at three cycles with one internal loop. The [two parallel-layer terms](interval_angles.md) at four cycles each contain the period $\pi^2\log 2-7\zeta(3)/6$. A single four-probe tree at three cycles and 49 integrals at four cycles remain to be integrated separately. At area power fifteen the [marked Wilson calculation](line7.md) fixes the two-cycle contribution, two four-cycle pairs and an exact relation between the other intervals and the effective symmetric-pair coefficient.

The [four-loop projections](projections.md) give seven of the nine joint polynomial coordinates at orders six and seven. The [complete unmarked integral](soft_distinct.md) fixes the eighth. In particular, combining the [Moyal term](#quadratic-normal-potential), [two-loop theta terms](theta.md) and four-loop result gives
$$
 \begin{aligned}
 c_6={}&\frac{3d^6}{400400}
 -\frac{13310506579}{12175014514162500}\,d^3 V\\
 &+\left(
 \frac{1269564409782206959376506853}{798918882210190353743381250000}
 -\frac{797704860384712945817527}{4954395385692089745408000000}\pi^2
 \right)V^2 .
 \end{aligned}
$$
Thus the coefficient of $V^2$ at area power thirteen is positive and irrational. The [Wilson interval sum](interval_all.md#the-degree-thirteen-coefficient) accounts for its difference from the rational symmetric line projection. The [marked integral](marked-four.md) fixes the ninth coordinate and gives
$$
 \begin{aligned}
 c_7={}&\frac{3d^7}{14014000}-\frac{97767466371161}{1992051524778239925000}d^4V\\
 &+\left(
 \frac{178354833681247665295712626003051363}{29313682516861043823323349484264453125}
 -\frac{887721272454600733052656331863}{1439998034570336305774854144000000}\pi^2
 \right)dV^2.
 \end{aligned}
$$
At degree fifteen the [ordered Wilson terms](line7.md#the-complete-interval-sum) supply strictly between $70.24$ and $70.25$ percent of the $dV^2$ coefficient. On the real $d=1$ family they have opposite signs at degrees thirteen and fifteen throughout $85\le V\le304$.

At $d=0$ two [six-loop contact coefficients](sixth_contact.md) of the positive-loop sum are fixed in the ratio $26/7$. The determinant of the corresponding four-, six- and eight-loop coefficients is zero. These statements include corrected vertices. They leave the unmarked six-loop integral and $[V^3]c_9$ open.

The [M2 line computation](line_six.md) fixes the linear projection through area power nineteen in two independent recursions. On the real $d=1$ family the two bulk zeros at area power thirteen are transcendental, while the line zeros are algebraic. At a third positive value of $V$ the total Wilson interval correction vanishes and both coefficients are strictly negative.

The [period reduction](soft_core.md) confines the sector quadratic in $V$ to $\mathbb Q+\mathbb Q\pi^2$. [Summing the soft vertices](soft_sites.md) leaves 34 integrands at four loops and [1,972 at six](soft_support.md). The [series-parallel](soft_core.md), [tetrahedral](soft_k4.md), [prism](soft_prism.md), [paired](soft_pairs.md), [double-edge](soft_double.md) and [common-vertex](soft_common.md) contributions cover 109 of 200 choices of graph and soft input. The [nine remaining classes](soft_distinct.md) cover the other 91 using the [two angular channels](angular.md).

The [positive-weight vanishing](vanishing.md) and [strict Ward quotient](quotient.md) place this scalar solution in the eleven-dimensional complex. Every coefficient lifts to a strict action symbol. The remaining equations are in the image of the product of all ten constant-form operations. Their exactness in the full complex is open.

## Closure on these fields

For the order-$k$ interaction let $w'$ count form inputs among the $2k+3$ slots, including a varied slot. The [degree count](../rank-four/#restriction-to-a-four-plane) gives $(2k-1+w')/2$ determinants. Eliminate the varied momentum by conservation. At every other form slot only the first derivative of the field strength survives, with three normal covectors counting the derivative. This uses positivity for $k\ge2$ and the [Euler derivative bound](../README.md#the-ten-constant-two-form-actions) for $J$. For the same computation on conserving waves, take the coefficient of the lowest two powers of each normal potential momentum. A compensating shift of the varied momentum or its transverse polarization cannot enter this coefficient.

The normal covector count minus normal vector count must be three times the determinant exponent. A single normal test potential or vector fails this condition modulo three. A planar test potential requires
$$
 w'-1=(2k-1+w')/2,\qquad w'=2k+1.
$$
This leaves exactly two planar vectors. A planar test vector requires $w'=2k-1$, leaving three other planar vectors. This last response is zero. Replace the test by a wave of momentum $p$ and normal potential $\alpha$. Use the constant two-form equation with $f=\iota_b\omega$ and $\alpha(b)=1$. Every spectator is killed by $f\wedge F=0$ or $\iota_X f=0$. The remaining vector is $g u_p$, with $\iota_{u_p}(dw\wedge dz)=p$. It spans the allowed planar test line at nonzero $p$. Thus the potential output is a gradient and the field-strength output vanishes. The identity extends polynomially, using the [coupling powers](../README.md#orders-and-the-remaining-group) at $g=0$. In the classical term $\iota_X F=0$ directly.

For the vector output, a test potential $\ell$ at $-p-q$ evaluates the classical symbol on vector polarizations $u,v$ as
$$
 ((-p-q)\wedge\ell)(u,v)
 =-\ell\big(q(u)v-p(v)u\big).
$$
Use this same minus pairing at every order. In particular $X_P=-P u_p$. On two vector tests $u_p,u_q$ and a unit planar form $dw\wedge dz$ the value is $[p,q]$ classically. Planar invariance and degree give the power $[p,q]^{2k+1}$ at order $k$.

## Quadratic normal potential

Take two normal covectors $e^0,e^1$, the two plane covectors $e^2=dw,e^3=dz$ and last normal covector $e^4$, preserving the volume order. Use $F=\partial\phi\wedge e^4$ for a quadratic $\phi$ in the first two variables with symmetric Hessian $H$. In normal order $0,1,4$,
$$
 M=\begin{pmatrix}
 H_{01}&H_{11}&0\\
 -H_{00}&-H_{01}&0\\
 0&0&0
 \end{pmatrix},\qquad d=\det H,\qquad V=0.
$$
All potential momenta now lie in a four-plane. The [exceptional form formula (1)](../rank-four/#ward-equations-on-the-restricted-interaction) multiplies the classical response by the action scalar $L_{2k+3}$. In a frame diagonalizing the binary quadratic form, exactly $k$ slots of each normal direction contribute by the determinant weight. The [repeated coefficient](../rank-four/hodge/#a-nonzero-value-at-every-order) is $a_k=6^k(k!)^2/(2k+1)!$. The $2k$ background insertions give
$$
 \frac1{(2k)!}\binom{2k}{k}a_k(\det H)^k
 =\frac{6^k d^k}{(2k+1)!}.
$$
The [sign of the action](../rank-four/hodge/#signs-on-the-known-primitives) is positive for $J,K$ and negative on the tabulated third and fourth primitives. With $2k+1$ forms the coupling is $(\lambda g)^k$. Conjugation invariants of traceless $M$ are polynomials in $\operatorname{tr}M^2,\operatorname{tr}M^3$, by restriction to diagonal matrices with distinct eigenvalues. Hence these values hold whenever $3\det M=\operatorname{tr}M^3=0$, including every nilpotent orbit.

Use the Moyal product of [Costello, §5](https://arxiv.org/pdf/1610.04144#page=19) in the variables of [Ashwinkumar, (1.2)](https://arxiv.org/pdf/2408.15732#page=2). On exponentials $P\star Q=e^{\epsilon_2[p,q]/2}PQ$. The parameter and bracket obey
$$
 \begin{aligned}
 \epsilon_2^2&=24\lambda g\,d,&
 \epsilon_2^6&=\frac{g^4\hbar^2 d^3}{1024\pi^{10}},\\
 F(x)&=\sum_{\substack{k\ge0\\\mathrm{curvature\ orders}}}
 \frac{6^k(\lambda g d)^k x^{2k+1}}{(2k+1)!}
 =\frac{2\sinh(\epsilon_2 x/2)}{\epsilon_2},&
 \epsilon_2[X_P,X_Q]_{\rm def}&=X_{P\star Q-Q\star P}.
 \end{aligned}                                                   \tag{2}
$$
Division here is by formal cancellation. The result extends to polynomials by differentiating exponentials. This is a comparison of brackets. It does not identify the two spacetime backgrounds. Equation (2) holds through fourth order for the [strict four-plane solution](../rank-four/lift.md) and to all orders for the scalar equations. Its implication for higher unrestricted interactions is conditional on their existence with the stated bounds.

A nontrivial vector output survives even modulo constants. Writing $[P,Q]_\star=P\star Q-Q\star P$, direct differentiation gives
$$
 \begin{aligned}
 [w^3,z^4]_\star/\epsilon_2&=12w^2z^3+6\epsilon_2^2z,\\
 [wz^2,w^2z^2]_\star/\epsilon_2&=-2w^2z^3+\epsilon_2^2z,\\
 [X_{w^3},X_{z^4}]_{\rm def}+6[X_{wz^2},X_{w^2z^2}]_{\rm def}
 &=-12\epsilon_2^2\partial_w .
 \end{aligned}
$$
A linear first-order redefinition $T$ regular at the origin gives the coboundary $\{T(P),Q\}+\{P,T(Q)\}-T(\{P,Q\})$ for the classical Poisson bracket. The last terms cancel in this combination. Each other term has degree at least two since both original Hamiltonians have degree at least three. It cannot produce the linear Hamiltonian $12z$.

## Normal polarizations and the Ward sign

At order $k$ hold $2k$ normal first jets fixed. Take three hard planar momenta for an action or four for its master equation. A hard input can be the planar vector $u_p$, a form with normal potential $\alpha$, a normal vector $t$, or a planar form $h\,dw\wedge dz$. Assign the respective exterior degrees $0,1,2,3$. If $n_1,n_2,n_3$ count the last three types, the normal balance for either arity is
$$
 6k+n_1-n_2=3\left(2k+\frac{n_1+n_3-1}{2}\right),
 \qquad n_1+2n_2+3n_3=3.
$$

Identify the four input types in that order with the following elements of the exterior algebra of normal covectors, for $g\ne0$:
$$
 1,\qquad g\alpha,\qquad g\,\iota_t\omega,\qquad g^2h\,\omega .
$$
The [constant form actions](../README.md#the-ten-constant-two-form-actions) for $f=\iota_b\omega$ become $\iota_b$ on this algebra. In fact on the three positive degrees the successive changes of input are $g\alpha(b)u_p$, $-\iota_t\iota_b\omega$, $ghb$. A mixed $f=\beta\wedge\delta$ with $\beta$ planar and $\delta$ normal acts by exterior multiplication by $-g\beta(u_p)\delta$. A planar $f$ acts by zero. These formulas include the derivative of the potential and its exact-shift quotient.

For a list ordered from position $0$ the parity of a slot is its exterior degree plus one modulo two. In the exterior algebra of the direct sum of the normal covector spaces the normal Ward action is contraction by the vector with entries $(-1)^i b$ at the positions $i$. A degree-three functional annihilating these contractions must be a scalar times evaluation on the ordered three diagonal vectors with these signs. Indeed its representing three-vector wedges to zero with each such diagonal vector, so contains all three independent ones as factors. The mixed Ward identity on this functional follows from $\sum_{\substack{i\\\mathrm{hard\ inputs}}}\beta(u_{p_i})=0$. Normal actions kill every normal spectator separately. For positive vector jets the mixed action on a linear form gives a discarded linear vector. Only the normal actions are needed for uniqueness.

For three hard slots with three normal potentials, the diagonal evaluation is $-g^3W$, where $W$ is the coefficient of $\omega$ in their ordered wedge. For four slots with $u_{p_0}$ first, the value is $g^3W$. With unit planar form last and all earlier inputs planar vectors the respective values are $g^2,-g^2$. Therefore **both** transfers from $W=1$ to the planar test multiply by $-1/g$. The [direct five-dimensional test](ward.py) checks all ten operators on an eight-element basis.

## The two-loop correction to Jacobi

Take $x=[01],y=[12],z=[20]$, where $[ij]=[p_i,p_j]$ and the fourth momentum restores balance. For the [alternating polynomial](../../third-order/constant-forms/planar-nine/#six-transverse-waves-and-four-planar-labels) use
$$
 t=(y,z,x,0),\qquad R=\prod_{i<j}(t_i-t_j)
 \sum_{\substack{i<j\\\mathrm{pairs\ of\ entries}}}(t_i-t_j)^2 .
$$
For $W=1$ the [five theta graphs](../../third-order/constant-forms/planar-nine/theta.md) at $R=2880$ have labelled value $72$ of the polarized $V$. With the same order of shapes $166,256,346,355,445$ their coefficient is
$$
 \begin{aligned}
 &-\frac{1}{4096\cdot2880\cdot72}
 \left(\frac{138744}{1300075}+\frac{1700552}{26558675}
 +\frac{4259128}{185910725}+\frac{3449764}{557732175}
 +\frac{1559632}{1673196525}\right)\\
 &\hspace{1cm}=-\frac{323}{1366386278400}.
 \end{aligned}
$$
Putting the six jets equal and dividing by $6!$ replaces the polarization by $V$. Restoring $g^5\hbar^2/\pi^{10}$ and transferring to the planar unit form gives **positive** $323g^4\hbar^2 V R/(1366386278400\pi^{10})$.

The classical part of the master equation on this family is
$$
 F(x)F(y-z)+F(y)F(z-x)+F(z)F(x-y).
$$
Indeed closure allows just the binary sewings. In the first, $[p_0+p_1,p_2]=y-z$ and the orientation follows from the minus pairing above. Equivalently the [ordered differential](../../third-order/constant-forms/planar-nine/simultaneous.md#differential-on-ten-inputs) gives $7WR$ times the three-input coefficient on the mixed tests. The two identities needed for (1) are
$$
 \begin{aligned}
 \sum_{\mathrm{cyclic}\ (x,y,z)}\!\big(x(y-z)^7+x^7(y-z)\big)&=7R,\\
 \sum_{\mathrm{cyclic}\ (x,y,z)}\!\big(x^3(y-z)^5+x^5(y-z)^3\big)&=-R.
 \end{aligned}
$$
Thus the $d^3$ coefficient cancels by $7\cdot3/70-3/10=0$. The $V$ coefficient multiplying $(\lambda g)^3 x^7$ is forced to be
$$
 -\frac{323\cdot1024\cdot24^3}{7\cdot1366386278400}
 =-\frac{323}{675675}.
$$
This uses the [existence of the simultaneous third primitive](../STRONG.md#application-to-the-primitive) and applies to every such choice. Its binary Jacobiator is
$$
 -\frac{323}{96525}(\lambda g)^3 V R
 =-\frac{323g^4\hbar^2}{1366386278400\pi^{10}} V R .
$$
For $M=\left(\begin{smallmatrix}0&1&0\\0&0&1\\1&0&0\end{smallmatrix}\right)$ and $p_0=(1,0),p_1=(0,1),p_2=(2,3)$ one gets $d=0,V=9,R=2880$. In units of $(\lambda g)^3$ the binary Jacobiator is $-62016/715$ and the graph is $+62016/715$. This is a quantum master equation cancellation. An ordinary Lie bracket for this invertible background would fail this test.

## Replay

Run here with Python 3.10 or later, SymPy, python-flint and Clang. The [coefficient replay](bracket.py) contracts the stored determinant columns against all $6+15+28+45=94$ monomials of a general Hessian in the basis of squares of $e^0,e^1,e^0+e^1$. It also sums both independently integrated planar profiles of [theta.json](../../third-order/constant-forms/planar-nine/theta.json) and checks the Jacobi polynomials identically. Minors have magnitude at most eight, so $11!\,8^8<2^{63}$ bounds the column sums. The Ward calculation and coefficient calculation use independent representations.

```sh
python3 -IB ward.py | cmp - ward.log
python3 -IB bracket.py | cmp - bracket.log
python3 -IB symmetry.py | cmp - symmetry.log
python3 -IB closure.py | cmp - closure.log
```

For the checks through the fifth-order integrals, the ribbon comparison and the four-loop projections run `./replay.sh` with GMP and its C++ headers installed. Set `GMP_PREFIX` for a nonstandard installation. The [four-loop coefficient](soft_distinct.md#replay) and [ordered interval sum](interval_all.md#the-degree-thirteen-coefficient) have separate replays.

The [marked insertion](marked.md), [fifth order](fifth.md), [four-loop projections](projections.md), [M2 endpoint integrals](endpoint.md), [Stokes comparison](endpoint-stokes.md), [path and matrix calculations](highest.md) [quantum line recurrence](quantum.md) and [positive-weight calculation](vanishing.md) are by `m5_sign_audit`. The [Yangian comparison](comparison.md), [normal determinant calculation](reduction.md) [four-loop integral reduction](soft_core.md), [soft insertion sum](soft_sites.md), [support bounds](soft_support.md) [prism integrations](soft_prism.md) and [complete four-loop integral](soft_distinct.md) are by `bulk_four`. Both checked the planar restriction independently.
