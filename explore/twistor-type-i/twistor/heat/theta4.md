# Two-loop curvature terms with two external fields

In the [regular heat prescription](README.md) sum the open
theta graphs with one heat pair and two external propagating
flags. All vertices are leading cubics. Include every mark,
both path types, the defining trace of $\mathfrak{so}(8)$,
the odd permutation signs and the symmetry divisors. Both
the gauge pair and the two-form pair give **nonzero local
functionals even at zero scalar multiplicity**. The mixed
pair vanishes. We compute these contributions separately
from the other terms in the [degree-one equation](mixed_next.md).
Their nonvanishing concerns a class of graphs, without
implying a residual defect of the solution.

## The signed sums

Use the same [coefficient and ordered-volume convention](theta6.md#ordered-all-disk-example-and-checks).
Use centred unitary coordinates with exterior generators $\Theta$
at the fixed point and put
$$
 [a,b,c]=\det(a,b,c),\qquad
 \sigma(a)=\iota_a(\Theta_1\Theta_2\Theta_3),\qquad
 N=\frac{1}{8\pi^3}.
$$
The unitary metric pairs a holomorphic covector with the
antiholomorphic generators in the contraction. Use the
[weighted fields](all_orders.md#inductive-data-and-connected-sums)
$A=F\sqrt G\,X$ on a gauge slot and $U=GV$ on a vector slot.
Let $U_1,U_2$ denote two copies of the latter. The two gauge
cubics without external flags have identical multipliers
$W=F\sqrt G$. Write $k_1,k_2$ for the holomorphic derivative
symbols on the two full external site multipliers, and
$k_A,k_B$ for the symbols on the two copies of $W$, with the
subscripts $A,B$ here denoting the endpoints. Use
$$
 k_A+k_B+k_1+k_2=0,\qquad P=(k_B-k_A)/2,\qquad D=[k_1,k_2,k_B].
$$
All these expressions are polynomial differential operators.
An unhit field is retained. Take the common exterior factors
first and the two odd slots in order. Use polarization **after**
the displayed sums, which are on the total fields. For the
gauge pair the result is
$$
             -\frac{15}{32}\lambda N^2 D\,\sigma(P)                  \tag{1}
$$
acting on the two copies of $W$ and $\kappa(A_1,A_2)$ with
$\kappa$ the defining trace. For two vectors the operator,
including its two vector arguments, is
$$
\begin{aligned}
 \frac{7\lambda^3 N^2}{4320}D\big\{&
 8\sigma(k_1)\big(2U_1(k_2)U_2(P)-U_1(P)U_2(k_2)\big)\\
 +{}&8\sigma(k_2)\big(2U_1(P)U_2(k_1)-U_1(k_1)U_2(P)\big)\\
 +{}&\sigma(P)\big(124U_1(k_2)U_2(k_1)
                         -29U_1(k_1)U_2(k_2)\big)\big\}.               \tag{2}
\end{aligned}
$$
Here $U_i(k_j)$ means that the symbol acts on site $j$,
paired with vector index $i$. In both formulas the scalar
series are unrestricted. Each displayed coefficient is
alternating in the two slots stripped of their odd letters.

To test the integrated functionals, move all pure derivatives
off the second external multiplier, i.e.
$k_2=-k_1-k_A-k_B$. This rule follows by covariant integration
by parts. The unitary metric, exterior pairings and determinant
contractions are parallel as a combined tensor with the volume
and line weights. The pure holomorphic covariant derivatives
commute and in centred coordinates with the centred holomorphic
frame the connections and all their pure holomorphic jets
vanish at the centre. Thus the symbol rule also holds for higher
jets. Equivalently use normal frames at the evaluation point
after each covariant derivative. In (1) the coefficient of
$\iota_j(\Theta_1\Theta_2\Theta_3)$ from $D\sigma(P)$ becomes
$$
                    -[k_1,\partial W,\partial\partial_j W].
$$
Indeed $D=-[k_1,k_A,k_B]$ and interchanging the two copies of
$W$ changes the sign of the determinant. In (2) the largest
possible degree on the first vector is three, since $D$
and $P$ together already use three derivatives on the
endpoints. At this degree replace $k_2$ outside $D$ by $-k_1$.

At zero spectators take the following unit homogeneous point
and centred ordered frame, of determinant one:
$$
 \frac{(1,1,1,0)}{\sqrt3},\quad \frac{(1,1,-2,0)}{\sqrt6},
 \quad\frac{(1,-1,0,0)}{\sqrt2},\quad(0,0,0,-1).
$$
Write $z_i$ for the three coordinates in that frame. Then
$$
 W=Z_0Z_1=(1/\sqrt3+z_1/\sqrt6)^2-z_2^2/2,\qquad
 [e^3,\partial W,\partial\partial_2 W]=-\sqrt2/3
$$
at the centre. Use $k_1=e^3$ and $j=2$, and pair the two
external gauge directions to one. Formula (1) gives
$-5\sqrt2\,\lambda N^2/32$. Take both vector directions to
be the third basis vector. In (2) the first two lines have
zero component at $j=2$ in the cubic symbol. The last line
has factor $-124+29$, giving
$-133\sqrt2\,\lambda^3N^2/2592$. These are the symbols before
the factor of two from polarizing alternating coefficients
on odd inputs. The exterior test can use degrees zero and
one, the latter paired with $\Theta_2$. The multipliers are
invertible at the chosen point, so prescribed jets there and
local tests are realized by smooth supported inputs. This
proves both nonvanishing claims modulo total derivatives.

## Endpoint reduction

Take the [projective formula](projective.md#formula), with the
[orientation of the three paths](theta6.md#edge-and-slot-order).
The four vertices are ordered as two interior sites in path
order, then $B$, then fixed $A$. The path lengths in increasing
order are $1,1,3$ or $1,2,2$. Each step is the kernel with input
at the earlier point and output at the later one. Mark the
first direct line. Divide the product by the marked time.
After extracting $1/\prod_e t_e$, the ordinary contractions
are by the barred step differences. The order-two curvature
coefficient is obtained by shifting each exterior difference by
$\xi(\phi_e+\chi_e)\Theta$, with
$$
 s_e=\bar z_v-\bar z_u,\quad \phi_e=-(z_v+z_u)\cdot s_e/2,
 \qquad {\mathbb E}\chi_e=0,\quad
 {\mathbb E}\chi_e^2=-t_e\big((z_v-z_u)\cdot s_e+4t_e\big)/3.
$$
The formal moments are independent across lines. Holomorphic
derivatives on individual flags precede vertex identification.

Let $z$ be the endpoint $B$ and denote its barred variable by
$Z$ until taking means. Write $S_i$ for the total time of
path $i$. As in [the first-curvature calculation](theta5.md#exterior-coefficients-on-the-three-paths),
shift the interior relative generators by the cumulative
changes. Subtract the first path shift from the endpoint
triple by using the marked volume. It crosses six interior
generators and has positive sign.

* For $1,1,3$ the other direct edge contributes
  $(\chi_2-\chi_1)^2\sigma(Z)$, since the two $\phi$ values
  coincide. The long path gives $[R,R',Z]$ for the two
  barred interior positions with their linear interpolations
  subtracted. Thus the coefficient is
  $$
  -\tfrac13\big((S_1+S_2)z\cdot Z+4(S_1^2+S_2^2)\big)
                  [R,R',Z]\sigma(Z).                                 \tag{3}
  $$
* For $1,2,2$ write $u_i$ for the interior displacement
  from linear interpolation on path $i=2,3$ and
  $R_i=\bar u_i$. Put $\Phi_i=(z\cdot R_i-u_i\cdot Z)/2$.
  This is the sum of the two shifts $\phi$ less the first
  path value. The two ordinary paths leave one-forms
  $[R_i,Z,\Theta]$ times the corresponding shift differences.
  The first crosses the second interior triple. Their exterior
  product without that sign is $[R_2,R_3,Z]\sigma(Z)$.
  The only second moment is that of the subtracted common
  direct shift. This gives
  $$
       -\big(\Phi_2\Phi_3-(S_1 z\cdot Z+4S_1^2)/3\big)
                       [R_2,R_3,Z]\sigma(Z).                          \tag{4}
  $$
  To differentiate $\Phi_i$ on separate flags use its original
  expression through $\phi_e$, before the simplification
  with common vertex coordinates.

The same argument deals with **three sites**. In shape
$1,1,2$ one obtains $\sigma(Z)[R,Z,\Theta]$ times shifts,
which is identically zero by $[R,Z,Z]=0$. This identity is
independent of all the individual shift values and is therefore
preserved by holomorphic flag derivatives. At two sites the
required curvature order exceeds three. Above six it is
negative. Together with [five](theta5.md) and [six](theta6.md)
this covers every number of sites for the three open paths.

## Gaussian moments and arbitrary derivative placements on disks

Use the simplex variables and means of
[the bridge computation](theta5.md#gaussian-calculation-with-disks).
On path $j$ of $n_j$ steps put
$$
 x_j=1/S_j,\quad \sum_jx_j=1,\quad y_{ja}=t_{ja}/S_j,
 \quad Y_{jl}=\sum_{a\le l}y_{ja},\quad m_j=\sum_{l<n_j}Y_{jl}k_{jl}.
$$
Here $k_{jl}$ are the two interior labels in path order.
Write $Z$ now for the mean of the barred endpoint, and set
$$
 \begin{aligned}
 Z&=2(k_B+\sum_j m_j),&
 w_{ja}&=\sum_{a\le l<n_j}k_{jl}-m_j+x_j Z/2,\\
 L&=\prod_j(2S_j)^{n_j-1}\prod_{j,a}y_{ja},&
 f_{jl}&=U_{jl}(w_{jl}+w_{j,l+1})/2 .
 \end{aligned}
$$
Take a disk set $\mathcal D$ among the two sites, with its
external vector first and then the flags towards $A,B$ in order.
The half-difference of holomorphic derivatives, positive on the
next line, acting on the Gaussians alone gives $f_{jl}$. With
barred variables alone the Gaussian substitution is exact.
Each determinant in (3) and (4) becomes $L[k_1,k_2,Z]$.
Define
$$
 B_{\mathcal D}=[k_1,k_2,Z]\sigma(Z)\prod_{d\in\mathcal D} f_d,
                 \qquad E=Z\cdot\partial_Z
$$
with $Z$ treated as independent before evaluating. Insertion of
$z\cdot Z$ acts by $2(3+E)$ on such an expression since the
endpoint covariance is two and the three direct pairings
contribute six.

After taking Gaussian means and dividing by $L$ the two answers
are
$$
\begin{array}{c|l}
1,1,3 &-\big(2(S_1+S_2)(3+E)+4(S_1^2+S_2^2)\big) B_{\mathcal D}/3\\
1,2,2 & \big(2S_1(3+E)+4S_1^2\big)B_{\mathcal D}/3-\mathcal W .
\end{array}                                                           \tag{5}
$$
The following finite rule evaluates $\mathcal W$ including the
derivatives on the two shifts. For $i=2,3$ let $K_i=k_{i-1}$,
label the disk by its path, and write $U_{i1}$ for the
corresponding direction. Set
$$
 q_i=2S_i y_{i1}y_{i2},\qquad c_i=(y_{i2}-y_{i1})/2,\qquad
 \begin{aligned}
 f_i&=U_{i1}(x_i Z/2+c_i K_i),\\
 g_i&=U_{i1}(q_i K_i/2-c_i Z/2).
 \end{aligned}
$$
The first is the previous Gaussian multiplier. The second
comes from differentiating the sum of shifts instead, giving
$U_{i1}(s_{i1}-s_{i2})/4$ at common positions. The bridge
covariance is $q_i$ and the mean of $R_i$ is $q_i K_i$.

For commuting parameters $\epsilon_i$ with $\epsilon_i^2=0$ use
$$
 Z'= Z+\sum_i \epsilon_i q_iK_i,\qquad
 K_i'=K_i-\epsilon_i Z/2-\epsilon_2\epsilon_3 q_j K_j/2
                \quad(j=5-i).
$$
Then
$$
 \mathcal W=[k_1,k_2,Z]\,[\epsilon_2\epsilon_3]\,
 \sigma(Z')\prod_{i\in\mathcal D}
       \big(f_i(Z',K_i')+\epsilon_i g_i(Z',K_i')\big).                \tag{6}
$$
Indeed, a single insertion of $\Phi_i$ acts on the barred
polynomial by
$V_i=q_iK_i\cdot\partial_Z-\tfrac12 Z\cdot\partial_{K_i}$
by pairing the one holomorphic variable. On inserting both,
first pair the holomorphic variable in $\Phi_2$. Its action
on $\Phi_3$ contributes $-u_3\cdot R_2/2$, which produces
$-q_2 K_2\cdot\partial_{K_3}/2$. Thus without derivatives
on shifts the operator is
$V_3 V_2-q_2 K_2\cdot\partial_{K_3}/2$. This is precisely
the mixed coefficient of the displayed substitution. Both
single operations and the mixed one annihilate the determinant
by a repeated argument. They leave it as a common factor.
For a disk differentiating a shift, omit that insertion,
multiply by $g_i$ instead of $f_i$ and make any remaining
single insertion on the full product. This gives (6).

For either row $R$ of (5) the geometric answer is
$$
              \frac1{16\pi^6}\int R\,\prod_i x_i^{3-n_i}
                                           \,dx\,\prod_i dy_i .       \tag{7}
$$
Use ordinary simplex volumes omitting one coordinate per group.
Indeed the scalar mass is $(2\pi)^{-6}(S_1S_2S_3)^{-3}$
on this section. The extracted inverse times leave logarithmic
time measure. Each path contributes $dS_i/S_i$ times
$dy_i/\prod_a y_{ia}$, the three logarithmic sums give
$dx/(x_1x_2x_3)$, and restoring $L$ proves (7). The largest
inverse power of a direct $x$ is two. Each two-step $x_i$
has at most one inverse power from a single $q_i$ in (6).
There are no inverse powers from a three-step path. Thus
every term integrates by
$\int\prod_{a=1}^n v_a^{r_a}dv=\prod_a r_a!/(n-1+\sum_a r_a)!$
with nonnegative integer exponents.

## Physical contraction

For plain multipliers $E$ acts by two and $\mathcal W=0$.
In $1,1,3$ the two $x$ integrals of $S_1+S_2$ and
$S_1^2+S_2^2$ including the weight are $1/30,1/6$ and the
$y$ volume is $1/2$. In $1,2,2$ the corresponding integrals
of $S_1,S_1^2$ are $1/120,1/24$ and the $y$ volume is one.
The two geometric results in units $\pi^{-6}$ are therefore
$$
 -\tfrac1{24}D\,\sigma\big(k_B+(k_1+2k_2)/3\big),\qquad
 +\tfrac1{48}D\,\sigma\big(k_B+(k_1+k_2)/2\big).                     \tag{8}
$$
The mixed case with just one gauge input vanishes by
invariance on the simple Lie algebra. For both disks,
(5)–(7) give the finite array specified below.

Order every interior vertex with external letter first,
then incoming and outgoing flags. Use each endpoint in path
order, $B$ then $A$. The words in
[the ordering test](theta6.md#ordered-all-disk-example-and-checks)
with external letters $10,11$ have respectively $43,39$
inversions, both odd. Here one exterior degree on the two
external slots crosses the odd heat pair, again compensating
its conversion sign. The two common exterior powers are even.
The factor $8^{3-5}$ from lines and relative volumes converts
$\pi^{-6}$ to $N^2$. Five open edges give $\lambda^5$,
and each gauge cubic gives $\lambda^{-1}$. Interchanging the
two endpoints and swapping the two equal paths generate
four automorphisms of either graph, so each unpolarized sum
has divisor four. All marks have already been added. This
uses the polarized tensors at each vertex, with no remaining
local flag factorials.

For two gauge inputs the colour contractions in (8) are
$-36\kappa$ and $+18\kappa$. Indeed write
$f_{abc}=\kappa([a,b],c)$ with inverse metrics on paired
indices. The two-index pairing satisfies
$f_{aij}f_b{}^{ij}=-6\kappa_{ab}$. For $1,1,3$ the two
remaining brackets are then paired in reverse order, giving
$(-6)6$. For $1,2,2$ trace the two external directions
against each other. On the bracket the Casimir of simultaneous
adjoint action is six, as is each separate Casimir. Thus the
cross action is $(6-6-6)/2=-3$ multiplying the same-order
pairing $-6$ per dimension. With two disks the contraction
instead is $-6\cdot28=-168$ on either graph.

Finally the identical endpoint weights allow symmetrization
of the symbols $k_A,k_B$. Write $k_B=P-(k_1+k_2)/2$.
Since $D$ changes sign under the exchange, retain the odd
part in $P$ of the remaining polynomial. In (8) the two
$\sigma$ arguments then both reduce to $P$. Hence the
coefficient is $-((-36)(-1/24)+18/48)/4=-15/32$.
For the two-disk case multiply the sum by $168/4=42$.
Writing $h=(k_1,k_2,P)$ in this order, the remaining
coefficients of $\sigma(h_i)U_1(h_j)U_2(h_l)$ in units
$7/4320$ are as follows, using indices starting at one.

| $(i,j,l)$ | $(1,2,3)$ | $(1,3,2)$ | $(2,3,1)$ | $(2,1,3)$ | $(3,2,1)$ | $(3,1,2)$ |
|---|---:|---:|---:|---:|---:|---:|
| Coefficient | 16 | −8 | 16 | −8 | 124 | −29 |

All other coefficients vanish. This gives (2).

## Exact checks

The [script](theta4.py) integrates each disk choice by the
factorial rule. In the [receipt](theta4.json) the two tensor
tables are **before** endpoint averaging, in units of
$\pi^{-6}D$. Use the basis $(k_1,k_2,k_B)$ for the $\sigma$
argument and then each present disk pairing, in lexicographic
order, last index fastest. Masks run from zero to three with
the low bit for site one. This suffices for the full polynomial
because (5)–(6) have the common factor $D$ and all the
remaining covectors are linear combinations in this basis
with scalar time coefficients. The aggregate table uses the
new basis $(k_1,k_2,P)$ and zero-based indices in the file.

An independent calculation at two sets of jets expands the
exterior algebra directly for all five marks and takes the
grounded Gaussian moments before any path simplification.
With incidence $B$ on the three unfixed sites and
$Y=\operatorname{diag}(1/t_e)$ put $M=(B^\top Y B)^{-1}$.
Displace the two holomorphic flags of a disk by opposite half
vectors times an independent parameter, writing $\delta$
for the induced step displacements. Then the holomorphic
mean is $-MB^\top Y\delta$, the barred mean $2Mk$, and
the cross covariance $2M$. The exponential normalization is
$\exp(-\delta^\top YBMk)$ with spatial indices contracted.
The polynomial has holomorphic degree at most two, so the
covariance differential exponential terminates at its
quadratic term. Extracting the disk parameters reproduces
(5) times $L$ in all cases. The script also contracts the
brackets directly in the skew matrix basis, symmetrizes the
endpoint symbols and checks both centred-frame tests.

~~~sh
python3 -B theta4.py | cmp - theta4.json
~~~
