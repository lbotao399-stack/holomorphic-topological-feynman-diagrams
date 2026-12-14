# Two and more disks around an open heat mark

Use the [one-disk conventions](marked_disk.md). All traces here
are on the regular **open** field and the disk operator is
positive $j_U$. As there, replace $U$ by $G V$ and the gauge
multiplier by the adjoint action of $\sqrt G F X$ before
extracting scalar coefficients. Work on the full two-form
inputs, without imposing their primary condition. We give the
complete open-mark rule for any number of disk insertions,
including the nonzero two-disk bubble and the mixed box. Closed
loop marks are outside its scope.

## The two-disk mark

Use ordinary vector fields $X$ and vector-valued antiholomorphic
one-forms $Y$ on the compactification in this section. Suppress
the identity action on colour. Put $D X=\nabla\cdot X$ for
divergence in the holomorphic index with volume $\omega^3$,
and similarly for $Y$. Write $P=P_{0,L}$ for the integrated
open line and $H_L$ for the mark. Then
$$
 \boxed{\displaystyle
 \lim_{L\downarrow0}\operatorname{Str}
       (j_X H_L j_Y P+j_X P j_Y H_L)
   =\frac1{120}\int g^{i\bar j}(\partial_i D X)(D Y)_{\bar j}\,d\nu .}     \tag{1}
$$
The two summands have equal trace. This gives all possible
exterior degrees at a marked double line since their sum must be
one. For one disk and one gauge insert the colour trace vanishes.

To prove (1) set
$$
 W(a,b)=\operatorname{Str}(j_{\bar D X}P_{a,b}j_Y P_{a,b})
$$
where $\bar D$ is the Dolbeault differential. We use the same
commutator as in [the pure multiplier case](marked_uv.md#two-vertices-by-exact-transport),
since $[\bar D,j_X]=j_{\bar D X}$ in affine holomorphic frames.
Indeed $[\bar D,j_Y]=j_{\bar D Y}$ gives zero in the other
term. The two contractions through $j_X$ are in opposite
directions, and holomorphic derivatives at either slot affect
only the scalar factors of the [affine line](edges_uv.md).
The same calculation shows that when one mark tends to the
identity with the other edge held smooth, the mixed trace
vanishes. Move derivatives of the approximate identity to
the smooth factors before passing to the limit, using holomorphic
derivatives in integration by parts. Every pure holomorphic
derivative of the remaining single line vanishes at coincidence.
Hence the sum on the left of (1) tends to $-W(0,\infty)$ by
the [unmarked limits](polygons_uv.md) and (2) of the pure
multiplier calculation. At fixed $L$ the mark is smooth and
the differentiated line acts on smooth sources.

For equality of the two terms define graded transpose by
$\langle T a,b\rangle=(-1)^{|T||a|}\langle a,T^* b\rangle$
using the Serre integral. Integration by parts gives
$j_X^*=-j_X$, $j_Y^*=-j_Y$, $H_L^*=H_L$, $P^*=P$.
For the line, the covariant derivative and interior multiplication
in $h$ are both skew, the metric contraction is parallel and
$h$ commutes with the heat kernel. An even endomorphism changes
supertrace sign under this transpose, since paired degrees add
to three. Reversing the order gives another minus from the
two odd maps $P,j_Y$. Cyclicity for the even $j_X$ proves equality,
first on smooth lines and then by passage to the limit.

### Evaluation of the uncut functional

More generally take two vector-valued one-forms $A,B$. Fix the
first point at the origin in a unitary affine chart, write $u$
for the second point, $r=|u|$, $N=1+r^2$. Use coordinate
half-divergences $a=\partial_k A^k/2$, $b=\partial_k B^k/2$
in this paragraph. Put
$$
     c=\bar u_k A^k/r^2,\qquad e=\bar u_k B^k/r^2.
$$
These are all one-forms, the first entries evaluated at zero
and the second at $u$. The inner integral of the uncut trace
with the $A,B$ order is
$$
 -\frac1{3\pi^3}\int
    \frac{\bar u_i\bar u_j}{r^8}
      \left((a+2c)_{\bar i}b_{\bar j}
                    -2(a+c)_{\bar i}e_{\bar j}\right)\,d^6u .             \tag{2}
$$
Take a radial exclusion at zero. This is the heat limit by the
annular argument in the unmarked estimates. In this case no
derivative transfer is needed, since both edges have the same
size on each shell. The angular gain there applies equally to
sharp radial shells.

Here is the differentiated-kernel computation. With output $z$,
input $w$ and $C=1+\bar z\cdot w$, put
$D_0=N_zN_w-C\bar C$. Formula (1) of the edge calculation on
the full interval reads
$$
 -\frac{N_w^4}{6D_0^3}
           (2N_z C,\ N_z N_w+C\bar C,\ 2N_w\bar C)_q\,
                         \iota_{\bar w-\bar z}.
$$
At $z=0,w=u$ the forward and reverse triples are
$S=(2,N+1,2N)$ and $T=(2N,N+1,2)$. Derivatives at their
respective outputs are multiples of $\bar u_k/r$, with triples
$$
      S'=(0,r,2Nr)+3S/r,\qquad T'=(2r,r,0)-3T/r
$$
including the denominator derivatives. The contraction of
$(S,S')$ against $(T,T')$ with diagonal weights $(1,-2,1)$
gives
$$
             \begin{pmatrix}-2r^4&4r^3\\-4r^3&4r^2\end{pmatrix}.
$$
The common factors, the two direction evaluations on the forms
and the probability volume at $u$ give (2).

Now take $A=Y$ and $B=\bar D X$, using cyclicity of the even
pairs. Put $c_X=\bar u_k X^k/r^2$ and
$R_{\bar u}=\sum_j \bar u_j\partial_{\bar u_j}$. The sum
inside (2) after contracting the second index is
$R_{\bar u}$ of
$$
              Z_{\bar i}=(a+2c)_{\bar i}\partial_k X^k/2
                                     -2(a+c)_{\bar i}c_X ,
$$
since $\bar u_k/r^2$ is homogeneous of antiholomorphic degree
zero. The divergence of the remaining weight against this
derivative vanishes off the origin. As in
[the quadratic Ward proof](ward_pair.md), the oriented inner
sphere contributes
$$
  \lim_{r\downarrow0}\frac{1}{6r}
      \mathbb E_{|v|=1} \bar v_i Z_{\bar i}(rv).                         \tag{3}
$$
There is no outer boundary term. In fact $|X^k|=O(N)$ by the
inverse metric, $c_X=O(r)$ at infinity, and
$\partial_k X^k-4c_X=D X-4c_X/N$ is bounded there. Group
the $a$ term of $Z$ with this difference and use $c=O(1/r)$
for the other term.

For a Taylor term paired against $k$ conjugate unit coordinates,
the purely holomorphic degree-$k$ part gives its derivative
divided by $(3)_k=3\cdot4\cdots(2+k)$. Indeed the complex sphere
moment is the sum over all matching permutations divided by
$(3)_k$, and Taylor factorials cancel. Lower terms vanish by
phase. In (3) the coefficient of $a_{\bar i}\partial_i\partial_k X^k$
inside the factor $1/6$ is $1/6-2/12=0$.
That of $Y^l_{\bar i}\partial_i\partial_l\partial_k X^k$
is $1/12-2/60=1/20$. Thus
$$
 W(0,\infty)=\frac1{120}
 \int g^{i\bar j}Y^l_{\bar j}\nabla_l\partial_i D X\,d\nu .
$$
Here pure holomorphic derivatives of the connection coefficients
vanish at the unitary centre. Integration by parts proves (1).

For a regular test let $p_i=|Z_i|^2/\sum |Z_j|^2$ and
$X=(p_0p_1)^2 Z_0\partial_{Z_0}$ on projective space,
$Y=\bar D X$. Both can be divided smoothly by $F^2$.
Then $D X=(p_0p_1)^2(3-8p_0)$ and
$D(\bar D X)=\bar D(D X)+4g_{i\bar j} X^i d\bar z_j$
by differentiating the density $N^{-4}$. Consequently the
ordered sum (1) equals
$$
     \frac{1}{120}
       \left(\frac{17}{10725}-4\frac{17}{150150}\right)
           =\boxed{\frac{17}{1801800}},
$$
using the gradient square and square moments of $D X$
respectively. The integral of $X(D X)$ is minus the square
moment by parts.

## Several derivative inserts

The transfer in [the one-disk argument](marked_disk.md#transfer-to-the-heat-edge)
applies with any number of holomorphic derivatives distributed
over distinct slots. For $s$ derivatives on kernels the phase
gain is $m-1+s$. Process the ordinary edges in their forward
order, replacing every output derivative by a simultaneous one
minus an input derivative. Transfer the latter to the next slot,
or to an external coefficient, by integration by parts.
When several hit the same edge expand the commuting derivatives
by the same rule. No derivative has to be integrated by parts
in the fixed base point. Scaled simultaneous derivatives of
every fixed finite order preserve the Gaussian bounds, the
four-power difference of the scalar kernels and the quadratic
zero of $R-1$. The scaled heat mark allows arbitrary derivatives
by the same choice of more terms in its parametrix. The gain
$\epsilon^s$ compensates the derivative loss exactly. Therefore
the bound $O(\epsilon^{2m-8})$ still holds and has the additional
two powers at $m=3$. It also holds for every term with some
derivatives replaced by divergence multipliers.

It follows that the limits below with ordinary line times
initially bounded below by $\delta L$ give the true limits on
letting $\delta$ decrease to zero. In particular no boundary
value of a differentiated singular line at coincidence was used.
Continuity on bounded smooth tests and convergence with smooth
tree inputs follow as before. Higher cycles vanish and tadpoles
were already covered. At $m=3$ with two disks or $m=4$ with
three disks the trace of the single adjoint action is zero.

## The mixed box and the general four-slot formula

Use four labelled total odd inputs in a fixed reference order.
Sum all placements on the ordered unshifted loop with the mark
last. Let $k_i$ be the holomorphic derivative covector at slot
$i$, in reference order $1,2,3,4$, with $\sum k_i=0$ by
integration by parts in the final local expression. As in the
[marked box](marked_uv.md#box-normalization), determinants use
the centred unitary coordinates. When a slot is a disk, evaluate
the indicated covector on its vector-valued insert. Keep all
input coefficients in reference exterior order.

For two disks $U,H$ and two gauge multipliers $A,B$ in this
order the coefficient inside the integral in $d\mu$, extracting
the top antiholomorphic component, is
$$
 \boxed{\displaystyle
        \frac{1}{12\pi^3}\det(k_H,k_A,k_B)
                  \,U(k_H)H(k_U)\operatorname{Tr}_{\rm ad}(A B).}        \tag{4}
$$
Momenta here act on **whole** inserts including scalar weights.
To be explicit, $U(k_H)$ means $U^a$ contracted against a
derivative on $H$, and $H(k_U)$ means $H^b$ contracted against
a derivative on $U$. These jets use the metric connection on
vectors, so this expression is intrinsic. At a unitary centre
it uses ordinary holomorphic partials. For comparison at such
a centre convert to the top convention $d^3z\,d^3\bar z=8d^6z_E$,
include the even marked divisor $1/2$ and two factors $-\lambda$,
and use $\operatorname{Tr}_{\rm ad}(\operatorname{ad}a\,
\operatorname{ad}b)=6\kappa(a,b)$ in $\mathfrak{so}(8)$.
The resulting coefficient is
$$
       -\frac{\lambda^2 N}{4}\det(k_U,k_H,k_A)\,
               U(k_H)H(k_U)\,\kappa(A,B),\qquad N=1/(8\pi^3),
$$
where in this last expression $A,B$ denote the Lie algebra inputs
themselves. This is exactly the [flat mixed symbol](../auxiliary/README.md#the-part-independent-of-the-choice-of-primitives)
at the centre. In general charts the covariant derivatives are
essential. This matching of the centred symbol does not identify
the full local equations in the two prescriptions.

To prove (4), group the 24 assignments into six cyclic orders
and the four choices of mark for each. Temporarily use cyclic
indices for a given order, with edge $i$ directed to $i+1$.
Let $x_i$ be the line times divided by their sum. A derivative
at slot $i$ acting on the Gaussian contributes the mean of its
conjugate difference divided by twice its line time.
By the conditioned covariance in the marked box calculation,
adding the half-divergence gives the following covector
$$
        v_i=\frac{k_i}{2}
          +\sum_{h=1}^{3} x_{i+h}\sum_{a=1}^h k_{i+a}.
$$
There are no contractions between conjugate differences.
Hence the Gaussian determinant in that calculation is
multiplied by $\prod_{i\text{ disk}} U_i(v_i)$.
A different cyclic start changes the momentum determinant and
the exterior product by the same sign. With zero total momentum
each of the six cyclic orders also has this double sign when
expressed in the reference order. The colour trace retains the
chosen cyclic order.

For fixed order the marked time integral is Lebesgue measure
on the region of $\sum x_i=1$ where the marked coordinate is
largest, from the Jacobian of three time ratios as in the
[box review](../../../../notes/reviews/2026-12-14-box-heat.md).
Summing the four marks therefore gives $1/6$ times the uniform
simplex mean. With two disks the colour trace is the same for
every order, just as with four disks. On averaging the six
orders as well, the $x_i$ are precisely the clockwise gaps
between four independent uniform points $t_i$ of a unit circle.
Indeed rotate the first point to zero and sort the other three.
Their six orders have equal probabilities and constant density
in the ordered positions, with unit change of variables to
the gaps. Thus for each disk
$$
          v_i=\sum_{j\ne i}
               \left(\tfrac12-\{t_j-t_i\}\right)k_j ,
$$
where braces denote the fractional part. Each centred linear
factor has zero mean upon integrating either endpoint, and
exchanging the endpoints negates it. For two disks only the
opposite pair on the same edge survives, with expectation
$-\int_0^1(1/2-u)^2du=-1/12$. Multiplying by the original
$-1/\pi^3$ proves (4).

For four disks the same argument gives the following explicit
coefficient in the factor multiplying
$-\det(k_2,k_3,k_4)/\pi^3$ in reference order. Keep the
exterior product in that order in every term and take the
identity colour trace.
$$
   \frac1{144}\sum_{\sigma\text{ of type }(2,2)}
            \prod_{i=1}^4 U_i(k_{\sigma(i)})
      +\frac1{720}\sum_{\sigma\text{ a four-cycle}}
            \prod_{i=1}^4 U_i(k_{\sigma(i)}).                            \tag{5}
$$
Indeed a point occurring in just one factor gives zero by its
own circle average. Hence each point must have indegree one
as well as outdegree one. Two opposite pairs give $1/144$.
For a four-cycle use the circular convolution of
$f(t)=1/2-\{t\}$ with itself. Splitting at $t$ gives
$-(t^2-t+1/6)/2$ on $[0,1]$. The last average is its
integrated square $1/720$. The cases of zero or one disk were
treated in the [pure calculation](marked_uv.md) and
[one-disk calculation](marked_disk.md).

## The three-disk open triangle

Here is a finite rational rule including all placements. As
before it computes the **open** matter loop only. Keep the
reference order of the three total odd input vectors and
take the identity colour trace. The answer inside $d\mu$
is the pairing of $k_2\wedge k_3$ with the two antiholomorphic
degrees of the following ordered expression.
$$
 \frac1{4\pi^3}
   \sum_{\text{two cyclic orders}}\mathbb E_x
        \sum_{i=1}^3 U_i(d_i)\prod_{j\ne i}U_j(v_j),                     \tag{6}
$$
where the displayed product prescribes the covectors at each
slot and is placed in **reference** order. Use cyclic indices
within each of the two orders fixing the first label. Set
$$
 \begin{aligned}
 v_j&=\tfrac12 k_j+x_{j+1}k_{j+1}-x_{j-1}k_j,\\
 d_i&=x_i x_{i-1} k_i-x_i x_{i+1} k_{i+1}
                              -x_{i-1}x_{i+1} k_{i-1},\\
 \mathbb E_x[x_1^a x_2^b x_3^c]&=\frac{2a!b!c!}{(a+b+c+2)!}.
 \end{aligned}
$$
In fact $v_j$ is the Gaussian substitution for the derivative
plus half divergence, from the [triangle moments](marked_disk.md#the-gaussian-moments).
The transverse correction is needed exactly once. Its term
$\Phi$ acts by a derivation on the polynomial of mean conjugate
increments, killing the basic exterior determinant. Thus it
acts on one $v_i$ at a time. The differentiated transverse
factor on line $i$ adds the second term in (3) there. Together
these effects replace $v_i$ by $S d_i$ according to (4) there,
where $S$ is the total time and $x_i=t_i/S$. Every other
slot retains $v_j$. With mark $t_3=1$, the two Gaussian
difference factors, ordinary line denominators and scalar mass
give $1/(2\pi^3 S^4)$, before multiplication by $S$.
The time change has Jacobian $S^3$. Summing the three marks
covers the simplex of area $1/2$ and yields (6). Reversing
the reference order would change both the exterior product
and momentum wedge sign. This explains the positive sign on
both cyclic orders.

Equations (1), (4)–(6) give amplitudes before combining the
open and closed sectors. They do not assert that a pure closed
loop or a tree with closed exchange has already been included.

## Finite arithmetic

The [script](all_disks.py) evaluates both differentiated affine
triples using independent holomorphic coordinates at fixed
antiholomorphic coordinates, checks their four pairings, and
computes the sphere factors and exact regular test in (1).
For (4) and (5) it integrates the labelled momentum tensors
directly on the simplex in each cyclic order. After eliminating
the last momentum this gives nine and 81 component tests
respectively. They verify every coefficient of the circle
averages without using circular integration.

The [record](all_disks.json) for (6) uses the same last-momentum
elimination. Its three-character keys index which of $k_1,k_2$
is paired against each of $U_1,U_2,U_3$, writing 0 for the
first momentum and 1 for the second. It lists the mean over
the two cyclic orders, so multiply by $1/(2\pi^3)$ and pair
against $k_2\wedge k_3$ as in (6). The entries follow by the
same simplex moments with the degree-four products in (6).

~~~sh
python3 -B all_disks.py | cmp - all_disks.json
~~~
