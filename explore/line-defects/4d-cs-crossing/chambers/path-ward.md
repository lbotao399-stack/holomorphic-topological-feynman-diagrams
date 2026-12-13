# The sum over all line orders of a Ward path

[Exact evaluator](path_ward.py) · [Checks](path_ward.json) ·
[Ordered Ward links](links.md) · [Rank and power](degree.md)

Take the path on $v\ge2$ bulk vertices, one Wilson attachment $c_i$ at
each vertex, with the triples
$$
 (X,c_1,b_1),\qquad (b_{i-1},c_i,b_i)\quad(2\le i<v),\qquad
 (Y,c_v,b_{v-1}).
$$
Its undeformed order is $v-1$. Apply holomorphic derivatives of orders
$j_1,\ldots,j_v$ at the attachments, with total $J$. Use end tests
$z^p X,z^q Y$ for $p,q>0$ and $p+q=v-1+J$. Let $W$ be the sum of
the $v!$ signed scalar integrals in the [flag convention](../fourth/variation/signs.md),
before color or connection coefficients. Holding the tests distinct
and ordered fixes the path. Thus no graph reflection factor is taken.

**Result.** Every such sum is rational, by a finite computation in
spherical harmonics given below. For even $v$ it is zero. For
$v=2a+1$ it is zero exactly when $\min(p,q)<a$, and otherwise has strict
sign $(-1)^{a+1}$. With $p=a$, $q=a+J$ and
$S_i=\sum_{k=1}^i j_k$ its exact value is
$$
 \boxed{W=(-1)^{a+1}\frac{4^J(q!)^2}{(2q+1)!}
   \frac{\prod_{i=1}^v(3/2)_{j_i}}
        {\prod_{i=1}^{2a}(2S_i+i)}},
 \qquad (3/2)_j=\frac{(2j+1)!}{4^j j!}.
$$
For $q=a$ reverse the path. In particular, when all derivatives are
zero the only nonzero test is $p=q=a$, and
$$
 \boxed{W=(-1)^{a+1}\frac{(a!)^2}{(2a+1)!(2a)!}} .
$$
The first three nonzero sums are $1/12,-1/720,1/100800$.
The endpoint formula will also give the highest power in every
symmetric Wilson coefficient directly from the graph integrals.

## 1. Integration along the line

Write $x_i$ for the bulk coordinate along the line and
$P_i=(y_i,z_i)$ for its position in the three real transverse
directions, with $y_i$ real and $z_i$ complex. Use line positions
$t_i$ indexed by **path** order. Exchanging two positions reverses
both the flag sign and the coordinate orientation. We can therefore
integrate with no inequalities on the $t_i$ after summing over the
ordered domains, using a common gauge and compact heat intervals.
Fix horizontal translation by $t_1=0$ and fix the length of the
last spoke,
$$
 g^2=(t_v-x_v)^2+|P_v|^2,
$$
to one. This is an actual [edge gauge](../fourth/variation/limits.md#5-passing-to-a-span-or-an-edge-gauge),
allowed on each ordered chamber. The locus at which it vanishes
has no contact mass in this prescription. The scalar constraint is
$\delta(\log g)$ and the two extra rows of the exterior determinant
are $dt_1,d\log g$.

Orient every spoke from its Wilson position to the bulk vertex and
each path edge from $i$ to $i+1$. For a difference with coordinates
$x,y,z$, the unnormalized form is
$$
 x\,dy\wedge d\bar z+dx\wedge(2\bar z\,dy-y\,d\bar z).
$$
Modulo translation the product is one degree below the top. Its
kernel contains the vector with weights one on $x,y$, two on
$\bar z$ and zero on $z$. Both $d\log g$ and $dy_v/y_v$ evaluate
to one on this vector. Thus in the top product one can replace
$d\log g$ by $dy_v/y_v$, retaining the **same scalar constraint**.
All $2v-1$ independent line-direction differences must now supply
$dx$. On the spokes the remaining one-forms are
$\alpha_i=2\bar z_i\,dy_i-y_i\,d\bar z_i$. Modulo these, on the
path edges they reduce to
$$
 2B(P_i,P_{i+1})\left(\frac{dy_i}{y_i}-
                        \frac{dy_{i+1}}{y_{i+1}}\right),
 \qquad B(P_i,P_{i+1})=\bar z_i y_{i+1}-y_i\bar z_{i+1}.
$$
The $1/y_i$ all cancel against the $\alpha_i$. This computation off
the coordinate hyperplanes gives a polynomial identity extending
across them.

Here are the orientation factors. Use edge order $c_1,\ldots,c_v$
followed by $b_1,\ldots,b_{v-1}$.

* The flag sign is $(-1)^{1+v(v+1)/2}$. Extracting the line flags
  costs $\binom v2$ crossings. Within the bulk list the spoke flags
  cross $v(v-1)-1$ internal flags, and the appended tests cross
  $3v-2$ and two flags respectively.
* Bringing the difference $dx$ factors past the gauge row and the
  earlier one-forms gives $(-1)^{v(2v-1)}$. The linear change from
  $t_1,\ldots,t_v,x_1,\ldots,x_v$ to $t_1$, the $v$ spoke
  differences and $v-1$ path differences has determinant $-1$.
  Subtracting the first spoke row from the first row gives $dx_1$,
  after which the two triangular blocks give $(-1)^v(-1)^{v-1}$.
* In the transverse product the row $dy_v/y_v$ followed by the
  $v-1$ differences has determinant sign $(-1)^{v-1}$. Moving the
  $v$ spoke forms past the $v-1$ differences gives no sign. Interlacing
  them with the $dy_i/y_i$ and taking their $d\bar z_i$ terms gives
  $(-1)^{v(v-1)/2+v}$.
* The usual edge and bulk factors give $(-1)^{2v-1+v}$. Each
  differentiated Wilson leg contributes a **positive** heat parameter
  times $\bar z_i$ since the initial-end derivative carries a minus
  and the oriented barred difference is $-\bar z_i$.

Their product is $(-1)^v$. Each path edge also supplied a factor two.

At fixed transverse positions all line differences are independent.
Except at the last spoke one may perform their Gaussian integrals
immediately. The resulting spoke weight in the heat limit is
$$
 \frac1{2\pi}\int_0^\infty
 t^{1+j_i}\sqrt{\pi/t}\,e^{-t|P_i|^2}\,dt\ \bar z_i^{j_i}
   =\frac{(3/2)_{j_i}}4\frac{\bar z_i^{j_i}}{|P_i|^{3+2j_i}} .
$$
The path edge gives $1/(4|P_i-P_{i+1}|^3)$ in addition to its
numerator $2B$. Each bulk measure is $d^3P_i/\pi$ after extracting
the line-direction differential. Write $P_i=r_i\omega_i$ with
$|\omega_i|=1$. Normalizing each spherical measure to mass one
gives $4^v$, so the total constant including the last spoke is
$$
 (-1)^v 2^{1-v}\prod_{i=1}^v(3/2)_{j_i}.
$$
The last-spoke calculation and convergence are given in Section 3.

## 2. A finite angular transfer

On a transverse vector $(y,z)$ use the angular differentiation
$$
 L=2y\partial_z-\bar z\partial_y .
$$
It annihilates $y^2+|z|^2$ and lowers the rotation weight by one,
where $z$ has weight one. Acting at the output $Q$ it satisfies
$$
 L_Q |P-Q|^{-1}=B(P,Q)|P-Q|^{-3}.
$$
This identity for the three-dimensional Newton kernel permits
integration by angular degree. On the unit sphere a spherical harmonic
of degree $l$ and rotation weight $m$ is a constant times
$$
 \begin{cases}
 z^m P_l^{(m)}(y) & m\ge0,\\
 \bar z^{-m}P_l^{(-m)}(y) & m<0 ,
 \end{cases}
$$
with $P_l^{(i)}$ the ordinary $i$th derivative of the Legendre
polynomial. These formulas follow by differentiating the Legendre
equation $|m|$ times and using the spherical Laplacian. At fixed
weight these polynomials form a triangular basis, since their degrees
in $y$ are $l-|m|$. The rotation generator $L$ preserves $l$.

The input test has radial exponent and rotation weight both $p$.
A spoke of order $j$ changes both by $-j$, after accounting for
$r^2dr$ with logarithmic radial measure. It multiplies the angular
function by $\bar z^j$ on the unit sphere. With common radial exponent
and weight $m$, the next path edge lowers both by one and acts on
the angular component $f_{l,m}$ by
$$
 \boxed{T f_{l,m}=\frac{L f_{l,m}}{(l+m)(l+1-m)}} .
$$
Set $T f_{l,-l}=0$. Indeed, the angular coefficient of
$|r\omega-s\omega'|^{-1}$ at degree $l$ for probability sphere
measure is
$$
 \frac{1}{2l+1}\frac{\min(r,s)^l}{\max(r,s)^{l+1}} .
$$
Expand the generating function for Legendre polynomials and use that
the kernel of the identity on degree $l$ harmonics is
$(2l+1)P_l(\omega\cdot\omega')$. The latter normalization follows
from rotation invariance and trace $2l+1$. Integrating the coefficient
against $r^{m-1}dr$ gives
$$
 \frac{s^{m-1}}{2l+1}
 \left(\frac1{l+m}+\frac1{l+1-m}\right).
$$
In the excluded case $m=-l$ the output vanishes before integration,
since $L\bar z^l=0$.

Thus start at $z^p$, multiply by $\bar z^{j_1}$, apply $T$, and
continue along the path. At vertex $v$ multiply by $\bar z^{j_v}z^q$
and take the mean on the unit sphere. Multiply by the constant of
Section 1. The mean reduces to a polynomial integral in $y$ with
measure $dy/2$ on $[-1,1]$. This proves finiteness and rationality of
the calculation. Reflection in $y$ changes each $B$ by a minus sign,
so the result vanishes for even $v$. Reversal has sign
$(-1)^{v-1}$ by antisymmetry of $B$.

## 3. Justifying the heat limit

Retain compact positive heat intervals on every edge on the section
$g=1$. All displacements are controlled by connected Gaussian
differences, so the ordinary integrals and angular expansions at this
stage may be performed in the stated order. A truncated spoke after
line integration has the displayed homogeneous weight times a scalar
between zero and one, depending only on the radius. At each path
edge the differentiated Newton kernel is replaced by $L_Q$ applied to
$$
 \frac1{\sqrt\pi}\int_{\epsilon}^{M} t^{-1/2}
                  e^{-t|P-Q|^2}\,dt .
$$
Each scalar angular coefficient before differentiation is nonnegative
and bounded above by the full Newton coefficient, even at equal
positive radii. To see this, use $P=r\omega$, $Q=s\omega'$ and
$u=\omega\cdot\omega'$. The coefficient at fixed $t$ contains
$\int_{-1}^1 e^{2trs u}P_l(u)\,du$. Rodrigues' formula and $l$
integrations by parts give
$$
 \frac{(2trs)^l}{2^l l!}
 \int_{-1}^1 e^{2trs u}(1-u^2)^l\,du\ge0.
$$
At equal radii the undifferentiated angular singularity
$(1-u)^{-1/2}$ is integrable. At every cutoff the $m=-l$ channel is
annihilated exactly. The finite angular expansion consequently has
a separate integrable radial majorant at every surviving step, by the
two positive radial integrals in Section 2. This proves inductively
both the transfer formula and its bound by a fixed multiple of
$s^{m-1}$ per surviving component. It does not require absolute
convergence before angular averaging.

At the last spoke write $r=|P_v|$ and $t_v-x_v=r\tau$. The incoming
radial degree before its spoke is $j_v-q$. After the last test and
the last barred numerator the total radial power is $2j_v$.
The last radial measure and line displacement supply $r^3dr\,d\tau$.
The uncut spoke weight before that line integration is
$$
 \frac{(1+j_v)!}{2\pi}
 \frac{1}{r^{4+2j_v}(1+\tau^2)^{2+j_v}} .
$$
This leaves $dr/r$ against $\delta(\log(r\sqrt{1+\tau^2}))$,
of mass one. Its truncated heat version is bounded by the same
positive majorant times $dr/r$. The remaining $\tau$ integral is
$$
 \int_{\mathbb R}\frac{(1+j_v)!}{2\pi(1+\tau^2)^{2+j_v}}\,d\tau
  =\frac{(3/2)_{j_v}}4 .
$$
This justifies the limit near the two directions where $r=0$ on
the last-spoke sphere, and supplies the final factor of Section 1.
All bounds are independent of the relative rates at which the
separate heat intervals exhaust the positive ray.

## 4. Strict sign, endpoint and bare values

Multiplication by $\bar z^j$ raises angular degree by at most $j$,
while $T$ preserves it. Pairing with $z^q$ requires degree $q$, hence
$q\le p+J$. Reversing the path gives $p\le q+J$. Together with
$p+q=2a+J$ these give $p,q\ge a$ for a nonzero sum.

For the exact coefficients use the homogeneous harmonic polynomials
$$
 H_{l,m}=[t^{l-m}] (z+2yt-\bar z t^2)^l .
$$
The linear form has zero squared gradient, so every coefficient is
harmonic. Acting by $L$ on the generating polynomial differentiates
in $t$. Consequently
$$
 T H_{l,m}=\frac{H_{l,m-1}}{l+m}\quad(m>-l).
$$

### A common sign for every surviving term

In this basis there is a second, positive formula for all derivative
assignments. A single multiplication by $\bar z$ on the unit sphere is
$$
 \bar z H_{l,m}
 =\frac{2l}{2l+1}H_{l-1,m-1}
 -\frac{(l-m+1)(l-m+2)}{(2l+1)(2l+2)}H_{l+1,m-1},
$$
where a term outside $|m-1|\le l-1$ on the first summand is zero.
Indeed
$L^2z^{l+1}=2(l+1)z^{l-1}((2l+1)y^2-1)$ for $l\ge1$.
Use $z\bar z=1-y^2$ and apply $L^{l-m}/(l-m)!$, which commutes with
multiplication by $\bar z$. For $l=0$ the identity reads
$\bar z=-H_{1,-1}$.

Start at $(l,m)=(p,p)$. Each of the $J$ individual derivative
multiplications raises or lowers $l$ by one. Each of the $2a$ transfers
leaves $l$ fixed. Both kinds of steps lower $m$ by one. To reach
$(q,-q)$ there must be $q-a$ upward and $p-a$ downward choices.
When $p,q\ge a$, **all** $\binom{J}{q-a}$ such sequences are allowed.
Indeed $l-m$ is nondecreasing from zero and $l+m$ is nonincreasing to
zero. Thus every downward choice has $l+m\ge2$ before that step,
and every transfer has $l+m\ge1$ before that step. In particular
no required coefficient is zero. The only negative coefficients are
the $q-a$ upward steps, followed by the final sign $(-1)^q$ since
$H_{q,-q}=(-1)^q\bar z^q$.

For an explicit positive sum, take the positive magnitudes in the last
multiplication rule and the weight $1/(l+m)$ at each transfer. Add the
products of these weights over the indicated sequences. Multiply by
$$
 (-1)^{a+1}\frac{4^q(q!)^2}{2^{2a}(2q+1)!}
                  \prod_{i=1}^v(3/2)_{j_i}.
$$
The result is $W$. In particular the threshold is exact, with strict
sign $(-1)^{a+1}$ throughout the surviving range.

### The endpoint case

For $p=a$ the required degree $q=a+J$ forces every multiplication to
land in the highest available degree. To extract the degree $l+j$ coefficient in
$\bar z^jH_{l,m}$, reduce modulo $y^2+z\bar z$.
Indeed in a homogeneous polynomial all lower harmonics are multiplied
by this quadratic. With $\bar z=-y^2/z$ the generating polynomial
becomes $z^l(1+ty/z)^{2l}$. Comparing coefficients now gives the
multiplier of $H_{l+j,m-j}$ as
$$
 (-1)^j\frac{\binom{2l}{l+m}}{\binom{2l+2j}{l+m}} .
$$

At vertex $i$, $l=a+S_{i-1}$ before multiplication and
$l+m=2a-i+1$ on either side of it. The $2a$ transfer denominators
multiply to $(2a)!$. The other multipliers telescope to
$$
 (-1)^J\prod_{i=1}^{2a+1}
 \frac{\binom{2a+2S_{i-1}}{2a-i+1}}
      {\binom{2a+2S_i}{2a-i+1}}
 =(-1)^J\frac{(2a)!}{\prod_{i=1}^{2a}(2S_i+i)} ,
 \qquad S_0=0.
$$
The final harmonic is $H_{q,-q}=(-1)^q\bar z^q$ and the spherical
mean of $|z|^{2q}$ is $4^q(q!)^2/(2q+1)!$. Combining the factors
proves the boxed endpoint and bare formulas. For $p=q=a$ and no
derivatives, each transfer was the lowering of the same degree-$a$
harmonic.

## 5. Summed derivative orders and the leading connection coefficient

At fixed $a$ and $q=a+J$, with $J$ even, sum the endpoint formula
over all even derivative words with this total, with a factor
$1/(2^j(j+1)!)$ at every insertion of order $j$. The resulting
closed value is
$$
 \boxed{\displaystyle
 \frac{(-1)^{a+1}(q!)^2}{(2q+1)!(2a)!}
       \binom{q+1/2}{(q-a)/2}} .
$$
Here is a direct generating series computation. The individual
coefficient after combining the insertion with $(3/2)_j$ is
$\binom{2j+1}{j}/8^j$. Let
$$
 B(x)=\sum_{j\ge0,\ j\ \mathrm{even}}
       \frac{\binom{2j}{j}}{j+1}\frac{x^{2j+1}}{8^j}.
$$
The coefficients of $B'$ are those individual coefficients. The
successive denominators $2S_i+i$ arise by integrating from zero to
$x$ after multiplying by $B'$ at each of the first $2a$ vertices.
Including the last multiplication gives
$$
 [x^{2q}]\frac{B(x)^{2a}B'(x)}{(2a)!}
 =\frac{2q+1}{(2a+1)!}[x^{2q+1}]B(x)^{2a+1}.
$$
For the Catalan series $C(t)=1+tC(t)^2$ with constant term one,
taking the even coefficients of $C(x^2/8)$ gives
$$
 B(x)=\frac2x\left(\sqrt{1+x^2/2}-\sqrt{1-x^2/2}\right)
     =x\sqrt{C(x^4/16)}.
$$
Applying coefficient inversion to $C-1=t(1+(C-1))^2$ gives
$[t^k]C(t)^s=s\binom{2k+s}{k}/(2k+s)$, also at $k=0$.
Take $s=a+1/2$ and $k=J/2$. The factor $16^{-k}$ cancels $4^J$
in the endpoint formula, giving the boxed value.

In particular this supplies an integral derivation of the leading
coefficient in the [symmetric power calculation](degree.md).
At even order $h$ on tests $(1,h-1)$, a highest power of the
symmetric degree requires $v=l=h_0+1$ and all Wilson letters on
distinct tensor factors. The occupied letters evaluate to $E_{11}$.
The bulk tree has one Wilson slot per vertex and is a path between
the two tests. In the present triple order its leading color is one
after removing the power of the symmetric degree and dividing by
the bracket entry. The threshold above forces $a=1$. For that
path $q=h-1$ and every derivative order is below $h$. Inductively
the insertion factors in this section are therefore exactly the
leading coefficients at earlier orders. The boxed value at $a=1$
reduces by factorial cancellation to $1/(2^h(h+1))$. Dividing by
the Ward factor $h!$ gives
$$
 [m^h]e_h(\operatorname{Sym}^m)=\frac1{2^h(h+1)!}.
$$
This proof uses the Ward equation and the graph normalization. It
does not require a value of the crossing matrix.

## Verification and scope

The evaluator uses exact rational arithmetic. Its tests compare
140 three-vertex sums with the separately integrated six words,
check all undeformed positive test splits through 25 vertices, and
compare the threshold and endpoint expressions on decorated examples.
The signed positive expansion and the independent Legendre recurrence
agree on 5,460 nonzero decorated cases including the bare ones.
They also sum the 3,648 weighted path terms through order twelve,
including every positive test split, against the rank-zero Ward
identity. The output concerns the scalar **sum** with equal weight
for each ordering. The separate orderings at three vertices already
contain inverse powers of $\pi^2$. With noncommuting Wilson colors
the individual orders must in general be retained.

~~~sh
python3 -B path_ward.py | cmp - path_ward.json
~~~
