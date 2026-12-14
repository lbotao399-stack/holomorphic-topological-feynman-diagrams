# The neutral level comparison in degrees zero, one and two at every spin

Assume two chiral multiplets of nonzero real charges $u,v$ with
$u^2\ne v^2$, both flavour charges of the operator zero, and zero
superpotential, in the [relative complex](fourth.md). Use $R$ to
count ghosts and partners, $a$ to count $B$ and partner letters,
and $J$ for spin, equal to $a$ plus total derivative order.
Write $D=Q_0(0)$ and $D+kC=Q_0(k)$, so $CB=\partial c$ and
$C$ kills all other generators. Both are odd derivations commuting
with $\partial$.

**Theorem.** At every spin, the final zero-level quantum series
and classical nonzero-level series have the **same coefficients in
all degrees $R\le2$**, for every $k\ne0$. More precisely the
filtration by count at most $a$ gives the same associated graded
in these degrees. The two computations preserve exactly the
following parts of $H(D)$.

* At $a=0,1,2$ all classes in $R\le2$ survive.
* At $a=3$ the survivors in $R\le2$ consist of the line in $R=2$
  spanned at each $J\ge5$ by $\partial^{J-5}X_3$, where
  $U_i=(\partial\phi_i)\psi_i$ and
  $X_3=BU_1U_2+B^2(U_2-U_1)c_1/2$.
* No classes of these degrees survive at $a\ge4$.

Right multiplication by $c_0$ gives the additional absolute
summand. In particular this theorem compares the absolute
coefficients through degree two as well. It does not assume
equality in larger degrees or any identification of products.

## Count at most one

We use the [double-pole comparison](pure_bound.md#localizing-the-two-scalar-constants)
throughout. It implies $H^0(D)=H^1(D)=0$ for $a\ge2$.
For both filtrations a leading class can be removed if its
representative is a boundary at the leading count, by subtracting
the full differential of that primitive. At fixed spin this
process terminates. Thus the possible incoming arrows to degree
two for nonzero level have only one remaining source count,
$a=1$. We check the low counts directly.

Pure ghosts are closed in both complexes. For $a=1$ all quantum
terms beyond $D$ vanish by count. It suffices to prove that $C$
kills suitably chosen representatives in $R=1,2$. Use ordinary
jet symbols as in [the three-ghost proof](pure_ghost.md), retaining
total momentum $T$. A ghost variable $s$ contributes $c_n$ on the
monomial $s^n$, and $m$ is the scalar momentum in $M_i=\phi_i\psi_i$.
Write $\Delta_h^m f(m)=f(m+h)-f(m)$ with $T$ held fixed.
At $R=1$ the two terms are $P(s)Bc$ and $G_i(m)M_i$.
The cycle condition gives $P(s)=-\Delta_s^m G_i(m)$.
Hence $P$ is a multiple of $s$ depending only on $T$ besides
this factor, and $CB$ gives a symmetric product of two ghost
momenta, zero by alternation.

At $R=2$ write the terms as $\tfrac12 P(s,t)Bcc$ and
$G_i(m;s)M_i c$. The relation is
$$
 P(s,t)=-\Delta_s^m G_i(m;t)+\Delta_t^m G_i(m;s).
$$
Adding a $D$-boundary from a coefficient of $M_i$ removes
the linear term in the ghost momentum from each $G_i$ by a
primitive in $m$. Taking the linear coefficient in $s$ in
the displayed identity gives $G_i=m g(t)+b_i(t)$ and
$P(s,t)=-s g(t)+t g(s)$. Thus $CB$ multiplies by the third
ghost momentum, and the alternation again vanishes.
All boundary changes can be made on the leading page before
lifting. This also excludes every incoming differential from
degree one.

## Count two

At $R=2,a=2$ the higher zero-level operators have no image
on classical cycles by [the three-ghost theorem](pure_ghost.md).
Here is a lift at nonzero level, including the intercepts in
that proof. Use its symbols $P(x,y;s,t)$ on $BBcc/4$ and
$G_i(x,m;s)$ on $BM_i c$, with $x$ the first $B$ momentum.
The terms with no $B$ cannot contribute to $C$.
After the classical boundary changes one has
$$
 \begin{aligned}
 P(x,y;s,t)&=st\big(f(x+s)-f(x+t)\big),\\
 G_i(x,m;s)&=\big(m+(x+s-T/2)/2\big)s\Delta_s^x f(x)+b_i(x;s),
 \qquad f(T-x)=-f(x).
 \end{aligned}                                                 \tag{1}
$$
These intercepts subtract the particular solution in
[(7) of the spectator proof](pure_all.md#subtracting-the-three-ghost-solutions).
We need just two consequences of the residual mixed and repeated
equations. Write $b=b_1/u$. There exist polynomials $R(x)$,
$A(x)$ and $d(s)$ with
$$
 \begin{aligned}
 b(x;s)-b(T-s-x;s)&=s\Delta_s^x R(x),\\
 b_2(x;s)/v-b(x;s)&=s\Delta_s^x A(x)+d(s).
 \end{aligned}                                                 \tag{2}
$$
Indeed the first is the repeated equation after integration.
In the mixed equation the residual solution is
$\Psi(w-(u+v)x/2)+wC_1(x)+D_1(x)$ with $w=vm_1-um_2$.
Its finite difference is $uv s\Delta_s^x C_1(x)$ plus the
term from $\Psi$. That term depends on $w-(u+v)x/2$ and $s$
only, and has zero $w$ derivative. Dividing by $uv$ and using
the first identity proves the second. In particular $d(0)=0$.

Let $V$ denote the classical representative. Set
$$
 \begin{aligned}
 P_1(s,t)&=t b(t;s)-s b(s;t),\\
 L_i(m;t)&=-\frac{t}{2q_i}\big(m^2+m(t-T/2)\big) f(t)
              -\mathbf 1_{i=2}\,m\big(t A(t)+d(t)\big),\\
 V_1&=\tfrac12 P_1(s,t)Bcc+\sum_i L_i(m;t) M_i c .
 \end{aligned}                                                 \tag{3}
$$
Then $V+kV_1$ is closed. To see this, the part of $CV$ with
one $B$ is zero by alternation of three momenta $x,s,t$ in
$xst(f(x+s)-f(x+t))$. For the $M_i$ terms, moving the new
ghost past the odd partner supplies a minus. Thus
$D V_1=-C V$ requires exactly
$$
 \Delta_s^m L_i(m;t)-\Delta_t^m L_i(m;s)+P_1(s,t)
   =\frac{t G_i(t,m;s)-s G_i(s,m;t)}{q_i}.
$$
The $f$ part on both sides is
$st(m+(s+t-T/2)/2)(f(s)-f(t))/q_i$.
The remaining equality follows by (2), since the difference of
the two right-side intercepts is
$st(A(s)-A(t))+t d(s)-s d(t)$.
Finally $CV_1$ alternates $x t b(t;s)$ in $x,s,t$ with
$x+s+t=T$. Subtracting the exchange of $x,t$ gives
$x t s(R(t+s)-R(t))$, whose alternation is zero because
$t+s=T-x$. Thus the lift is exact to all orders in $k$.

## Nonzero level at high count

We use count intervals. A full lift of a leading term of count $a$
restricts to a closed element in the quotient on counts $h$ from
$a-j$ to $a$, with the differential dropping terms below $a-j$.
When $a-j\ge3$, apply the two-scalar localization complex (3) of
[the double-pole proof](pure_bound.md#localizing-the-two-scalar-constants)
to this interval with differential $D+kC$. The localized terms
in columns one and two still have no cohomology below degree
$a-j$ by filtering by count and using the corresponding assertion
for $D$. Thus degree two on this quotient is exactly the kernel
in degree zero on double poles, compatibly with the leading count.
The comparison map **from** this kernel to degree two exists for
any interval, even without the isomorphism in the low counts.

On double poles in degree zero, separate the part of $D$ creating
a partner. At count $h\ge1$ its kernel has the following basis
over polynomials in $\partial$:
$$
 B^h W/(p_1p_2),\qquad p_i=\phi_{i,0},\quad
 W\in\operatorname{span}\{\phi_{1,r}\phi_{2,s}:r,s\ge1\}.
$$
Indeed the highest total $B$-momentum coefficient in (6) of
[that proof](pure_bound.md#the-double-pole-kernel) has simple poles
and is bilinear in positive scalar jets before imposing any gauge
equations. Each such term has a lift by the indicated representative
and its derivatives. Independence follows by the highest momentum
degree. Likewise the target terms
$\partial^d(c_n B^h W/(p_1p_2))$, $n\ge1$, are independent for
$h\ge1$ by the same leading coefficient test.

Use the chart $\phi_{1,r}\phi_{2,s}\mapsto r s\,t_1^{r-1}t_2^{s-1}$.
Since both operators commute with differentiation, the equations
decouple by the number of overall derivatives. At each fixed
number, write $W_h$ for the polynomial at count $h$. Then
$$
 \begin{split}
 (u\partial_{t_1}^n+v\partial_{t_2}^n)W_h&=0\quad(n\ge2),\\
 (u\partial_{t_1}+v\partial_{t_2})W_h&=-(h+1)k W_{h+1},
       \qquad W_{a+1}=0 .
 \end{split}                                                   \tag{4}
$$
The first line follows by taking the coefficient of $c_n$ and
multiplying by $n!$. The second uses $CB^{h+1}=(h+1)c_1 B^h$.
These equations are sufficient also at $h=0$ for the displayed
simple-pole formula, without any independence assertion there.

Pair monomials by differentiation at zero. Polynomials satisfying
the first line of (4) are the graded dual of
$$
 \mathcal A=\mathbb C[x,y]/(ux^2+vy^2,\ ux^3+vy^3).
$$
The two generators are coprime since $uv(u+v)\ne0$, giving
Hilbert series $(1+t)(1+t+t^2)$ by successive multiplication.
So higher powers in the first line of (4) add no restrictions.
For $\ell=ux+vy$,
$$
 \ell^3=v(v^2-u^2)y^3\ne0
$$
because $x^2=-(v/u)y^2$, $xy^2=y^3$ and the top piece has
dimension one. The second line of (4) is dual to multiplication
by $\ell$, up to nonzero scalar factors.

It follows that no nonzero leading class can be lifted four
steps while the interval stays in counts at least three.
Indeed a nonzero homogeneous polynomial of degree at least four
would be required. The second generator, with linear top
polynomial $v t_1-u t_2$, cannot lift even two steps. Otherwise
it would be a nonzero second derivative in the $\ell$ direction
of a degree-three solution whose third derivative is zero, in
contradiction to $\ell^3\ne0$ and one-dimensionality in degree
three. Since the two generators at a fixed spin have different
numbers of overall derivatives, these obstructions are independent.

Conversely the constant generator at count three has an actual
lift through count zero. Take a top-degree solution in the dual
of $\mathcal A$ pairing nontrivially with $\ell^3$ and use it
for $W_0$. The second line of (4) determines $W_1,W_2,W_3$,
ending with a nonzero constant. Apply the natural comparison
map from double poles to ordinary cochains on counts zero to
three. Its leading component is the count-three isomorphism,
carrying the constant generator to $6uv X_3$. All its derivatives
lift as well.

## Closing the low counts and propagating

At zero level [the all-spin calculation](pure_bound.md) removes
all $R=2$ classes of count at least four. At count three the
lowest generator $X_3$ survives. In its two-loop image the only
terms are linear combinations of $U_i c_1c_2$. Indeed in the
one-$B$ term the path must consume a matched pair, leaving the
other $U_i$. Emission of two distinct positive ghosts at this
spin forces orders one and two. On the other terms the cycle
likewise leaves $U_i$. A path using one endpoint $B$ and one
matter letter would emit one more ghost besides the spectator
$c_1$, and leave one matter letter from a differentiated path
end. The new ghost must have order at least two, so the remaining
two matter letters have total jet order exactly one. If the
original scalar is left it already has order one and the output
end has positive order, impossible. Otherwise that end supplies
the once-differentiated scalar and the original partner remains.
A path using both matter endpoints leaves a $B$ and three
positive ghosts, impossible at spin five. Finally
$$
 D(\phi_{i,2}\psi_i c_2)=-2q_i U_i c_1c_2 ,
$$
so all these outputs are exact. By the
[rank at spin six](derivatives.md#uniform-rank-and-survival-tests)
the second classical generator has nonzero two-loop image, and
all its derivatives do as well by injectivity of $\partial$
on positive-spin classical classes. No higher arrow can leave
count three at zero level. Thus the list of survivors in the
theorem holds on this side.

At nonzero level this list has already been shown to give a
lower bound, including $X_3$ and its derivatives. The known
equalities of total degree-two dimensions at
[spin six](level_six.md) and [spins seven and eight](level_eight.md)
therefore give equality at every count separately at these
three spins. This suffices for all remaining endpoint tests.

Indeed the derivation
$L(F_j)=j(2h_F+j-1)F_{j-1}$ with weights $(1,0,1/4,3/4)$
on $B,c,\phi,\psi$ commutes with $D+kC$ for the same reason
as in [the count-four argument](pure_bound.md#the-count-four-endpoint-and-the-final-three-ghost-series).
In particular $L c_1=0$ and $C$ preserves spin. It preserves
count and carries liftable classes to liftable ones. At $a\ge3$
take the two classical generators at spins $a+2$ and $a+3$
from (1) of [the classical calculation](pure_bound.md).
The first is killed by $L$ for degree reasons. Replace the
second by a linear combination with the derivative of the first
so it too is killed by $L$, using $[L,\partial]=2J$.
For either adjusted generator $V$ of spin $s$,
$$
 L\partial^d V=d(2s+d-1)\partial^{d-1}V .
$$
Consequently a combination at any $J\ge a+3$ can be lowered
to spin $a+3$ without losing either coefficient.

At count three this excludes any extra class by spin six.
At count four the two tests are spins six and seven. At counts
five and six the second generator and all its derivatives are
excluded already by the two-step interval obstruction, and the
first is excluded by lowering to spin seven or eight. Counts
at least seven were dealt with by the four-step obstruction.
This proves the asserted comparison at every spin.

## Common Hilbert series

Write $t$ for spin. For the relative complex the coefficients of
degrees zero, one and two in either answer are exactly
$$
 \boxed{\quad
 1,\qquad \frac{2t+t^2}{1-t},\qquad
 \frac{t^3(3+4t+5t^2-t^3-2t^4)}{(1-t)^2(1+t)} .
 \quad}                                                       \tag{5}
$$
Thus at every integer $J\ge5$ the degree-two dimension is
$3\lfloor(3J-5)/2\rfloor$.

Here are details of the count. Put $p=1-t$ and $d=1-t^2$.
In degree zero only the unit remains. In degree one, count zero
gives $t/p$ from ghosts. Count one gives a single matter-pair
intercept modulo $DB$, and the common slope, contributing
$t/p+t^2/p$. In degree two the terms from counts zero, one and
three are respectively
$$
 t^3/(pd),\qquad t^3(1+t)/p^2,\qquad t^5/p.
$$
The first term counts two distinct positive jets. For count one,
the normalized $G_i=m g(t')+b_i(t')$ above have a common slope
and two intercepts, each divisible by $(t')^2$ in the active
ghost variable $t'$. Boundaries of $Bc$ remove one common
intercept in charge ratio. Any linear term reintroduced by such
a boundary is absorbed by a primitive in $m$, introducing no
higher ghost powers. A primitive with no linear term to remove
is independent of $m$, hence gives no additional changes.
This gives the second summand. The third is the line at $X_3$
and its derivatives.

For count two use the derivative degree $J-2$. The full degree-one
word space has series $2/p^3+t/(p^2d)$, counting $BM_i$ and
$BBc$. Its classical kernel has series $1/(pd)$ from the injective
classical image of $BB$. Normalizing the degree-two cycles by
removing the first ghost jet in each $G_i$ drops $2t/p^3$
parameters, namely arbitrary polynomials in $x,m,T$ at the first
ghost power. Every such coefficient occurs already on boundaries.

For clarity we count the normalized cycles themselves. Use the
intercept convention of (1). After removing the particular
solution belonging to $f$, write $\xi=x-T/2,\ \eta=y-T/2$,
$z=w-(u+v)x/2$. The remaining repeated and mixed coefficients
are exactly
$$
 \begin{aligned}
 H_i&=\eta R_i(x)-\xi R_i(y)+r_i(x)-r_i(y),\\
 K&=D_1(x)+w C_1(x)+\alpha(T)z^2+\beta(T)z^3 .
 \end{aligned}                                                \tag{6}
$$
Here $R_i$ is even about $T/2$ with zero constant term in $\xi$,
and $r_i$ is odd about $T/2$. All displayed functions allow
polynomial dependence on $T$. For the first line integrate the
repeated equation as in [the spectator proof](pure_all.md#second-ghost-coefficients).
The simultaneous reflection and exchange symmetry of the two
arguments forces the single-variable difference to use an odd
function. The constant in $R_i$ is absorbed by its linear term.
For the second line the possible residual $\Psi(z)$ has finite
difference independent of $w$. Its cubic coefficient in the
inserted ghost variable is $uv(v^2-u^2)\Psi'''(z)/24$.
Thus $\Psi$ has degree at most three. Its linear and constant
terms are already included in $w C_1+D_1$.

The repeated equations prescribe the two intercept differences
$b_i(x;s)-b_i(T-s-x;s)=s\Delta_s^x R_i(x)$. The mixed equation
then imposes exactly
$$
 vR_1(x)+uR_2(x)=uv\big(C_1(x)+C_1(T-x)\big)
                              \quad\bmod \mathbb C[T].        \tag{7}
$$
Indeed the mixed right side prescribes $b_2$ given $b_1$.
Subtract its reflection and use both repeated equations to get
(7). Conversely that identity ensures $b_2$ has the required
difference and its coefficients start at order two, because
the mixed operator starts at order two. The only remaining
intercept choice is the even part of $b_1$ about $(T-s)/2$,
divisible by $s^2$.

The resulting series is obtained from the following independent
choices and the one surjective constraint.
$$
 \begin{array}{c|c}
 \text{term}&\text{series in derivative degree}\\ \hline
 f\text{ odd about }T/2,\ \text{shift two}& t^3/(pd)\\
 R_1,R_2,r_1,r_2 &2(t^3+t)/(pd)\\
 D_1,C_1,\alpha,\beta &(1+t)/p^2+(t^2+t^3)/p\\
 \text{constraint (7)}&-t^3/(pd)\\
 \text{even intercept}&t^2/(p^2d)
 \end{array}
$$
For example $R_i$ starts with $\xi^2$ and is multiplied by one
further momentum. Equation (7) can prescribe any such even part
using $R_1$ since $v\ne0$. The odd polynomial $f$ is uniquely
determined by the slope after normalization. Adding the removed
$2t/p^3$ and subtracting the classical image
$2/p^3+t/(p^2d)-1/(pd)$ gives the count-two cohomology series
in derivative degree
$$
 \frac{t(1+2t+3t^2-t^3-t^4)}{p^2(1+t)} .
$$
Multiply by $t^2$ and add the other three counts. This gives (5).

## Exact replay

The [script](level_all.py) checks the symbolic low-count identity
and computes the two-generator quotient in (4) over the rational
function field. It also computes the full relative classical
differentials at $k=0,1$, with all $B$ and positive ghost jets
retained, for $J=0,\ldots,10$ at charges $(1,2),(1,-3)$.
The [receipt](level_all.json) covers $16\,026$ monomials.
Its rows record count, number of inputs, zero-level classical rank
and the increase in full level-one rank upon adding this count to
all lower counts. Their difference measures obstructions to lifting
classical cycles. The replay tests each such increase and (5) by
exact rational elimination, including spins nine and ten beyond
the finite comparison used in the proof.

~~~sh
python3 -B level_all.py | cmp - level_all.json
~~~

The [independent comparison through spin ten](level_ten.md) adds
the ranks in the remaining degrees at spins nine and ten.
