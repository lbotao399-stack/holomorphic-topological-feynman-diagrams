# The extension of the regular symmetry algebra by angular modes

This calculates the open two-flux bracket of
[the symmetry calculation, Section 1.5](REPORT.txt). On the
regular algebra of positive degree it is supported **only on
degree one paired with degree one**. It vanishes on the
projective special linear subalgebra, yet admits no splitting
on the whole regular algebra. In fact there is a commuting pair
for which every choice of lifts gives a nonzero bracket when
the flux is nonzero.

We work on the punctured fivefold at the classical primary level.
The lifts and the bracket identity also hold for the differential
with a nonnegative descendant parameter. The computation gives
a constraint on a symmetry comparison. It does not identify
the quantum bulk differential on general local operators.

## Conventions and answer

Use tangent coordinates $x_1,x_2$ and normal coordinates
$w_1,w_2,w_3$, with corresponding odd vectors $v_1,v_2$ and
$\theta_1,\theta_2,\theta_3$. Put $P=v_1v_2$. Use the normalized
angular form $U$ and Schouten sign of
[the bulk calculation](../annular-ward/backreaction.md).
Thus, writing $s=\sum w_i\bar w_i$ and $\bar E$ for the barred
normal radial vector,
$$
 U=-2s^{-3}\iota_{\bar E}d^3\bar w,\quad F=P U,\qquad
 \Delta=\sum_a\partial_{x_a}\partial_{v_a}
               +\sum_i\partial_{w_i}\partial_{\theta_i}.
$$
All odd derivatives are left derivatives and barred forms
anticommute with odd vectors. On divergence-free arguments
$[A,B]=(-1)^{|A|-1}\Delta(AB)$, where parity includes the form
degree. In particular $[v_a,x_b]=\delta_{ab}$. Set
$$
 D_N=\bar\partial+t\Delta+N[F,-].
$$
For the bracket and the transformations in the proof we use
$D_N H=\bar\partial H-N\Delta(FH)$ on $\Delta H=0$.
The regular algebra consists of holomorphic divergence-free
polynomials of positive total degree in $(w,v)$, together with
a separate constant scalar. This degree counts neither $x$
nor $\theta$. The full polynomial calculation works coefficientwise
on homogeneous summands. The constant scalar is central and
lifts unchanged.

Take $A,B$ even, using independent external odd constants on the
**left** to evenize odd inputs. This prescription recovers all
graded identities by coefficient extraction. Write $A^\circ$
for $A$ at $v=0$, and put
$$
 f_i=\left.\partial_{w_i} A^\circ\right|_{w=0},\quad
 g_j=\left.\partial_{w_j} B^\circ\right|_{w=0},\qquad
 c_k=\sum_{i,j}\epsilon_{ijk}
      \big(\partial_1 f_i\,\partial_2 g_j-
           \partial_2 f_i\,\partial_1 g_j\big),                 \tag{1}
$$
where $\partial_a=\partial_{x_a}$ and $\epsilon_{123}=1$.
There is a linear lift to closed bulk fields for which
$$
 \boxed{\displaystyle
 [\widehat A,\widehat B]-\widehat{[A,B]}
     =\frac{N^2}{2}\,\Delta\left(P\sum_k c_k\partial_{w_k}U\right)
              \quad\text{in cohomology}.}                      \tag{2}
$$
The question in the earlier report uses the binary operation
$\Delta(AB)$ on even inputs. For that operation the sign in
(2) is reversed, with the same correction to the lifts when
the differential still uses the Schouten sign. If instead
the differential uses $+N\Delta(F-)$, replace $N$ by $-N$
in the lift. The quadratic coefficient is unchanged.
With the [Laurent dictionary](../annular-handle/unmarked/bulk-gravitons.md)
$\partial_{w_k}U\mapsto y_k=d\theta_k$, the right hand side
has label
$$
                    \frac{N^2}{2}\,d\sum_k c_k y_k .
$$
This is a closed two-form. In particular its nonzero values
survive quotient by the degree-one angular images of the
regular-to-angular flux differential.

## Explicit lift

Let $a_i=s^{-2}\iota_{\partial_{\bar w_i}}\iota_{\bar E}d^3\bar w$
and $b_{ij}=\sum_k\epsilon_{ijk}\bar w_k/s$. Then
$$
 \bar\partial a_i=w_iU,\qquad
 \bar\partial b_{ij}=w_i a_j-w_j a_i,\qquad
 a_i a_j=-\tfrac12 U b_{ij},\qquad
 U b_{ij}=-\tfrac13\sum_k\epsilon_{ijk}\partial_{w_k}U .         \tag{3}
$$
All follow by differentiation and exterior multiplication.
For a homogeneous regular input of positive degree $m$ set
$$
 \alpha_i=\frac1m\partial_{w_i}A^\circ,\qquad
 L_A=P\sum_i a_i\alpha_i,\qquad
 \widehat A=A-N\Delta L_A .                                    \tag{4}
$$
The same definitions apply in odd parity. The order in
$L_A$ is important. Euler's identity gives
$\bar\partial L_A=FA$, so $\bar\partial\Delta L_A=-\Delta(FA)$.
At least one tangent vector remains in $\Delta L_A$, hence
$F\Delta L_A=0$. This proves $D_N\widehat A=0$ and the lift
has zero divergence. Each lift correction has rank at most four because $\Delta$ lowers
the rank of a polyvector in five dimensions. Thus the correction
preserves the rank bound of the minimal theory. The unrestricted
calculation also allows the constant five-vector as an input.
For two closed primary inputs the Schouten output is itself
a divergence, of rank at most four. Every primitive used
below for an equality of bulk classes is a divergence as well.
Auxiliary expressions inside the divergence can have rank five,
without requiring a rank-five field in the minimal complex.

## Removing the first order

Write $\beta_j$ for the analogue of $\alpha_i$ from $B$,
$C=\Delta(AB)$ and
$$
 L_{AB}=P\sum_i a_i\alpha_i B^\circ,\qquad
 T=(\Delta L_A)B+A(\Delta L_B)-L_C-\Delta L_{AB}.
$$
Here $L_{AB}$ is an auxiliary primitive for $FAB$ chosen in
the first argument. In contrast $L_C$ uses (4) for the actual
output. The identity
$$
 \Delta(FAB)=\Delta(FA)B+A\Delta(FB)+F\Delta(AB)
$$
on these even closed inputs is the second-order rule for
$\Delta$. It gives $\bar\partial T=0$. Every term of $T$
contains at least one tangent vector. Write $b(\alpha,\beta)$
for $\sum_{i,j}b_{ij}\alpha_i\beta_j$.
The one-vector part of $T$ is the barred differential of
$$
 Z_1=-v_2 b(\alpha,\partial_1\beta)
                    +v_1 b(\alpha,\partial_2\beta).
$$
Indeed the $v_2$ coefficient is
$\sum_{i,j}(w_i a_j-w_j a_i)\alpha_i\partial_1\beta_j$
by the product rule, with the analogous negative $v_1$
coefficient. The two-vector part is also exact since
$H^{0,1}(\mathbb C^3\setminus0)=0$. One elementary verification
uses the three coordinate charts $w_i\ne0$ and separates each
Laurent monomial by its set of negative exponents. The Čech
complex on supersets of that set has no degree-one cohomology,
by inserting an index outside the set for the contraction.
The cases of empty and full negative set contribute only in
degrees zero and two. Subseries converge normally on compact
subsets, so the argument applies to the smooth Dolbeault class.
Choose the second primitive with both tangent vectors and put
$T=\bar\partial Z$ with one-vector term $Z_1$.

By (4) the left side of (2) is
$N\Delta T-N^2\Delta((\Delta L_A)(\Delta L_B))$.
Subtract $D_N(-N\Delta Z)$, leaving
$$
       -N^2\Delta\big((\Delta L_A)(\Delta L_B)+F\Delta Z\big).   \tag{5}
$$
Only $Z_1$ can contribute, since $\Delta$ removes at most one
tangent vector. Thus (5) is independent of the choice of the
second primitive.

## Angular reduction

Set $C_{ij}=\partial_1\alpha_i\,\partial_2\beta_j-
\partial_2\alpha_i\,\partial_1\beta_j$.
The tangent-free part of $\Delta Z_1$ is
$\sum b_{ij}C_{ij}$, by cancellation of the mixed second derivatives.
In the other product only the terms with exactly one tangent
vector each survive. Moving the intervening odd factor past
the second vector gives
$$
 (\Delta L_A)(\Delta L_B)=-P\sum a_i a_j C_{ij}.
$$
By (3) the parentheses of (5) reduce to
$$
 \frac32 P U\sum b_{ij} C_{ij}
       =-\frac12 P\sum_{i,j,k}\epsilon_{ijk}
                     C_{ij}\partial_{w_k}U .                  \tag{6}
$$

A polynomial multiplier $H(w)$ on $\partial_{w_k}U$ contributes
only $H(0)\partial_{w_k}U-(\partial_{w_k}H)(0)U$ in Dolbeault
cohomology. This follows by differentiating the first equation
of (3) and iterating. Any discarded exact term with factor $P$
stays exact after applying $\Delta$ for $D_N$ as well. Its
primitive after applying $\Delta$ has zero divergence and still
contains a tangent vector, so the flux vanishes on it.
In the sum (6) even the linear correction is zero. Differentiating
$\alpha_i$ in $w_k$ gives a tensor symmetric in $i,k$, and
differentiating $\beta_j$ gives symmetry in $j,k$. Both contract
to zero. This proves (2) and the claimed concentration in degree
one for each input.

## Splitting and failure of splitting

In the [projective generators](REPORT.txt) of
$\mathfrak{psl}(3|3)$ the only nonconstant coefficients $f_i$
in (1) arise from a tangent coordinate times either a constant
normal direction or the normal Euler part $(\theta_i)_i$.
For two constants the form before $d$ has constant coefficients.
With one Euler part, $d$ contracts a symmetric $y_i y_k$
or $y_j y_k$ against the alternating tensor. With two Euler
parts the product rule gives both cancellations. Consequently
the lift (4) splits the entire projective algebra. This also
settles the seven weight-allowed components identified in
Section 1.5 of the earlier calculation.

For the complete algebra consider the commuting regular pair
$$
        A=\tfrac12 x_1^2 w_1,\qquad B=x_2 w_2 .
$$
Its bracket after lifting is
$$
             \frac{N^2}{2}v_2\partial_{w_3}U
                 \ \longleftrightarrow\
             \frac{N^2}{2}dx_1\,d\theta_3 .                   \tag{7}
$$
This value at $x=0$ **cannot be canceled by any changes of lift**.
Here is the cohomology argument, also valid at fixed nonzero $N$.
At $t=0$ the barred-degree-zero component of a cycle is
holomorphic, and is unchanged by any boundary since each
differential term raises barred degree. This component is the
regular symbol meant here. In particular two lifts with the
same symbol have **identical** degree-zero components. A change
having a nonzero regular component changes the symbol. At this
stage we fix the divergence-free symbol of the lift but do not
assume divergence-free changes of angular representative.
Their classes can only come from the Laurent row. Indeed filter
by barred degree. On the puncture the only Dolbeault rows are
zero and two. An angular representative can be taken to have
two purely normal barred factors, so multiplying by the flux or
bracketing it with the flux vanishes. Subtracting exact terms
to remove higher rows therefore leaves just the angular class,
modulo the images from the regular row. Such a regular boundary
$[F,H]$ can contain a single $v_2$ by differentiating a tangent
vector of $P$ only, in which case the angular coefficient is
$U$ times a holomorphic function. It cannot have a
$v_2\partial_{w_3}U$ coefficient. This argument permits arbitrary
regular primitives, including ones with nonzero divergence.

Two angular additions have zero bracket by the same normal
barred degree. The cross bracket of (4)'s correction with
an angular class has barred degree three, which is exact.
Thus changes of lifts contribute only the ordinary actions of
$A$ and $B$ on the angular classes. The former vanishes at
$x=0$ together with the first derivatives of $A$. For $B$
the only surviving derivative is $\partial_{x_2}B=w_2$,
which differentiates the angular argument in $v_2$ and hence
cannot leave a $v_2$. This proves the claim without imposing
weight or equivariance restrictions on the choice of lifts.
It also proves it for any nonnegative $t$-series lifting the
same primary symbols, by taking the constant term. No inversion
of $t$ is allowed in this last assertion.

The same argument gives an infinite-rank obstruction. Keep $B$
fixed and allow $A=w_1 f(x_1)$ with polynomial
$f\in x_1^2\mathbb C[x_1]$. In (7) the coefficient is now
$f''(x_1)$ times the displayed constant. Along $x_2=0$ the
action of $B$ still cannot leave $v_2$. The action of $A$ has
order at least $\operatorname{ord}_0 f-1$ in $x_1$, one higher
than the first nonzero Taylor coefficient of $f''$. Thus even
after arbitrary linear changes of lifts the bracket with a
lift of $B$ is injective on this infinite-dimensional space.

[Independent calculation and the noncentral test](../../../notes/reviews/2026-12-13-flux-extension.md)


For the consequences on physical currents see the
[commuting action and extracted states](current-extension.md).

## Exact replay

Run `python3 -B extension.py | cmp - extension.json` in this directory.
The script expands exterior products with left derivatives, reduces
the inverse radial coordinate by its defining relation and tests (3).
It checks 64 pairs of the projective types for zero angular output.
Another 576 tests include odd coefficients and degrees one through
three in $(w,v)$. The two entries per degree pair count all tests
and the nonzero expressions before reducing to Laurent classes.
