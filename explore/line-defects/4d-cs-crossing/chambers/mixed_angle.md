# Finite transverse-angle sums of mixed Wilson chambers

Take the [eighteen mixed diagrams](../fourth/paired.md), allowing
the same arbitrary endpoint derivatives as in the
[perpendicular calculation](path_jets.md). Keep the order and
the three slots on one line fixed. Sum over all six orders of
the individual slots of the other line with unchanged vertex
labels, **before color**. This is an ordinary unrestricted
Gaussian on one side of the graph. It also computes the terms
where one side of the angular recurrence has no boundary
selection. All formulas here hold at each $c=\cos\theta$
with $-1<c<1$, including all nonzero cosines.

The two extreme positions of the direct exchange have strict
sign $\operatorname{sgn} c$ after extracting the jet sign and
spectral factor. For each position separately, these sums have
a finite expression in iterated integrals on the single curve
$$
       \mathcal E_c:\quad y^2=(1+a^2)^2-c^2(1-a^2)^2 .        \tag{1}
$$
At $0<|c|<1$ this is a double cover with four distinct branch
points, hence genus one. We use the positive branch from
$a=0$ to $a=1$. The same curve suffices for all individual
contributions with at least one whole-plane term, without
summing the Taylor series. The weight bound is seven for these
after multiplication by $\pi^3\xi^{4+J}$, or six for the
six-order sums after multiplication by $\pi^2\xi^{4+J}$.
The finite pole sets described below are independent of
the derivative counts.

## 1. The Gaussian and the actual order sums

Use (4) of the [angular calculation](path_taylor.md).
First integrate over all orders on A. Fix any order on B.
Retain $\sigma=\sqrt{1-c^2}$, and put
$$
 \rho=v^2/(WQ),\qquad e=\sqrt{1-c^2\rho},\qquad
 k=e/\sigma .
$$
In the [angle coordinates](double_angle.md#2-two-ratios-determining-the-angles)
one has $\rho=1/L^2$, $L>1$. Set
$$
 \psi(q)=\arctan(k/q),\qquad
 B(q)=(1-\rho)\psi(q)+\frac{\sigma^2\rho}{2}\sin(2\psi(q)).
$$
The three positions of the direct exchange on B use the
following factors for leaf order $0,1$.
$$
 \mathcal B_0=B(u),\qquad
 \mathcal B_1=(1-\rho)\pi-B(u)-B(w),\qquad
 \mathcal B_2=B(w).
                                                               \tag{2}
$$
For the reversed leaf order reverse this triple, with no
change to the attached currents. Write $\xi=z_A-z_B$ and
use the original derivative counts $J_A,J$ in every order.
The six-order sum for position $j$ is
$$
 \boxed{
 \frac{(-1)^{J_A}(3+J)!\,c}{16\pi^2\xi^{4+J}}
 \int_{\rm pr}\frac{z^2 C Z}{G^4\sqrt{WQ}}\,
                  \prod_i (H_i/G)^{j_i}\,\frac{\mathcal B_j}{e^3} .
 }                                                           \tag{3}
$$
Here $C=G-zZ$ and $H_i/G$ are the six current fractions
in (11) of the [perpendicular calculation](path_jets.md).
The index $j$ in (2) and (3) denotes a position, independent
of the jet indices $j_i$. For an unrestricted second line,
exchange the two lines by the resistance permutation
$(x,y)\leftrightarrow(t,s)$. This includes the corresponding
exchange of current labels and leaves the extracted sign
and spectral power unchanged. The angular convention is
unchanged since exchanging lines reflects the horizontal
coordinates and exchanges the original three propagator
pairs in this signed Gaussian.

To prove (3), in the direct-relative coordinates of
[the two-plane calculation](double_angle.md) write
$\delta=(-1,1)$ and normalize both two-dimensional quadratic
blocks to Euclidean norm. Choose the first axis on each so
the leaf difference has positive first coefficient and zero
second coefficient. In the notation of that proof
$$
 \delta A^{-1} F=-v\delta/W,\qquad
 \delta B^{-1} F^t=-v\delta/Q .
$$
Consequently the mixed block in the normalized orthogonal
bases is diagonal with entries $-\sqrt{\rho},-1$, choosing
simultaneous direct displacement with the same sign on
both second axes. The second absolute value is one by the
two eigenvalues proved there, and the minus sign follows by
evaluating $\mathcal F$ on the two direct directions.
The normalized product of the two leaf-difference insertions
including $\eta$ is $\sqrt\rho$ times the first coordinates
multiplied. Integrating the A plane leaves the B exponent
$$
              -e^2 X^2-\sigma^2 Y^2
$$
in first and second coordinates $X,Y$, and the bracket of
(4) becomes $c/2-\sigma^2c\rho X^2$ by the conditional mean
$c\sqrt\rho X$ on A.

At zero cosine the B order with the direct exchange first
and leaf order $0,1$ has one boundary at $X=0$ and angle
$\arctan(1/u)$. Indeed its off-diagonal is $b$, giving
$\sqrt{GQ}/b=1/u$ in the angle chart. After scaling the
two axes by $e,\sigma$ the angle from the second axis becomes
$\psi(u)$. The last order gives $\psi(w)$ at the opposite
extreme. In polar coordinates of the scaled plane, the
normalized radial mean of the squared radius is one. The
angular mean integrated up to angle $\psi$ is therefore
$$
 \int_0^\psi\left(\frac c2-
        \frac{\sigma^2 c\rho}{e^2}\sin^2\varphi\right)d\varphi
  =\frac{c}{2e^2}
        \left((1-\rho)\psi+
               \frac{\sigma^2\rho}2\sin(2\psi)\right).
$$
The middle order completes the half-plane. Simultaneous
negation of the two B coordinates leaves the conditional
weight invariant and reverses the list of all three slots.
This gives (2). The whole-plane normalization
$\pi^2/(G\sqrt{WQ}\sigma e)$ receives the angular factor
$1/(2\pi)$ times the last integral. With the prefactor in
(4) this proves (3). Since both extreme factors are
pointwise positive, their strict sign follows for every
derivative word. All these sums vanish at $c=0$.
The middle position also has the same strict sign for
$c\ne0$ on the contribution of the region $L^2\ge1+\sigma^2$,
by the pointwise bound on the angular integrand.

If only the order of leaves on A is fixed and the placements
of its direct slot are summed, then the odd part of that
three-order sum is half of (3). Indeed reversing the three
A slots negates both A differences, taking $c$ to $-c$
with a minus sign on the bracket. This reversal exchanges
the two leaf orders. The two sums partition the six orders.

## 2. The terms of a single chamber fixed by (3)

For a specified order on A let $\phi_A$ be its unperturbed
angle as in the [two-angle proof](double_angle.md).
At every power in the angular series the terms for which
the A pair undergoes no boundary selection in the recurrence
(5) are precisely $\phi_A/(2\pi)$ times the A whole-plane
terms. Keep this factor **inside** (3). The same holds for B
by the exchange of lines. The overlap is the
[double-angle contribution (1)](double_angle.md).
Thus inclusion and exclusion of these three finite-angle
expressions evaluates all terms in an individual chamber
with at least one unrestricted Gaussian moment. No claim
about the remaining term with boundaries on both sides
is used in this calculation.

For convergence and resummation on the real interval, these
expressions are directly given by the corresponding Gaussian
integrals with bounded angle fractions independent of $c$.
The cross quadratic block has operator norm one, so on
$|c|\le r<1$ the real part of the exponent bounds a Gaussian
of precision $1-r$ after the Euclidean normalizations.
The remaining absolute majorant is a constant times the
integrable bare density in (3), as in the
[mixed moment estimate](path_taylor.md#2-taylor-recurrence-for-the-mixed-chambers).
Consequently the stated contributions are analytic on the
unit disk and are determined there by the restricted Taylor
terms.

## 3. Reduction to one algebraic curve

We use the positive coordinates $U,V,u,w,L$ from (2) of
the [double-angle calculation](double_angle.md). After
simultaneously exchanging $(U,u)$ with $(V,w)$ when needed,
the only possible first angle is $\arctan(L/U)$. For the
second factor, with $q=u$ or $q=w$, the possibilities now
are a constant, $\psi(q)$ and
$$
             \sin(2\psi(q))=\frac{2kq}{q^2+k^2}.
$$
The overlap also permits $\arctan(1/q)$. All the extra
factors depend only on $q,L$. In particular the first three
integrations of the double-angle proof in $V$, the variable
opposite $q$, and $U$ apply unchanged. The exclusion of the
two spurious differences in that proof concerns the inner
variables only and therefore persists here.

Put
$$
 q=\frac{2b}{1-b^2},\qquad L=\frac{1+a^2}{1-a^2},
                \qquad 0<a,b<1.
$$
At fixed $a$ the $b$ integration has the last alphabet of
the double-angle proof and the preimages of $\pm\mathrm i k$.
Those are
$$
 \frac{\pm\mathrm i\pm\sqrt{k^2-1}}{k},
 \qquad
 k=\frac{y}{\sigma(1+a^2)},\qquad
 \sqrt{k^2-1}=\frac{2|c|a}{\sigma(1+a^2)} .
$$
The four independent sign choices are used. All letters are
rational on (1) with coefficients in $\mathbb Q(\mathrm i,c,\sigma)$.
No extra letter meets $0<b<1$. The angular initial value
at $b=0$ is $\pi/2$. Partial fractions in $b$ and the
moving-word rule thus leave the last $a$ integration over
the stated curve.

For clarity, by finite iterated integrals on (1) we mean
integrals on $0<a<1$ on the indicated branch in path order,
of products of rational differentials in $a,y$, including
the logarithmic differentials of nonzero letter differences.
At most the outermost differential needs a general rational
coefficient. The allowed pole set is the union of zeros
and poles of the following finite list and the points over
infinity, with identically zero functions omitted.

1. $a,1\pm a,1\pm\mathrm ia,a^2\pm\mathrm i$ and $y$.
2. Differences among $0,1,-1,\pm\mathrm i$,
   $\pm\mathrm i(1+\epsilon a)/(1-\epsilon a)$
   for $\epsilon=1,-1,\mathrm i,-\mathrm i$, and the four
   additional letters just given.

Rational derivatives in the moving-word equations may also
use $1/y$ since $2y\,dy=d(y^2)$. No new finite locations
are needed. At $a=0$ all additional letters limit to
$\pm\mathrm i$ and coalesce away from the interval. The
initial values therefore still use fourth-root constants.
Moving-letter collisions off the integration interval are
regular in the combined expression. For example when $k=L$
two nonreal poles can agree. One may use a common detour
on the curve or combine the local Laurent series before
evaluation. At the actual endpoints take the constant
terms after expanding in $a$ and $1-a$, using the positive
branch and the cutoffs of the double-angle proof.
The preceding convergence bound guarantees that the combined
limit is the physical integral.

Each of the five integrations contributes at most one
letter, with at most two original angular factors, or one
for (3). Multiplication by the stated power of $\pi$ and
the spectral power removes all inverse periods. This
proves the asserted length bounds. At zero cosine the
curve degenerates to the rational case and the actual
sums in (3) vanish.

## 4. Fix both relative orders and free just one direct slot

There is a more refined finite computation. Keep the A leaves in
the listed order $0,1$ but sum over the three positions of their
direct slot. Fix all three positions on B. In the notation of (2)
put
$$
 \kappa=\sqrt\rho=1/L,\qquad r=c\kappa,\qquad
 D(X)=c(1-\rho)\arcsin(rX)-
                  \sigma^2\kappa X\sqrt{1-r^2 X^2},\qquad
 X_q=\frac q{\sqrt{q^2+k^2}}.
$$
Here $D$ names only this elementary function. Define
$$
 \mathcal D_0=D(1)-D(X_u),\qquad
 \mathcal D_1=D(X_u)+D(X_w),\qquad
 \mathcal D_2=D(1)-D(X_w).
$$
For B leaves in order $0,1$, the scalar summed over the
three A positions is
$$
 \boxed{
 \frac{(-1)^{J_A}(3+J)!}{32\pi^2\xi^{4+J}}
 \int_{\rm pr}\frac{z^2 C Z}{G^4\sqrt{WQ}}\,
        \prod_i(H_i/G)^{j_i}\,
              \frac{c\mathcal B_j+\mathcal D_j}{e^3} .
 }                                                             \tag{4}
$$
For the reversed relative order of B replace the numerator
in the last fraction by $c\mathcal B_{2-j}-\mathcal D_{2-j}$.
Reversing the A order alone negates the $\mathcal D$ term.
The two-line interchange also applies here. Thus (4) evaluates
every row or column sum of either three-by-three array of
interleavings at arbitrary transverse angle.

To derive the extra term let $T$ be the first normalized
coordinate on A. Given $X,Y$ on B, the density of $T$ is
$\exp(-(T-rX)^2)/\sqrt\pi$. We require $T>0$. The bracket
in (4) of the mixed recurrence then gives the conditional
integral
$$
 \frac c4(1-2\sigma^2\rho X^2)
      (1+\operatorname{erf}(rX))-
           \frac{\sigma^2\kappa X}{2\sqrt\pi}\exp(-r^2X^2),
$$
where $\operatorname{erf}(s)=2\int_0^s e^{-t^2}dt/\sqrt\pi$.
The term independent of the error function and the exponential
gives half of (3). For the rest use $X=R\sin\varphi/e$ on
the scaled B plane, with radial probability
$2R\exp(-R^2)dR$. At $t=r\sin\varphi/e$ the radial means of
$\operatorname{erf}(tR)$ and $R^2\operatorname{erf}(tR)$ are
$$
 \frac{t}{\sqrt{1+t^2}},\qquad
 \frac{t}{\sqrt{1+t^2}}+\frac{t}{2(1+t^2)^{3/2}} .
$$
These follow by integration by parts. The mean of
$R\exp(-t^2 R^2)$ equals $\sqrt\pi/(2(1+t^2)^{3/2})$.
Combining gives
$$
 \frac{\kappa\sin\varphi}{4}
  \left(\frac1{\sqrt{1-r^2\cos^2\varphi}}
            -\frac{2\sigma^2}{e^2}\sqrt{1-r^2\cos^2\varphi}\right)
       =-\frac1{4e^2}\frac{d}{d\varphi}D(\cos\varphi).
$$
On the B half-plane the angle from the second axis runs
from zero to $\pi$, divided at $\psi(u),\pi-\psi(w)$.
The function $D$ is odd. This proves (4) and the reversal
rule. At $c=0$ the factor in (4) is $-\kappa$ times
$1-X_u,X_u+X_w,1-X_w$, respectively, agreeing with
[the perpendicular formula](path_jets.md#4-the-eighteen-interleavings)
since $X_u=b/\sqrt{SZ}$ and $X_w=(Z-b)/\sqrt{TZ}$ there.

In particular after removing the spectral factor and the jet
sign the same-order extreme sums are **strictly negative**
for $-1<c\le0$. Indeed the $c\mathcal B$ term is nonpositive.
At negative cosine one can also read the strict sign directly
in the original conditional integrand
$c/2-\sigma^2\kappa TX$ on $T,X>0$. At zero the second term
is strictly negative. The reversed relative order has the
opposite sign on $0\le c<1$.

## 5. Finite curve reduction for the three-position sums

We give the reduction for every word at fixed $0<|c|<1$.
At $c=0$ use the right-angle formulas. The additional term
in (4) needs a second fixed quartic in the variable $b$,
$$
  Y(b)^2=f(b)=(1-b^2)^2+4\sigma^2 b^2,
$$
and a finite algebraic cover in the last variable $a$.
Use the positive value on $0\le b\le1$. The two equalities
$$
 \begin{aligned}
 \arcsin(rX_q)&=\arctan
       \frac{r q}{e\sqrt{q^2+\sigma^{-2}}},\\
 X_q\sqrt{1-r^2X_q^2}
      &=\frac{e q\sqrt{q^2+\sigma^{-2}}}{q^2+k^2}
 \end{aligned}                                                  \tag{5}
$$
show that only one irrational letter is needed in any one
$b$ word. Indeed the derivative of the angle in $q$ is
$r k^2/[e(q^2+k^2)\sqrt{q^2+\sigma^{-2}}]$.
After substituting $q=2b/(1-b^2)$ it is a rational
differential divided by $Y(b)$, and its starting value is zero.
The other term of (5) is rational times $1/Y(b)$ as well.
The $D(1)$ term has only an $a$ angle, $\arcsin(c/L)$, with
differential on (1) and initial value $\arcsin c$ at $a=0$.
This last constant can alternatively be represented by its
integral from $a=1$, where the angle vanishes.

Use the same first three integrations as in Section 3.
The contributions carrying (5) do not carry the first angle
$\alpha$ of the two-angle proof. Hence they start the $b$
step at weight at most three before (5). Integrating in $b$
gives words on $(0,1)$ of length at most five with at most
one differential $g(b)\,db/Y(b)$. All other letters are
rational. The coefficients of rational functions in $b$
are rational on (1), and their poles in $b$ are in the
finite list of Section 3.

Here is an explicit finite procedure for carrying out that
step **uniformly in $a$**. For each moving pole $p=p(a)$
in the list adjoin $Y(p)$ to the field of (1). In fact the
following two extra square roots suffice,
$$
 \sqrt{(1-a^2)^2-\sigma^2(1+a^2)^2},\qquad
 \sqrt{(1+a^2)^2-\sigma^2(1-a^2)^2}.
                                                               \tag{6}
$$
To see this, the preimages of $q=\pm\mathrm iL$ or
$\pm\mathrm i/L$ use
$Y(p)^2=(1-p^2)^2(1+\sigma^2 q^2)$.
For $q=\pm\mathrm i k$ the second factor is $c^2/L^2$.
Fixed letters give only constant square roots as
$Y(0)^2=1$, $Y(\pm1)^2=4\sigma^2$ and
$Y(\pm\mathrm i)^2=4c^2$.
We use a branch of each square root over a generic base point
and continue it while varying $a$. The degree over the rational
$a$ line is at most eight regardless of the jet counts.

Ordinary rational letters reduce as before by partial fractions
and integration by parts. Normalize the remaining possible
irrational differential to a linear combination of
$$
 b^j\frac{db}{Y(b)}\quad(0\le j\le2),\qquad
       \frac{Y(p)\,db}{(b-p)Y(b)}.                            \tag{7}
$$
For a pole of order $n>1$ subtract a multiple of
$d_b(Y(b)/(b-p)^{n-1})$. Its leading coefficient over
$1/Y(b)$ is $-(n-1) f(p)$, nonzero at generic $a$.
For degree $n\ge3$ in the polynomial part use
$d_b(Y(b)b^{n-3})$ with leading coefficient $n-1$.
A total derivative inside the ordered simplex goes to an
endpoint value or a contraction with a neighboring differential.
The latter shortens the word, with a rational factor or
a rational factor times $1/Y(b)$, since $Y(b)^2=f(b)$.
Thus the reductions terminate by induction on word length.
All endpoint manipulations use the joint expansion through the
required order, with $Y$ analytic and nonvanishing at zero
and one.

Differentiate the normalized words in $a$. Variation of an
ordinary moving letter gives a total derivative in $b$,
hence shorter words. For the second kind of letter listed
in (7) the derivative with respect to its position is
$$
 \partial_p\frac{Y(p)\,db}{(b-p)Y(b)}
 =-\frac{1}{Y(p)}\,d_b\frac{Y(b)}{b-p}
   +\frac1{Y(p)}
     \left(\frac{f'(p)+f'(b)}{2(b-p)}
           +\frac{f(p)-f(b)}{(b-p)^2}\right)\frac{db}{Y(b)} .
                                                               \tag{8}
$$
The bracket is a polynomial of degree at most two by Taylor
expansion at $p$. The unreduced-length term therefore replaces
a moving normalized letter by a fixed one. More precisely,
to count the cost of variation, let $m$ be the length of a
word containing one of (7). A fixed irrational letter gives
no derivative of its own. When an ordinary moving slot adjacent
to the fixed letter is differentiated and contracted, the result
can contain a moving slot of (7) at length $m-1$. Conversely
(8) produces a fixed one at length $m$. Thus a uniform upper
bound on the number of successive variations is $2m$,
by assigning bounds $2m-1$ for a fixed irrational slot,
$2m$ for a moving one, and $m$ for entirely ordinary words.
Variation of the word is always a sum of strictly lower-bound
words times rational differentials on the cover. Differentiating
external rational multipliers is unnecessary, as they stay in
the outer integration.

At $a=0$ the moving letters approach $\pm\mathrm i$ away
from the interval of integration and with $f(\pm\mathrm i)\ne0$.
Thus the initial data of the normalized words are fixed
iterated integrals on the $b$ quartic with positions among
$0,\pm1,\pm\mathrm i$, of length at most five. The ordinary
part includes the initial values already described in
Section 3. All subsequent integrations are iterated rational
differentials on the cover (1), (6), of length at most eleven
including the last $a$ integration. Only zeros and poles of
the listed functions, $f(p)$ and the adjoined square roots
need to be added to the endpoint set of Section 3. The
rational differentials can have higher poles. Along the open
interval continue around apparent singularities of the
reduction with a common detour, returning to the original
integral on its positive branch. This is legitimate since
the original $b$ letters remain off the open interval,
and their integrals are locally analytic even when two
letters agree or a pole meets a nonreal branch point.
Endpoint limits of the combined expression give (4) by
absolute convergence. The procedure works as well if two
adjoined roots become dependent at the specified cosine,
using the component obtained by continuation.

The upper bounds specify a finite algorithm with two
one-dimensional paths. They concern the row and column
sums and the named unrestricted contributions. The
individual contribution requiring a boundary on both sides
is outside this formula.

[Algebraic checks](mixed_angle.py) · [Output](mixed_angle.json)
