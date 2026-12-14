# Two angular factors in every mixed fourth-order chamber

Use the [mixed recurrence](path_taylor.md#2-taylor-recurrence-for-the-mixed-chambers).
We evaluate the part with two angular factors at **all** Taylor
orders and all holomorphic endpoint derivative orders. Its
coefficients after extracting $\pi^{-3}\xi^{-4-J}$ have level
eight and weight at most seven in the
[iterated integral convention](path_jets.md).
This part occurs only at odd Taylor orders.

For the remaining terms at odd orders use the
[one-angle calculation](../../../../notes/reviews/2026-12-13-odd-path.md)
and [integer boundary calculation](path_taylor.md).
Consequently the **entire** odd part, coefficient by coefficient,
lies at level 24 through weight seven with the displayed prefactor.
This concerns signed individual graphs before the color or
coupling factors.

## 1. An exact angular generating factor

Retain $A,B,F,L,K,\eta,\lambda,\mu$ from the mixed recurrence
in this section only. Put $\rho=v^2/(WQ)$. Let $\phi_A,\phi_B$
be the two quadrant angles of (5), explicitly
$$
 \phi_A=\arctan(\sqrt{GW}/A_{12}),\qquad
 \phi_B=\arctan(\sqrt{GQ}/B_{12}).
$$
The part of each moment with no boundary selections is obtained
by replacing the two quadrants by whole planes and multiplying
by $\phi_A\phi_B/(4\pi^2)$. Indeed the no-boundary recurrence
is identical on a plane and a quadrant up to the respective
moments of degree zero, whose ratio is the angle divided by
$2\pi$. This replacement is made on Taylor coefficients.

After replacing the quadrants, use leaf coordinates relative
to the direct exchange on each plane. The coordinate changes
have absolute determinant one. In these coordinates $A,B,F$
are the first two rows and columns of their corresponding
three-by-three matrices, and $L,K$ use the row
$\delta=(-1,1)$. Direct multiplication gives
$$
 A^{-1}F=-\frac1W\begin{pmatrix}s+v&t\\s&t+v\end{pmatrix},\qquad
 B^{-1}F^t=-\frac1Q\begin{pmatrix}y+v&x\\y&x+v\end{pmatrix}.
$$
Their product has eigenvalues $1,\rho$ with left eigenvector
$\delta$ for $\rho$, and $\delta B^{-1}\delta^t=Z/(GQ)$.
For the Gaussian including the cross term $2c\lambda^t F\mu$,
the whole-plane integral of one is
$$
 \frac{\pi^2}{G\sqrt{WQ}\sqrt{1-c^2}\sqrt{1-c^2\rho}}.
$$
The normalized expectation of $\eta LK$ is
$c\rho/[2(1-c^2\rho)]$ by the off-diagonal inverse block and
$\eta=vG/Z$. Thus the expectation of the bracket in (4) is
$c(1-\rho)/[2(1-c^2\rho)]$.
Including the sine outside the integral and the angle ratio
cancels the two whole-plane factors of $\pi$. The resulting
part of the scalar is exactly
$$
 \boxed{
 \frac{(-1)^{J_A}(3+J)!}{32\pi^3\xi^{4+J}}
 \int_{\rm pr}\frac{z^2 C Z}{G^4\sqrt{WQ}}
 \prod_i(H_i/G)^{j_i}\,
   \phi_A\phi_B\frac{c(1-\rho)}{(1-c^2\rho)^{3/2}}
 } .                                                          \tag{1}
$$
Here $C=G-zZ$, with the six shares from (11) in
[the perpendicular proof](path_jets.md). At $c^{2n+1}$ replace
the last factor by
$(1-\rho)\rho^n(2n+1)\binom{2n}n/4^n$.
The moments are absolutely convergent by the bound after (5)
of the mixed recurrence.

## 2. Two ratios determining the angles

Use the [one-angle coordinates](../../../../notes/reviews/2026-12-13-odd-path.md)
at $Q=1$. Write $L=\sqrt{1+\tau}>1$ and
$$
 U=P+u,\qquad V=R+w,\qquad d=u+w,\qquad \Delta=U+V,\qquad
 D=(1-uw)\tau-(U-u)(V-w).
$$
Thus $u,w>0$, $uw<1$, $u<U<uL^2$, $w<V<wL^2$, $D>0$.
The corresponding resistances are
$$
 x=(U-u)/\Delta,\quad y=(V-w)/\Delta,\quad v=d/\Delta,
 \qquad
 t=\frac{d(uL^2-U)}{\Delta^2},\quad
 s=\frac{d(wL^2-V)}{\Delta^2},\quad z=D/\Delta^2 .
$$
In particular
$$
 W=\frac{d^2 L^2}{\Delta^2},\quad
 Z=\frac{d^2\tau}{\Delta^2},\quad
 G=\frac{d^2\tau^2}{\Delta^4},\qquad
 a/Z=U/\Delta,\quad b/Z=u/d,\quad\rho=1/L^2 .
$$
The projective volume factor in $U,V,u,w,\tau$ is
$2\tau^2 d^3/\Delta^9$. Combining it with the rational weight
of (1) gives after $d\tau=2L\,dL$
$$
 \frac{4 D^2(\tau-D)}{\tau^4 d^2\Delta^2}\,dU\,dV\,du\,dw\,dL.
                                                               \tag{2}
$$
The six shares are
$$
 \frac D\tau\left(\frac V\Delta,\frac U\Delta,
                   \frac w d,\frac u d\right),
 \qquad 1-D/\tau,\quad 1-D/\tau .
$$

The first three possible angles are
$$
 \alpha=\arctan(L/U),\qquad
 \alpha'=\arctan(L/V),\qquad \pi-\alpha-\alpha',
$$
and the second three are
$$
 \beta=\arctan(1/u),\qquad
 \beta'=\arctan(1/w),\qquad \pi-\beta-\beta'.
$$
Indeed for any of the two zero-row-sum blocks let $p,q,r$
be the three positive magnitudes off the diagonal. The
minor is $pq+pr+qr$, and the three positive arctangents of
its square root divided by $p,q,r$ sum to $\pi$ by the
tangent addition formula. The two indicated ratios on
each line follow by substitution. Thus after expanding the
angles, exchange $(U,u)$ and $(V,w)$ if necessary. It suffices
to retain $\alpha$ or a constant on the first line, and
$\beta,\beta'$ or a constant on the second. Keep the original
current product under the same exchange of coordinates.

## 3. First integration and the two domains

At fixed $U,u,w,L$ the limits in $V$ are
$$
 w<V<\begin{cases}
 wL^2 & wU<1,\\
 w+(1-uw)\tau/(U-u)& wU>1.
 \end{cases}
$$
The difference of the upper bounds changes sign at $wU=1$.
Integrate (2) and the shares using $\Delta$ as variable.
Since $V/\Delta=1-U/\Delta$ and
$D=(1-uw)\tau+(U-u)(U+w)-(U-u)\Delta$,
each Laurent monomial in this primitive before integration
has the form
$$
 (U-u)^j\Delta^{j-k-2}\quad(j,k\ge0)
                                                               \tag{3}
$$
times a polynomial in $U,u,w$ with denominators only $d$
and factors in $L$ from $L,\tau$. The lower and first upper
limits in $\Delta$ are $U+w,U+wL^2$. The second upper limit is
$$
     N/(U-u),\qquad N=(U-u)(U+w)+(1-uw)\tau .
$$
In a power term its substitution leaves $(U-u)^{k+1}$
times an integer power of $N$. Thus no pole in $U-u$
is introduced. In the logarithmic case $j=k+1$ separate
$\log N$ and $-\log(U-u)$. In particular no term needs
**both** of those logarithms in its integrand.

Here are the two integrations after $V$, depending on the
second angle.

* For $\beta$ retain $u>0$ and integrate $w$ on
  $(0,1/u)$ split at $1/U$, then $U$ on $(u,uL^2)$.
* For $\beta'$ retain $w>0$ and integrate $u$. If
  $0<U<1/w$, its interval is $(U/L^2,U)$. If
  $1/w<U<L^2/w$, it is $(U/L^2,1/w)$. Integrate $U$
  over these two respective intervals.

At intermediate endpoints individual expressions may have
divergent primitives when the rational terms are separated.
Use a common cutoff before taking the coefficient of the zeroth
power and zeroth logarithm, as in [the integration rules](path_jets.md).
The original integrals have finite absolute mass, and the
original finite choices of angle terms are absolutely bounded
by constant multiples of (2) before expanding the shares.
All first two integrations at fixed outer variables have
finite ranges and positive denominators on their interiors.

## 4. Keeping the relevant letter differences

In the $\beta'$ case put $h=u+w$ in the second integration.
Then
$$
 N=Q_+-(U+wL^2)h,\qquad
 Q_+=(U+w)^2+\tau(1+w^2).
$$
For $U>1/w$ the two $h$ endpoints are
$(U+wL^2)/L^2,(1+w^2)/w$.
The pole of $N^{-1}$ meets neither endpoint in the interior.
The $U$ letters in terms involving $N$ are
$$
 -w,\quad -wL^2,\quad 1/w,\quad L^2/w,\quad
 \pm\mathrm i L,\quad -w\pm\mathrm i\sqrt{\tau(1+w^2)} .
                                                               \tag{4}
$$
For example $N$ evaluated at the lower $h$ endpoint gives
$\tau(U^2+L^2)/L^2$ and at the upper one it gives
$(U+w)(Uw-1)/w$. For $\log(U-u)$ keep it separate
as instructed after (3). It adds at most the letter zero
to the list **without** the last pair of roots.
The first $U$ interval also uses only that shorter list with
zero. These statements follow by taking differences of the
two $h$ endpoints and the poles at $0$ and the single linear
root relevant to each term. The letters $\pm\mathrm iL$ also
give the kernel of $\alpha$.

There is a necessary restriction on (4). The two roots of
$Q_+$ must never be paired with the upper endpoint $e=L^2/w$.
Here is the explicit reduction proving that assertion. Put
$\ell=1/w,\ p=U+wL^2,\ Q'=2(U+w)$, so $N=Q_+-ph$.
Use the two vector fields
$$
 D_1=\partial_U-\frac h p\partial_h,\qquad
 D_2=\partial_U+\frac{Q'-h}p\partial_h .
$$
Then $D_1N=Q'$, $D_1 h=-h/p$, $D_2N=0$ and
$D_2 h=(Q'-h)/p$. For an integrand with a factor
$N^{-k}$, $k>1$, replace that factor by
$D_1(N^{1-k})/[(1-k)Q']$ and integrate by parts in the
two variables. The $N$ pole order drops and the $h$ pole
order does not increase. Likewise for $h^{-j}$, $j>1$, use
$$
 h^{-j}=\frac{pD_2(h^{1-j})}{(1-j)Q'}+\frac{h^{1-j}}{Q'} .
$$
This reduces its order without affecting the $N$ pole order.
The only new rational denominators are $p,Q'$ and $U^2+L^2$
from differentiating $\alpha$. On the upper and lower $h$
boundaries one simply substitutes the endpoints above into
the two fluxes, including the derivative of the moving
boundary. No $Q_+$ denominators occur there. At $U=e$ the
$h$ interval is empty and both $h,N$ are positive at its
single point. For the other end use $U=\ell+\epsilon$ until
taking the finite part. The two $h$ poles there have distinct
limits, since
$Q_+(\ell)=(1+w^2)(1+w^2L^2)/w^2$.
Thus that endpoint uses only these factors, the leading
coefficients of the displayed $h,N$ boundary values and
their mutual differences.

After reduction, a polynomial in $h$ divided by $hN$ has
only its constant-in-$h$ term requiring both poles. The
others reduce by division by $N$ with only $p$ in the
denominator of the quotient. Write $h_1=p/L^2$,
$h_2=(1+w^2)/w$ and set
$$
 R(U)=\frac{N(h_2)h_1}{N(h_1)h_2},\qquad F(U)=\log R(U).
$$
The integral of $1/(hN)$ equals $-F(U)/Q_+$.
Thus the two exceptional poles in $U$ are simple and occur
only with the factor $F$. The same statement applies to terms
$h^n\log N$ for $n\ne-1$ by integration by parts in $h$ first.
For $n=-1$ put $J(U)=\int_{h_1}^{h_2}\log N\,dh/h$.
Its derivative has exceptional part $-F(U)\,d\log Q_+$,
by differentiating under the integral or using the real
dilogarithm primitive below. Its initial value $J(e)$ is zero.
Here $J$ multiplies a polynomial in $U$ and possibly $\alpha$.
Integrating the polynomial by parts in $U$ leaves $J'$ or
$J$ times the derivative of $\alpha$. This requires no higher
poles of $Q_+$.

To see exactly which differences can enter, use word order
from $e$ toward $\ell$. Let $a$ be either root of $Q_+$.
In a simple-pole term $F(U)\,dU/(U-a)$ the first two
letters are $d\log R$ and $d\log(U-a)$, since $R(e)=1$.
Any factor $\alpha(U)$ can be written as
$\alpha(\ell)-\int_U^\ell d\alpha$, putting the extra letter
after those two. The $J$ term has the same initial pair,
followed by ordinary letters. In varying these words, the
only way $a$ can become the first letter is by deletion
of $d\log R$. The coefficient of that deletion, up to
orientation, is
$$
 d\log\frac{R(a)}{R(e)}=0 .
$$
Indeed this is the moving-letter rule summed over the zeros
and poles of $R$, and at $U=a$ both values of $N(h)/h$
equal $-p$. All other deletions either preserve the initial
pair or remove $a$. This proves the restriction recursively,
including all shorter words. Thus the potentially extraneous
factor $Q_+(e)$ is absent throughout.

In the $\beta$ case use $h=u+w$ again. Now
$$
 N=Q_-+p h,\qquad
 Q_-=(U-u)^2+\tau(1+u^2),\qquad p=U-uL^2.
$$
The $N$ interval has endpoints $h_1=(1+Uu)/U$ and
$h_2=(1+u^2)/u$. We claim the two $U$ lists needed are
$$
 \begin{aligned}
 &u,\quad uL^2,\quad -1/u,\quad \pm\mathrm i L,\quad
          u\pm\mathrm i\sqrt{\tau(1+u^2)},\\
 &u,\quad uL^2,\quad -1/u,\quad \pm\mathrm i L,\quad 0.
 \end{aligned}                                                 \tag{5}
$$
In particular the last two roots of the first line need never
be paired with zero. The $V=w$ endpoint can be evaluated on
the full $w$ interval, and the $V=wL^2$ endpoint on $(0,1/U)$.
Both give only the second list. The same holds for the separated
$\log(U-u)$.

For the remaining terms, first consider rational functions
of $h$ with poles at $0$ and $-Q_-/p$. The polynomial quotient
in $h$ uses only powers of $p$ as new denominators. Reciprocal
powers of $h$ or $N$ in the primitive yield no zero letter
in $U$, since
$$
 N(h_1)=\frac{(U-u)(U^2+L^2)}{U},\qquad
 N(h_2)=\frac{(U-u)(1+Uu)}u .
$$
For the simple poles write the combined primitive as a multiple
of $\log(N/h)$ and another of $\log h$. The second coefficient
is the coefficient of $h^{-1}$ at infinity in the original
rational function. It has no denominator $Q_-$ since expansion
at infinity divides only by $p$. The first logarithm contains
no zero letter in $U$. This proves the separation for rational
terms. In terms $h^n\log N$ the multiplier before integration
also has no $Q_-$ denominator. For $n\ne-1$ integrate by parts,
leaving a rational integral of the preceding type.

Finally for $n=-1$ use
$$
 \int\log N\,\frac{dh}h
 =\frac{\log^2 h}{2}+\log(-p)\log h+
       \operatorname{Re}\operatorname{Li}_2\!\left(-\frac{Q_-}{ph}\right).
$$
The dilogarithm is continued from one on the real axis using
$d\operatorname{Re}\operatorname{Li}_2(z)
=-\log|1-z|\,d\log z$ for $z>1$.
At either endpoint put $z=-Q_-/(p h_i)$.
Then $1-z=N(h_i)/(p h_i)$ uses neither zero in $U$ nor
a root of $Q_-$. The differential $d\log z$ is a **sum**
of logarithmic differentials, each involving at most one
of these two types. This yields a sum of words in the two
separate lists. The initial value at $U=u$ is $\zeta(2)$
at both endpoints. No root of $Q_-$ occurs in a rational
multiplier of this dilogarithm. This proves (5).

## 5. The last two integrations

For the retained positive variable $q$ (either $u$ or $w$)
the differences of the $U$ letters and endpoints in each
allowed list, with the restriction just proved, give
$$
       0,\quad \pm\mathrm i,\quad
       \pm\mathrm iL,\quad \pm\mathrm i/L
                                                               \tag{6}
$$
on adjoining $\sqrt{1+q^2}$ and $\sqrt\tau$.
For example
$$
 \left.(Q_+)\right|_{U=1/w}
   =\frac{(1+w^2)(1+w^2 L^2)}{w^2},\qquad
 \left.(Q_-)\right|_{U=\mathrm iL}=(Lu-\mathrm i)^2.
$$
The last pair of roots in (4) or (5) is never tested
against $U=0$. For the initial values of $\alpha$ take
$U=u$ or $U=1/w$ on the indicated intervals, giving
$\arctan(L/u)$ or $\arctan(Lw)$, and $\pi/2$ at zero.
The kernels of $\beta,\beta'$ are already covered by (6).

More explicitly the moving $U$ words at $q\downarrow0$ use
the following limits.

* For $q=u$ use $U=u t$ with $1<t<L^2$. The bounded letters
  are $0,1,L^2$ or a subset. All others escape. Endpoint
  logarithms acquire the scale $\log u$. For the two dilogarithm
  arguments in Section 4 the limits are
  $\tau t/(L^2-t)$ and $\tau/(L^2-t)$, both starting at one.
  Thus the only differences needed in the limiting interval are
  those of $0,1,L^2$.
* For $q=w$ use $U=t/w$ on $1<t<L^2$. The non-endpoint letters
  of (4) collapse at zero, away from this interval. If one
  integrates $\log N$ against $dh/h$ as above, the two arguments
  are now $Q_+L^2/(U+wL^2)^2$ and
  $wQ_+/[(U+wL^2)(1+w^2)]$. Their limits are $L^2,t$.
  At $t=1$ before taking the limit they equal
  $L^2(1+w^2)/(1+w^2 L^2)$ and one, consistent with (6).
* On the first interval $0<t<1$ in this last substitution the
  nonconstant letters that tend to zero are among
  $-w^2,-L^2w^2,\pm\mathrm iLw$. Use the three scales
  $1,w,w^2$. The middle slopes $\pm\mathrm iL$ on the
  rescaled positive half-line become $\pm\mathrm i$ by
  a common dilation. The smallest slopes are $-1,-L^2$.
  Thus mutual differences, zero and infinity suffice.
  In these limits the angle kernel can also be treated by
  the same two imaginary letters.

These statements give the starting constants by splitting at
geometric means of consecutive scales, exactly as for
[the angular boundary integrals](path_taylor.md).
If the limiting endpoint is itself logarithmic, separate the
endpoint powers of logarithms on each side first. The limiting
kernels on the remaining compact pieces are then integrable
with the same error bounds. The $L$ factors in the starting
constants are among $L,1\pm L$. Their values at $L=1$ use
ordinary unit interval constants and fourth-root constants,
by endpoint coalescence of $1,L^2$, or of the two negative
slopes in the third case. For example in an interval $(1,L^2)$
use $t=1+(L^2-1)s$ as $L\downarrow1$, so the zero letter
escapes while both endpoints remain fixed.

Rationalize by
$$
 q=\frac{2b}{1-b^2},\quad
 L=\frac{1+a^2}{1-a^2},\quad \sqrt\tau=\frac{2a}{1-a^2},
        \qquad 0<a,b<1 .
$$
The $b$ alphabet resulting from (6) is
$$
 0,\quad\pm1,\quad\pm\mathrm i,\qquad
 \pm\mathrm i\frac{1+\epsilon a}{1-\epsilon a},
 \qquad \epsilon=1,-1,\mathrm i,-\mathrm i .
$$
All of the moving letters stay off the open interval.
Differences of these letters, including endpoints, have
factors only $a,1\pm a,1\pm\mathrm i a,a^2\pm\mathrm i$.
At $a=0$ they approach fixed fourth roots off the integration
interval. Therefore integrating $b$ and then $a$ needs only
eighth roots and zero. Higher poles are handled by partial
fractions with the endpoint expansion taken through the
pole order. The upper weight bound is five integrations
plus the two original angles. This completes the calculation.

[Exact replay](double_angle.py) · [Output](double_angle.json)
