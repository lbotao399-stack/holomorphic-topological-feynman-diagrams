# Perpendicular paths and interleaved exchanges at every derivative order

Take the [ordered fourth-order census](../fourth/census.md), with both
Wilson lines distinguished. Decorate each endpoint independently by
any number of holomorphic derivatives. Remove colors, couplings and
the power of $\hbar$. Write $\xi=z_A-z_B$ for the spectral difference,
$J_A$ for the derivative count on line A and $J$ for the total.

**Result.** At the right angle all twelve path scalars and eighteen
two-vertex scalars with an interleaved exchange, multiplied by
$\pi^2\xi^{4+J}$, have finite expressions in level-eight multiple
polylogarithm values of weight at most five. The part coming from
opposite edges of the complete four-vertex graph needs only level
four. Sections 3 and 4 give the signed formulas with their prefactors.

Here level $N$ permits iterated integrals on the unit interval of
$du/(u-a)$ with $a=0$ or $a^N=1$, with endpoint logarithms removed
by constant terms. Use coefficients in the field of $N$-th roots of
unity, and take the real part. Weight counts integrations of this
type, additively for products.

Together with the [rings](ring_jets.md) and the [direct exchanges](../../../circuit-general/rational-pole-closure/wilson/perpendicular/README.md)
this covers all 57 ordered diagrams at the right angle. The order
four here is the graph order before adding endpoint corrections.
No summation over colors or prescription for coefficients in a
Wilson connection is required.

## 1. Two projective families

Use the [resistance coordinates](../fourth/k4/swap.md) on the
edges $03,13,23,12,01,02$ in that order,
$$
 (x,y,z,s,v,t),\qquad Q=x+y+v,\qquad W=s+t+v,
 \qquad
 G=\det\begin{pmatrix}
 Q&-v&-x\\ -v&W&-t\\ -x&-t&t+x+z
 \end{pmatrix}.
$$
Capital letters $X,Y,Z,S,T$ denote the partial derivatives of $G$
in the corresponding lower-case variables. Put
$$
 a=xW+tv,\quad b=tQ+vx,\quad
 Y=W(x+t+z)-t^2,\quad Z=QW-v^2,\quad
 T=Q(x+v+s+z)-(x+v)^2 .
$$
Thus $YZ-a^2=GW$ and $SZ-b^2=GQ$. The projective integral is on
positive coordinates modulo simultaneous scaling, with ordinary
five-dimensional coordinate volume after setting one coordinate
or a sum of distinct coordinates to one and eliminating one summand.

We prove the following more general calculation. For nonnegative
integers $k,h,m,n$ and a rational-coefficient homogeneous polynomial
$F$ making the density degree $-6$, assume absolute convergence.
Then
$$
 \boxed{\int_{\rm pr}\frac{F}
          {G^k Q^h Y^{m+1/2} L^{n+1/2}}}
 \quad\text{has weight at most five, of level}\quad
 \begin{cases}
 8 &L=Z\quad\text{(adjacent)},\\
 4 &L=T\quad\text{(opposite)}.
 \end{cases}                                                    \tag{1}
$$
Only the square-root parities at the two named edges are prescribed.
The proof gives finite reduction rules independent of any upper
cutoff on the powers.

We recall the integration rules used below. In one real variable
integrate a rational function times iterated integrals with a fixed
finite set of letters. Partial fractions, integration by parts at
higher poles and polynomial division leave simple poles where one
prepends a letter. This raises weight by at most one, including
endpoint logarithms. With moving letters and endpoints the
differential of a word of length $j$ is a sum of words of length
$j-1$ times logarithmic differentials of differences of letters
and endpoints. This follows by differentiating the kernels and
integrating the resulting double poles by parts in the ordered
simplex. At adjacent slots the identity
$$
 \frac{1}{(u-a)(u-b)}
   =\frac{1/(u-a)-1/(u-b)}{a-b}
$$
combines the two variations into a logarithmic differential.
Identical slots have zero mutual variation, or can first be
separated and then coalesced. Thus in the next variable one uses
the zeros and poles of these differences, with the same weight
bound after including starting constants. Products use the shuffle
of ordered simplices.

Keep a common cutoff for summands of each primitive until taking
the endpoint coefficient of power and logarithm zero. Laurent
terms multiplying words require only a finite Taylor-logarithm
expansion, determined recursively by differentiation. This rule
is linear on finite sums, and equals the integral whenever the
combined integral converges. In fact absolute convergence in (1)
gives convergent inner integrals for almost all remaining
coordinates. In handling an apparent interior collision at a
later step we justify continuation of the combined integral
explicitly below.

### Opposite edges

Fix $Q=1$. In this paragraph use $A=x+v+s+z$, $w=x+v$,
$u=v/w$, $r=(s+v)/A$, $\alpha=w/A$ and $C=1-w\alpha$.
Then
$$
\begin{aligned}
 x&=w(1-u),& v&=wu,& y&=1-w,\\
 s&=Ar-wu,& z&=A(1-r)-w(1-u),\\
 Y&=A(t+Ar(1-r)),& T&=AC,&
 G/Y&=C-\frac{w^2(u-r)^2}{t+Ar(1-r)}.
\end{aligned}                                                   \tag{2}
$$
The variables $w,\alpha,r,u$ are in $(0,1)$ with
$\alpha u<r<1-\alpha(1-u)$, and $t>0$.
Make the substitutions, with positive roots,
$$
 P^2=\frac{w(1-\alpha)}C,\qquad
 B^2=\frac{Ar(1-r)}{t+Ar(1-r)},\qquad
 E^2=\frac{\alpha}{1-\alpha},\qquad R^2=\frac{r}{1-r},
 \qquad \sigma=\frac{E(u-r)}{\sqrt{r(1-r)}}.
$$
Now $P,B$ range from zero to one and $E,R$ from zero to infinity.
Their only coupling is in the remaining limits
$$
 -\min(ER,1/(ER))<\sigma<\min(E/R,R/E).
$$
Indeed $u>0$ gives the first lower bound and $z>0$ the second,
while $u<1$ and $s>0$ give the upper bounds. We have
$$
\begin{aligned}
 C&=\frac1{1+E^2P^2},&
 w&=P^2(1+E^2)C,& A&=w/\alpha,\\
 \sqrt T&=\frac{P(1+E^2)C}{E},&
 \sqrt Y&=\frac{AR}{(1+R^2)B},&
 G&=YC(1-P^2\sigma^2 B^2).
\end{aligned}                                                   \tag{3}
$$
For the absolute Jacobian use
$$
\begin{aligned}
 dx\,dv\,ds\,dz &= Aw\,dw\,du\,dA\,dr,\\
 dw\,dA &= \frac{w}{\alpha^2}
        \frac{4EP C^2}{1+E^2}\,dE\,dP,\qquad
 dr=\frac{2R}{(1+R^2)^2}\,dR,\\
 du&=\frac{R}{E(1+R^2)}\,d\sigma,\qquad
 |dt|=\frac{2Ar(1-r)}{B^3}\,dB ,
\end{aligned}
$$
where the last two are taken at fixed earlier coordinates.

For $\sigma>0$ put $R=Eg$ or $E/g$, and for $\sigma<0$ put
$R=g/E$ or $1/(Eg)$. Use $0<g<1,\ 0<|\sigma|<g$ with
$|dR|=R\,dg/g$ at fixed $E$. In each chart $A,w,r,u,t$ are
rational in $E^2$. The two square roots in (3) are odd in $E$,
and their product is even. The Jacobian is odd in $E$ since
$dr/dg$ is even. Thus integration in $E$ on $(0,\infty)$ is
rational integration in $E^2$ with finite poles among
$$
           0,\ -1,\ -1/P^2,\ -g^2\ \text{or}\ -1/g^2 .
$$
It gives rational functions and only $\log P,\log g$.
In $B$ the only poles are $0,\pm1/(P|\sigma|)$. Integration
from zero to one introduces at most $\log(1\pm P|\sigma|)$.
Integrate $|\sigma|$ next from zero to $g$ with the same
letters $0,\pm1/P$ in that variable. All arguments stay
strictly inside the first nonzero poles.

The remaining $g$ integration has letters
$0,\pm1,\pm P,\pm1/P$, including the rational poles from the
first partial fractions. At $g=P$ two negative $E^2$ poles may
coincide. Their combined expression extends analytically for
$0<g,P<1$. Indeed the partial fractions there are evaluations
of the same rational integral on the positive axis, with the
colliding poles bounded away from that axis. One can subtract
the endpoint Laurent tails before integrating locally in
parameters. This gives a holomorphic regularized integral even
for individual numerator terms. All subsequent $B,|\sigma|$
integrations preserve that local regularity since $Pg<1$.
Consequently one can integrate on $[0,P]$ and $[P,1]$ using the
real constant terms on both sides. The last $P$ letters are
$0,\pm1,\pm\mathrm i$ by the differences rule, including the roots of $P=-1/P$. At $P\downarrow0$ the
$g$ letters tending to zero have slopes $\pm1$ after division
by $P$. The others are fixed or escape to infinity. Hence
the starting constants have level two, by the endpoint
rule detailed below. These five integrations prove the second
case of (1).
## 2. Adjacent edges

Fix $W=1$. Before varying $y,z$ put
$$
 A^2=x+t(1-t),\qquad B^2=x+v(1-v),\qquad
 p=t/A,\quad q=v/B,\quad r=(x+tv)/(AB).
$$
Take positive roots. Since
$A^2 B^2-(x+tv)^2=s(tv+tx+vx)$, we have $0<r<1$.
Also $p,q>0$ and $pq<r$. The inverse is
$$
 D=1-r^2+p^2+q^2+2rpq,\qquad
 A=(p+rq)/D,\quad B=(q+rp)/D,\quad
 t=pA,\quad v=qB,\quad s=(1-r^2)/D,\quad x=AB(r-pq).
                                                               \tag{4}
$$
Substitution verifies the equations and positivity on this
entire range. For the remaining coordinates use
$Y=A^2 l^2,\ Z=B^2 j^2$ with $l,j>1$.
Then $z=A^2(l^2-1),\ y=B^2(j^2-1)$ and
$$
 G=A^2 B^2(l^2j^2-r^2),\quad Q=B^2(j^2+q^2),\quad
 dx\,dt\,dv=\frac{4A^2 B^2}D\,dp\,dq\,dr,\quad
 dy\,dz=4A^2B^2 lj\,dl\,dj.                                  \tag{5}
$$
Here the last Jacobian again holds at fixed earlier coordinates.
These formulas reduce the integrand to rational functions.

First integrate in $l$ with poles $0,\pm r/j$. This gives
logarithms of $1\pm r/j$ and rational functions. In $1/j$ the
next letters are $0,\pm1/r,\pm\mathrm i/q$. Thus the first
two integrations have weight at most two. For variation in $q$
the possible singularities are
$0,\pm\mathrm i,\pm\mathrm i r$ and infinity. At $q=0$
letters $\pm\mathrm i/q$ escape to infinity, so the starting
words use only $0,\pm1/r$. Indeed after removing any endpoint
logarithms the escaping kernels have Taylor expansions starting
at order one in $q$. The resulting functions of $r$ have letters
$0,\pm1$, with only endpoint logarithms at $r=0$ by the same
argument. At each step rational prefactors can have higher
poles, handled by the finite expansions of Section 1.

The $p$ integral is independent of the preceding nonrational
factors. Its limits are $0,r/q$ and its only possible finite
poles are
$$
 -rq,\quad -q/r,\quad
 -rq\pm\mathrm i\sqrt{1-r^2}\sqrt{1+q^2}.
$$
In particular
$$
\begin{aligned}
 D(-rq)&=(1-r^2)(1+q^2),&
 D(-q/r)&=(1-r^2)(1+q^2/r^2),\\
 D(0)&=1-r^2+q^2,&
 D(r/q)&=(1+q^2)(1+r^2/q^2).
\end{aligned}
$$
The $p$ primitive therefore adds only one weight and just the
extra pair $q=\pm\mathrm i\sqrt{1-r^2}$ to the possible finite
singularities, on adjoining the indicated roots. Use
$$
    q=\frac{2u}{1-u^2},\qquad r=\frac{2w}{1+w^2},
         \qquad 0<u,w<1.
$$
Both square roots are rational, namely $(1+w^2)^{-1}(1-w^2)$
and $(1-u^2)^{-1}(1+u^2)$ in the order above. For the complex
poles take logarithm differences along the original real
interval. The two arguments have positive real part. At
$q\downarrow0$ their leading coefficients are $r$ at the upper
end after multiplication by $q$ and
$\pm\mathrm i\sqrt{1-r^2}$ at zero. Thus only logarithms with
$w$ letters $0,\pm1,\pm\mathrm i$, $\log 2$ and $\mathrm i\pi$
can occur as initial constants.

In $u$ the full alphabet is contained in
$$
 0,\quad \pm1,\quad\pm\mathrm i,\quad
 \pm\mathrm i w,\quad\pm\mathrm i/w,\quad
 \pm\mathrm i(1-w)/(1+w),\quad\pm\mathrm i(1+w)/(1-w).          \tag{6}
$$
All moving letters lie off the interval. Integrate in $u$.
By pairwise differences including the endpoints the final
$w$ poles are contained in
$$
        0,\ \pm1,\ \pm\mathrm i,\quad
          \{w:w^2+2w-1=0\ \text{or}\ w^2-2w-1=0\}.
                                                               \tag{7}
$$
In particular the collision at $w=\sqrt2-1$ is between
nonreal $u$ letters. The words with these letters are regular
there, by their integrals on the fixed interval, also after
endpoint logarithms are removed. The rational prefactors
prior to the $u$ integration have poles only at (6) in $u$
and $0,\pm1,\pm\mathrm i$ in $w$. Partial fractions introducing
apparent poles at this collision preserve analyticity of the
combined expression by the same endpoint subtraction as for
the opposite edges. Therefore one can take a small detour
around the collision before integrating the separate terms
in $w$.

### Starting constants and the final alphabet

Here is the endpoint rule used in both calculations. In (6)
the only moving letters tending to zero when $w\downarrow0$
are $w$ times $\pm\mathrm i$. Divide $[0,1]$ at $\sqrt w$.
On the lower part scale by $w$, so the upper limit becomes
$1/\sqrt w$ and the letters of finite size are $0,\pm\mathrm i$.
The other kernels on this part cost $O(\sqrt w)$ in integral
norm. On the upper part replace the shrinking letters by zero
and each remaining bounded letter by its limit, discarding
escaping kernels. For example the error from a shrinking
letter is bounded by a constant times
$w\int_{\sqrt w}^1 u^{-2}du$. The other factors in these
estimates cost at most powers of $1+|\log w|$, after fixed
endpoint logarithms are split off by shuffling. Thus all
power-zero logarithmic coefficients are obtained by composing
the limiting words. At infinity split at one and invert on
the tail. This gives only level-four starting constants.
Higher Taylor coefficients needed against rational poles
follow by the differential rule. The identical argument in
the opposite case uses $P$ in place of $w$, with slopes
$\pm1$ and an additional split at one on the scaled part.
Fixed singular endpoints use their real one-sided constant
terms. The resulting words use only $0,\pm1$ there.

Finally
$$
                  \zeta=\frac{1+\mathrm i w}{1-\mathrm i w}
$$
sends $0,1$ to $1,\mathrm i$ and (7) into zero, infinity
and the eighth roots of unity. Indeed the four real quadratic
roots in (7) are the tangents of odd multiples of $\pi/8$.
The path on the unit circle takes the inward detour at the
intermediate eighth root. Deform it to two radial intervals
joined around zero inside the disk. On each straight segment
scale by its unit endpoint. The small connecting arc contributes
only powers of $\mathrm i\pi/2$ divided by factorials from
the zero letter. Endpoint changes of tangent contribute
logarithms of the endpoint derivatives and rotations, hence
only $\log 2$ and rational multiples of $\mathrm i\pi$
at weight one. These are level-four constants. Laurent factors
are rational in the same field after substitution. This proves
the first case of (1), with at most one weight per integration.
## 3. The twelve paths

Use the [path labels](../fourth/path.md) with the three-slot
line first and bulk points center $0$ and leaves $1,2$. In census
order the three slot labels $0,1,2$ thus mean bulk $1,0,2$.
Use $d,e>0$ with $d+e=y$ for the split resistance. The seven
resistances in bulk order, followed by the short line and the
two internal edges, are
$$
                    (t,s,z,d,e,v,x).
$$
Use the slice $Q=1$. Set
$$
 b_1=v(t+z+x)+tx,\qquad p'_1=s b_1,\qquad p'_2=za,\qquad
                    G=yY+p'_1+p'_2 .
$$
A jet word on a path means five nonnegative integers $j_i$,
one per endpoint in the displayed resistance order, regardless
of its place in the ordering on the line. Put
$$
\begin{aligned}
 H_1&=esx+dvz+s(vz+xz+yz),\\
 H_2&=e b_1+z b,\qquad H_3=d a+s b,\\
 H_4&=eY+p'_2,\qquad H_5=dY+p'_1 .
\end{aligned}                                                    \tag{8}
$$
The fractions $H_i/G$ are the currents entering on the long
line and leaving on the short one for unit total current. To
verify this, take $\mathsf M$ to be the grounded bulk Laplacian
with conductances the seven reciprocal resistances, and
$A_0=\operatorname{diag}(1/t,1/s,1/z)$,
$B_0=\operatorname{diag}(0,1/d,1/e)$. The entering and leaving
currents with unit voltage are $A_0\mathsf M^{-1}B_0\mathbf1$
and $B_0\mathsf M^{-1}A_0\mathbf1$. Multiplication by
$tszdevx\det\mathsf M$ gives (8) after dropping the central
zero. Each line sums to $G$.

Set
$R_1=Q(t+z+x)-x^2$. Use the following factors according to
the bulk extremes on the three-slot line.
$$
\begin{array}{c|l}
 (1,2)& -v/\sqrt Z-x/\sqrt{R_1}\\
 (1,0)& -(x+v)/\sqrt T+x/\sqrt{R_1}\\
 (0,2)& v/\sqrt Z-(x+v)/\sqrt T
\end{array}                                                     \tag{9}
$$
Denote the selected expression by $D_{\rm path}$. With the
line conventions in the census the scalar is
$$
 \frac{(-1)^{J_A}(3+J)!}{128\pi^2\,\xi^{4+J}}
 \int_{\rm pr}\frac{D_{\rm path}}{QG^3Y^{3/2}}
     \int_0^y(dY+p'_1)(eY+p'_2)
             \prod_i (H_i/G)^{j_i}\,\mathrm d d .                       \tag{10}
$$
Here $\mathrm d d$ means the integration differential of the first split
resistance, and $dY$ inside parentheses is multiplication.
Either order on the short line gives the stated integrand.
For a path attached three times to line B use the exchanged
labels, keeping the physical sign $(-1)^{J_A}$ with the
original $\xi$. Indeed reversing the spectral difference and
using $J_B$ gives this same sign.

For the normalization use the [perpendicular
rationalization](../fourth/path_right.md). Its $A,K$ become
$Y,G/Y$ and its two split factors are
$d+p'_1/Y,e+p'_2/Y$. Thus dividing their product by
$K^3 Y^{5/2}$ gives the inner factors of (10) over $G^3Y^{3/2}$.
The rationalized extremes give (9) at $Q=1$. Restoring
homogeneity inserts $1/Q$, as in the [six-edge path](../fourth/k4/swap.md).
The original prefactor $3/(64\pi^2)$ is multiplied by
$(3+J)!/6$ and the signed spectral power by the
[endpoint current rule](joint.md#two-lines), since the
holomorphic derivatives change only the spectral moments.

Integrate the split polynomial by replacing each $d^i e^j$
by $y^{i+j+1}i!j!/(i+j+1)!$. The denominator $G$ is independent
of $d$. Thus every term of (9) gives (1). For $R_1$ exchange
$x,v$ and $s,z$ simultaneously, preserving $Q,G,Y$ and
exchanging $Z,R_1$. The positive terms are bounded before the
split integration by the individually convergent bare $J,L$
integrals of the perpendicular proof since all shares are at
most one. This also proves strict negativity after extracting
the jet sign and spectral power for both short orders with
the center in the middle.

## 4. The eighteen interleavings

Use the [two-vertex labels](../fourth/paired.md) and resistances
$(x,y,t,s,v,z)$ in edge order. Put $C=G-zZ$. In order of the
two A leaves, the two B leaves and the two ends of the direct
exchange, the unit currents are
$$
 (H_i/G)_{1\le i\le6}=
 \frac1G\big(z(Z-a),za,z(Z-b),zb,C,C\big).
                                                               \tag{11}
$$
For instance the two-vertex grounded Laplacian has diagonal
$1/x+1/t+1/v,1/y+1/s+1/v$ and off-diagonal $-1/v$.
Use the same adjugate computation as above, now with the
direct current $1/z$ added to each line. The two totals are
again $G$ after multiplying by $xytsvz$ times the determinant.

Write $I,K=0,1,2$ for the respective places of the direct
exchange, counted from the beginning. The [relative
weights](../fourth/k4/identity.md) are
$$
\begin{aligned}
 (U_0,U_1,U_2)&=\tfrac12(1-l,l+r,1-r),&
 l&=a/\sqrt{YZ},& r&=(Z-a)/\sqrt{XZ},\\
 (V_0,V_1,V_2)&=\tfrac12(1-m,m+n,1-n),&
 m&=b/\sqrt{SZ},& n&=(Z-b)/\sqrt{TZ}.
\end{aligned}
$$
With the same relative leaf order on the two lines the scalar is
$$
 -\frac{(-1)^{J_A}(3+J)!}{16\pi^2\,\xi^{4+J}}\,
 \int_{\rm pr}\frac{v z^2 C Z}{G^4 WQ}\,U_I V_K
                      \prod_i(H_i/G)^{j_i}.                  \tag{12}
$$
For opposite leaf order use $-V_{2-K}$ in place of $V_K$ by
[reversing the second line](../fourth/assembly.md).
Indeed the gap factors and orientations are unchanged by the
spectral jets, so the original $3/(8\pi^2)$ takes precisely the
same factorial correction as (10). Formula (11) is always in
the original edge labels. All four ratios $l,r,m,n$ are in
$(0,1)$ by the minor identities and their relabelings. Hence
the two signs after extracting jet and spectral factors are
strict and opposite at every word.

To apply (1), put $j=j_1+\cdots+j_4$, $d=j_5+j_6$ and
$B=(Z-a)^{j_1}a^{j_2}(Z-b)^{j_3}b^{j_4}$.
Expand the two relative weights. Without a radical, changing
variable to $h=zZ/G$ in the $z$ integral gives
$$
 \int_0^\infty \frac{z^{2+j} C^{1+d}}{G^{4+j+d}}\,dz
        =\frac{(2+j)!\,d!}{(3+j+d)!\,Z^{3+j}}.
$$
This leaves $vB/(WQ Z^{2+j})$ times the displayed rational
coefficient. Fix $v=1$ and integrate $x,t$ at fixed $Q,W$ on
the rectangle $(0,Q-1)\times(0,W-1)$ by polynomial moments.
The last variables $1/Q,1/W$ are in $(0,1)$ with only
coordinate poles and $1-1/(QW)=0$. Thus this term has level
one and weight at most two.

For a term with radicals, use the primitive vanishing at zero
$$
 \sum_{i=0}^d(-1)^i\binom di
       \frac{Z^i z^{3+j+i}}{(3+j+i)G^{3+j+i}}.
                                                               \tag{13}
$$
It differentiates to the preceding $z$ integrand by
$C/G=1-zZ/G$. The boundary at infinity vanishes against any
of the four ratios. When differentiating $l$ or $r$, the factor
$W$ from $\partial_z Y=\partial_z X=W$ cancels the $W$ in
(12). For $m,n$ the factor $Q$ cancels instead. The remaining
denominator is of type (1).

Explicitly, exchange $(x,y)$ with $(t,s)$ if the differentiated
ratio is on the second line. Then exchange $x,y$ and $t,s$
simultaneously if the differentiated ratio is $r$. This leaves
$l$ differentiated. With no second ratio one gets the pair
$Y,Z$ after writing $\sqrt Z=Z/\sqrt Z$. With the second
ratio $m$ one gets $Y,S$, reduced to $Y,Z$ by the vertex
permutation $(1\,3)$ which preserves $Q$. With $n$ one gets
$Y,T$. This exhausts all terms of (12).

All operations are absolutely convergent on the combined
polynomials. Indeed each initial monomial of the relative
weights has modulus at most one and the bare measure has finite
mass. Each summand of (13) without its binomial and sign is
the positive primitive for a density with an extra factor
$(zZ/G)^i$ and no direct jet. Hence after integration by parts
it is bounded in integral by the corresponding undifferentiated
bare measure, since all current factors are bounded by one
and the negative derivatives of products of the ratios are
sums of positive terms. This permits separate use of (1).

For the other 27 diagrams combine the [three ring
values](ring_jets.md) with the [24 direct
chambers](../../../circuit-general/rational-pole-closure/wilson/perpendicular/README.md)
at arbitrary derivative orders. The same level-eight weight-five
upper bound after multiplication by $\pi^2\xi^{4+J}$ applies
to the full list.

[Algebraic replay](path_jets.py) · [Output](path_jets.json) ·
[Independent checks](../../../../notes/reviews/2026-12-13-path-jets.md)
