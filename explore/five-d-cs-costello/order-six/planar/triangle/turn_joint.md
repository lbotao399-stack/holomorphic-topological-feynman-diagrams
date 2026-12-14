# Every joint area moment on a marked turn

Start with the [one-turn disk](turn_marked.md), consisting of
$p\ge1$ insertions along $BC$, followed by two more vertices.
Write $U$ for the last of the first $p$, insert $V$ in $UBC$ and
the mark $M$ in $UVC$. In the marked integral allow **any rational
polynomial in all $2p+5$ normalized face areas**.

**Theorem.** All these integrals belong to
$\mathbb Q+\mathbb Q\pi^2$. The span at each of $h=4,6$
is sharp even on this one disk. In each case the two coefficient
pairs for $1$ and $S_2$ in the [replay](turn_joint.json) have nonzero
determinant.

For the physical insertion $S_2$, the sum of squares of all face
areas, the six choices of turn at four vertices give
$$
 D_4^{\rm turn}(S_2)=-\frac{105764797}{32364940608000}
                   +\frac{44593\pi^2}{95126814720}.
$$
Combining with the [bare six-vertex result](turn_marked.md)
and $A_2=-1/40$, their part of $6A_6$ is
$$
 D_6^{\rm turn}(1)+ A_2 D_4^{\rm turn}(S_2)=
 \frac{3705961463}{45310916851200000}
 -\frac{31911643\pi^2}{2720626900992000}.
$$
Adding the [fixed-side part](fixed_marked.md#physical-insertion-and-checks),
which includes the two-vertex marks, gives the subtotal
$$
 -\frac{2629315288063}{45310916851200000}
 +\frac{979215970331\pi^2}{171399494762496000}.
$$
There remain 46 marks at four and 1,419 at six outside these two
families. All calculations below use positive single-disk
normalization. Restore $(-1)^{h(h+1)/2}$ before combining disks.

## Shifted prefix moments

Use [the fixed-side coordinates](fixed_marked.md#ordered-slopes-in-the-triangle)
through vertex $l=p-1$ and [the continuation scales](turn_marked.md#attaching-an-arbitrary-continuation)
$s,K_B,K_C,K=K_B+K_C$. Take powers $l_i,m_i$ of the two faces
at each prefix step $0\le i\le l$, and powers of total degree
$\ell$ on the five faces in the continuation. Put $a=p/2$,
$d_i=l_i+m_i$, and $d_p=2+\ell$. The last exponent accounts for
the two positions and the continuation areas scaled by $A_l$.

In the ordered slope integral write $X_0=1/A_l$. Expand
$$
 D_i=D'_i+K_B X_0,\qquad E_i=E'_i+K_C X_0
$$
in every side monomial. Let $e_B,e_C$ count the respective shifts
and $e=e_B+e_C$. Expand the remaining primed slopes in successive
differences as in [the fixed-side formula](fixed_marked.md#reducing-a-monomial),
with $g_i$ the combined number assigned to difference $i$.
Keep all binomial and multinomial factors and the separate
difference factorials from that formula.

For $1\le i\le l$ define
$$
 \ell_i=\sum_{j<i}(d_j-g_j),\quad a_i=i/2+\ell_i,
 \quad c_i=5/2+d_i,\quad b_i=p-i/2+\sum_{j>i}d_j,
 \quad k_{i-1}=3+d_{i-1}+d_i .
$$
Apply the [same beta transition](fixed_marked.md#a-finite-beta-mixture)
(4) at each $i$, including its mixture probabilities. For a final
index $j$ put
$$
 r_0=d_l+d_p,\quad u=r_0+\ell_l+j,\quad
 L=u-2,\qquad \kappa=a+L+7/2-e.
$$
For $l=0$ put $\ell_l=j=0$. Since $\ell_l$ includes all earlier
shifts, $L\ge\ell+e$. Writing $(x)_n$ for a rising product,
multiply the expansion and mixture factors by
$$
 J_p(0)\,
 \frac{(a)_e (p)_{\sum_{i=1}^p d_i}}
      {\prod_{i<l}(3)_{d_i+d_{i+1}}}
 \frac{(p+5/2)_u}{(a+3)_{r_0}(a+5/2)_{u-e}}
 \prod_{i=1}^l
 \frac{\mathrm B(a_i,c_i)\mathrm B(b_i,k_{i-1})}
      {\mathrm B(i/2,5/2)\mathrm B(p-i/2,3)}.                 \tag{1}
$$
Here $J_p(0)=2\cdot12^p/((2p)!(2p+2)!)$. The remaining integral
is over the two-vertex measure in the triangle $UBC$ of area
one, with the chosen local face monomial multiplied by
$$
 K_B^{e_B}K_C^{e_C}\,
 \mathbb E_\eta (1-K\eta)_+^{\kappa},\qquad
             \eta\ \text{of gamma shape }a+e
             \text{ and rate one}.                             \tag{2}
$$

To justify the formula, first vary $d_p$ independently over
large positive real values. This allows the last gamma integral
to have shape $3+r_0-e$ after absorbing $X_0^e$ into $A_l$.
The slope and last gamma variable Jacobians still cancel as in
the proof of (2) of the turn calculation. The last gamma factor
gives the cutoff $(1-KR'/q'_l)_+^{2+r_0-e}$ there. In the
logarithmic $R_i,T_i$ measures of the fixed-side proof the
$R_i$ powers are $1/2+d_i-g_i$, of sum $a+e$. The $T_i$ powers
are $1/2+d_{i+1}$ except for a loss of $e$ at $i=l$, exactly
offset by the extra $T_l^e$ from integrating $R_l$.
Consequently the same $a_i,c_i,b_i,k_{i-1}$ give the mixture.
The variable $R'/q'_l$ now has the form $\eta/\Phi_p$ with
$\eta$ independent of $\Phi_p$. In component $j$, tilting by
$\Phi_p^{-a-e}$ changes its beta parameters from
$(a+3+r_0,a_l+j)$ to $(3+r_0-e,a_l+j)$. Integrating the cutoff
against the tilted law gives exponent $2+r_0-e+a_l+j=\kappa$.
The tilt normalization cancels $\Gamma(3+r_0-e)$ and leaves
exactly the gamma ratios in (1), relative to the bare integral.
If $p=1$ the same ratios result with $\Phi_p=1$.

This identity extends to $\Re d_p>0$, taking gamma ratios for
rising products and keeping the continuation fixed. On the left
each shift choice is dominated by the original positive
integrand with terminal power zero, since its unshifted and
shifted factors are nonnegative parts of the same slopes.
On the right all gamma arguments after cancellation have positive
real parts, including $a+5/2+u-e$, and
$\Re\kappa\ge a+3/2+\Re d_p$. The cutoff integral is holomorphic
by domination on compact subsets, with value zero off its support.
Analytic continuation thus gives (1)–(2) at $d_p=2+\ell$ even
when the initial gamma shape $3+r_0-e$ would be nonpositive.

## Face and transfer factors in the two-vertex integral

Use $R$ for the total of the two continuation gamma variables,
independent of the positions and the gamma fraction. Use $x,y,z$
of (4) of the [turn calculation](turn_marked.md#the-two-vertex-continuation),
and put
$$
 X=1+x,\qquad T=(X+y+z)^{-1},\qquad W=1-s-s/y.
$$
Keep also $\xi$ of density $2\xi$ on $(0,1)$ as in
[the terminal calculation](turn_terminal.md#effect-of-the-insertion).
The five areas, in order $BCV,UBV,UCM,VCM,UVM$, are
$$
 T(y+sz),\quad T((1-\xi)(X+z-sz)+\xi zW),\quad
 \xi s/y,\quad \xi s(X-1)T,\quad \xi XWT.
$$
The two transfer factors are
$$
 sRK_B=\xi(s/y+1/z),\qquad
 sRK_C=(1-\xi)(s/y+1/z)+W.                                    \tag{3}
$$
Indeed if the initial $V$ shares towards $U,B$ are $x_0,y_0$
and the mark shares towards $V,U$ are $b,(1-b)t_0$, the five
areas are $x_0,1-x_0-y_0,by_0,(1-b)t_0 y_0,(1-b)(1-t_0)y_0$.
The first transfer is $sRK_B=b^2 x_0 y_0/(ks)$, with $k$ the
first gamma fraction, since the inner star has no edge to $B$.
The second follows by subtraction from $sRK$.
The replay verifies all seven substitutions symbolically.

Raise these seven expressions to their chosen powers, including
$e_B,e_C$ on the last two. For a term
$$
 \xi^q s^r W^v X^i y^j z^k T^w
$$
keep its expansion coefficient and restore $(sR)^{-e}$. Here
$j,k$ may be negative. With $j_+=\max(j,0)$ and $j_-=(-j)_+$,
termwise inspection gives
$$
 r+v\le L,\qquad i+j_++k_+\le w,\quad
 j_-\le r,\qquad k_-\le e,\qquad
 e-v\le w-i-j-k\le e+r.                                      \tag{4}
$$
In particular retaining $s/y$ unchanged in (3) controls the
terms with large numbers of shifts. We show below that each term
is separately integrable.

## Laplace integration with signed integer powers

Put $m=a+n$, where $n$ is the series index in the following
expansion. Since $R$ has gamma shape one, the variable
$b=\eta/(\eta+R)$ after weighting by $R^{-e}$ has measure
$$
 \frac{\Gamma(a+1)}{\Gamma(a+e)}
         b^{a+e-1}(1-b)^{-e}\,db.
$$
The cutoff supplies $(1-b(1+RK))_+^\kappa/(1-b)^\kappa$.
Substitute $b=t_1/(1+RK)$, expand $(1-b)^{-\kappa-e}$, and
integrate $t_1$ from zero to one. The factor at index $n$ is
$$
 \frac{\Gamma(a+1)}{\Gamma(a+e)}
 \frac{(\kappa+e)_n}{n!}
 \mathrm B(m+e,\kappa+1)\,(1+RK)^{-m-e}.
$$
As $1/(1+RK)=sz/(1+z)$, the $s^{-e}$ cancels the extra $s^e$.
The $\xi$ integral gives $2/(q+2)$. On $0<s<y/(1+y)$ integrate
$s^{m+r+3/2}W^v$ to get
$\mathrm B(m+r+5/2,v+1)(y/(1+y))^{m+r+5/2}$.
Together with the remaining density from (4) there, the resulting
three-variable integral is
$$
 \frac{1}{2\pi}\int_{x,y,z>0}
 \frac{X^{i+1/2} y^{m+r+1+j} z^{m+e-1/2+k}}
 {(X+y+z)^{3+w}(1+y)^{m+r+5/2}(1+z)^{m+e}}\,dx\,dy\,dz .
$$

For the Laplace parameter $t$ of the first denominator the
weight is $t^{w+2}/(w+2)!$. The $X$ integration gives
$t^{-i-3/2}G_i(t)$, with $G_i(t)=\int_t^\infty x^{i+1/2}e^{-x}dx$.
The [two Gaussian integrals](turn_marked.md#summation-by-two-gaussian-integrals)
for $y,z$ at $j=k=0$ give respectively
$$
 \frac{2\sqrt\pi}{\Gamma(m+r+5/2)} V(m+r+2,t),\qquad
 \frac{2\sqrt\pi}{\Gamma(m+e)} t^{-1/2}V(m+e,t),
 \qquad V(b,t)=\int_0^\infty u^{2b-1} e^{-u^2-2u\sqrt t}du.
$$
To restore $j,k$ apply $(-\partial_t)^j,(-\partial_t)^k$
respectively. For either factor, with $z_0=0,1$ respectively,
list the coefficients of $u^\alpha t^{\alpha/2-j}$ relative
to $t^{-z_0/2}e^{-2u\sqrt t}$ after order $j$.

* At order zero use coefficient one at $\alpha=0$. To increase
  order $j\ge0$ by one, send a coefficient unchanged to
  $\alpha+1$ and multiplied by $j+(z_0-\alpha)/2$ to $\alpha$.
* At order $-f<0$ and for $0\le b<f$, add
  $\binom{f-1}b(f+b-1)!/(4^b(f-1)!)$ at $\alpha=-f-b$.
  If $z_0=0$ add this same quantity times $(f+b)/2$ at
  $\alpha=-f-b-1$ as well.

Indeed negative orders integrate from $t$ to infinity with kernel
$(t'-t)^{f-1}/(f-1)!$, which introduces the desired inverse powers
in the Laplace integral. Substituting $\sqrt{t'}=\sqrt t+x$
and expanding $(2\sqrt t+x)^{f-1}$ gives exactly the second rule.

After the displayed gamma factors cancel, a polynomial
$(m+7/2+r+v)_{L-r-v}$ remains in the series numerator. Write
$N=L-r-v$ and expand it in falling factorials
$n(n-1)\cdots(n-d+1)$, with coefficients
$$
          \binom Nd(a+7/2+r+v+d)_{N-d},\qquad 0\le d\le N.
$$
This follows by finite differences. For each $d$ shift the
summation index down by $d$. For Gaussian exponents $\alpha,\beta$
from the two derivative lists put
$$
 \begin{aligned}
 A&=p+4+2r+\alpha+2d,& B&=p+2e+\beta+2d,\\
 F&=2(w-i-j-k)+\alpha+\beta+1,&G&=2i+2,\\
 D&=p+L+d+4,& H&=(A+B+F+G+2)/2 .
 \end{aligned}
$$
Multiply the falling factorial coefficient and the two derivative
coefficients by
$$
 \frac{4v!}{(q+2)(w+2)!}\frac{a\kappa}{(a)_e(\kappa)_e}
$$
and by the angular expression below, then sum. Indeed prior to
the radial integration the remaining integral after these factors
are pulled out is
$$
 \int_{u,v_1,t>0}
 u^{A-1}v_1^{B-1} t^{(F-1)/2}G_i(t)
 e^{-u^2-v_1^2-2(u+v_1)\sqrt t}
 \sum_{n\ge0}\frac{(uv_1)^{2n}}{\Gamma(D+1/2+n)n!}
 \,du\,dv_1\,dt.
$$

## Finite angular evaluation

Use the same beta average as in (6) of the turn calculation,
with both parameters $D$. Writing $u=lx$, $v_1=l(1-x)$,
$\sqrt t=lq$ and the variable in $G_i$ as $l^2 r^2$, the
angular expression is
$$
 2\mathrm B(A,B)\frac{\Gamma(H)}{\Gamma(D+1/2)}
 \sum_{n\ge0}\frac{(H)_n(A)_n(B)_n(D)_n}
 {n!((A+B)/2)_n((A+B+1)/2)_n(2D)_n}\,J(n+H),                 \tag{5}
$$
where
$$
 \begin{aligned}
 J(M)&=\int_{0<q<r}\frac{q^F r^G}{(1+2q+r^2)^M}\,dq\,dr\\
 &=\frac{F!\Gamma((G+1)/2)\Gamma(M-F-1-(G+1)/2)}
         {2^{F+2}\Gamma(M)}\\
 &\quad -\sum_{j=0}^F \binom Fj
    \frac{\mathrm B(j+1,M-j-1)}{2^{j+1}}
    \mathrm B(G+F-j+1,2M-j-3-G-F).
 \end{aligned}
$$
The first term integrates over the full quadrant. For the
subtraction use $q=r+x$ and the binomial expansion. Up to the
subtraction, all infinite sums and integrations within a monomial
use nonnegative terms.

To control the pole orders and convergence, put
$$
 E=(A+B-F-1)/2=p+1+r+e+2d-(w-i-j-k),
$$
using the original monomial powers $j,k$ here. Equation (4)
gives $E\ge p+1$ and
$D-E=3+L-r-e-d+w-i-j-k\ge3$ since $d\le L-r-v$.
The derivative rules give $\alpha\ge-2j_-$, $\beta\ge-2k_-$,
hence $A\ge p+4$, $B\ge p$, $F\ge1$. Thus $H=E+F+G/2+3/2$
is a strict half-integer and both beta integrations are finite.

Define
$$
 C=\lceil(A+B)/2\rceil,\qquad J_0=\lfloor(A+B)/2\rfloor+1/2,
 \quad P(n)=(n+1)_{\min(A,B)-1}(n+C)_{\max(A,B)-C},
 \quad Q(n)=(n+D)_D .
$$
The rising-product ratio in (5) is a constant times
$P(n)(n+J_0)_{H-J_0}/Q(n)$. All constants in the following
cancellations are recovered by evaluating at $n=0$, where the
original ratio equals one.

For the first term of $J$ the product is a constant times
$$
 \mathrm B(n+1,3/2)
 \frac{P(n)(n+1)_{E-1}}{Q(n)(n+5/2)_{J_0-5/2}}.
$$
The rational factor has degree $E-D$ and simple poles.
For term $j$ of the subtraction put $k=F-j$ and
$$
 I=E+\lceil k/2\rceil,\quad J_1=E+1/2+\lfloor k/2\rfloor,
 \qquad R_0=H-j-1/2 .
$$
Gamma duplication in the second beta function gives the product
up to a constant as
$$
 \frac{P(n)}
 {Q(n)(n+J_1)_{J_0-J_1}(n+I)_{R_0-I}} .
$$
Its degree is $E-D-2-G/2$. Thus all series converge absolutely,
justifying also the finite signed expansions above. There are at
most double integer poles and simple strict half-integer poles.

**All the half-integer poles in the subtraction cancel.**
They can only lie at $n=-E-b-1/2$ with
$0\le b<\lfloor(F+1)/2\rfloor$. There
$2(n+H)=2F+G+2-2b>F+G+2$. The defining wedge integral $J(n+H)$
is holomorphic on this half-plane, by direct integration bounds
at $r=\infty$. The first gamma term is regular at these points
as $n+E$ is a strict half-integer. By continuation from large
real $n$ the subtraction is regular too, including multiplication
by the rational rising-product ratio.

It remains to sum simple and double integer fractions. The
simple residues in the subtraction sum to zero, so harmonic
differences suffice. Double poles at $-j$ use
$\pi^2/6-\sum_{k=1}^{j-1}1/k^2$. In the first term, integer
shifts use [the beta recurrence](turn_marked.md#finite-evaluation),
and strict half-integer shifts use the same recurrence starting
at $S_{5/2}=4/9$. All normalization constants are rational by the
half-integer gamma formula. This proves the theorem.

## Exact checks

The [program](turn_joint.py) evaluates all 4,790 rows through
total degree four at sizes three through six. It verifies every
identity obtained by multiplying a row of degree at most three
by the sum of face areas, checks strict positivity by rational
bounds on $\pi^2$, and verifies cancellation of each individual
half-integer residue. The terminal powers zero through seven
agree with the [separate reduction](turn_terminal.md). At sizes
four and six it also checks the area-sum identity on the seventh
power of the first prefix face, where the most shifted terms
require the continuation in (1). Coefficient pairs in the
[receipt](turn_joint.json) are ordered as $1,\pi^2$.

~~~sh
python3 -B turn_joint.py | cmp - turn_joint.json
~~~
