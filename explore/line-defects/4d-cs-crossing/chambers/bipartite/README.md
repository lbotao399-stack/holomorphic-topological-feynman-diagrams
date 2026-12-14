# Level-four words for the bipartite Wilson graph

Graph 6 in the [smoothed connection](../resistance.md) is the
complete bipartite graph with parts $\{1,5,6\}$ and $\{2,3,4\}$.
The $b$ channel vanishes. The number $\pi^3J_6(P_d)$ in the other
channel is a $\mathbb Q(i)$-linear combination of the
[level-four words](../square-opposite/README.md)
with **weight at most seven**. Explicitly these are the ordered
integrals on $[0,1]$ of at most seven letters $du/(u-a)$ with
$a\in\{0,1,-1,i,-i\}$, $i^2=-1$. The empty word is one and
nonempty words have first letter different from zero and last
letter different from one. Below we give a finite expression by
word primitives with all 3,972 signed inputs.

## Two inverted stars

Assign $a,b,c,d,e,f,g,h,i$ to edges $12,13,14,25,26,35,36,45,46$.
In the exponent formulas the last letter is a nonnegative integer.
Invert each triple at a star by dividing it by its own sum of
pairwise products,
$$
 (u,v,w)=\frac{(d,f,h)}{df+dh+fh},\qquad
 (U,V,W)=\frac{(e,g,i)}{eg+ei+gi}.
$$
Write
$$
 L=uv+uw+vw,\quad M=UV+UW+VW,\qquad
 P=u+U,\quad Q=v+V,\quad R=w+W,\quad D=\sqrt{PQ+PR+QR}.
$$
The inverse divides the two triples by $L,M$, respectively,
with combined absolute Jacobian $(LM)^{-3}$. The cycle determinants
become
$$
 X=H=\frac{D^2}{LM},\qquad
 Y=\frac{1+(Q+R)a+(P+R)b+(P+Q)c+D^2(ab+ac+bc)}{LM}. \tag{1}
$$
Indeed the [check](check.py) clears both equations using the
homogeneous degrees on the original graph. Use the projective
section $P+Q=1$. Under scaling of the original resistances the
logarithm of this sum has derivative $-1$, giving the ordinary
measure in $P,R,u,v,w$ together with $a,b,c$.

For the two terminal integrations let
$$
 A=P/D^2,\qquad B=Q/D^2,\qquad C=R/D^2+c,
 \qquad \delta=\sqrt{1+c}/D.
$$
Then $Y/X=(a+A)(b+B)+(a+b+A+B)C$ and
$\delta^2=AB+(A+B)C$. As for the
[prism](../prism/README.md#three-elementary-integrations), the
moment of $a^\alpha b^\beta$ against $(Y/X)^{-7/2}$ is
$$
 H_{\alpha\beta}
 =\delta^{-7}\left(\frac{\delta^2}{C}\right)^{\alpha+\beta+2}
 C^{(7)}_{\alpha\beta}\left(\frac{\delta}C,\frac{B+C}C\right),
$$
with the explicit
[radial primitives](../square-adjacent/README.md#the-coefficient-functions)
from the adjacent square. It is a rational function plus a rational
multiple of $\arctan(C/\delta)$.

## The internal square

Use $p_{\alpha\beta\gamma defghi}$ for the coefficient in $P_d$
of the monomial with the indicated exponents in edge order.
The first three exponents are at most two and the last six at
most three, with $d+f+h,e+g+i\le5$. Put
$$
 m=d+f+h-2,\qquad n=e+g+i-2 .
$$
After the inversion Jacobian and the factor $X^{-5}$ are included,
the monomial in the internal stars contributes
$$
 D^{-10}u^d U^e v^f V^g w^h W^i L^{-m}M^{-n}.
$$
Set
$$
 E=u/R,\quad F=v/R,\quad G=U/R,\quad T=V/R,\quad
 Z=P/R,\quad W_0=Q/R.
$$
For the $w$ integral take $w/R$ as variable. Then $L/R^2$ and
$M/R^2$ become respectively
$$
 \frac wR(E+F)+EF,\qquad (1-w/R)(G+T)+GT .
$$
The integral is exactly the
[folded expression (4)](../square-opposite/README.md#three-elementary-integrations)
$\mathcal L_{h i m n}$ with these four variables $E,F,G,T$,
after factoring out $R^{5-m-n}E^d G^e F^f T^g D^{-10}$. The
power of $R$ includes the $w$ measure. Here the fold is valid
**after summing and integrating the full rectangle**
$0<u<P,\ 0<v<Q$. The signed polynomial is invariant under
exchanging the two stars, which swaps the two pole contributions
without changing the exterior variables.

For completeness the separate pole integrals converge in the
rectangle at fixed $P,Q,R>0$, even when $h$ or $i$ equals three.
With $\rho=EF/(E+F)$ and $\sigma=GT/(G+T)$ the normalized poles
are $-\rho,1+\sigma$. Their separation is at least one and all
normalized coefficients of the polynomial part are bounded. The
powers near the first corner give $(E+F)^{2-h}$ with angular
factors $(E/(E+F))^d(F/(E+F))^f$. In the pole of order $j$ at
$-\rho$ there are at least $\max(0,h-m+j)$ powers of $\rho$
from Taylor expansion. After integration this costs at most a
logarithm and the power $\min(0,3-d-f)$ of $\rho$. If $d+f>3$
the angular factors then have exponents $3-f,3-d\ge0$ and the
radial power is $5-d-f-h\ge0$. Otherwise $2-h\ge-1$. Both
are integrable against the radial measure $(E+F)\,d(E+F)$.
The second corner has the same estimates with $i,e,g$.

## Finite formula

Set
$$
 Q=\frac{1}{1+\lambda^2},\quad P=\lambda^2 Q,\quad
 D=\frac{\lambda Q}{x},\quad R=D^2-PQ,\quad c=y^{-2}-1.
$$
Here $\lambda>0$ and $0<x,y<1$. The absolute Jacobian in $P,R,c$
is $8\lambda Q^2D^2/(xy^3)$. Simultaneously swapping $a,b$,
$d,f$ and $e,g$ preserves the signed numerator. Thus, after
the star fold, we may keep only $v/Q<u/P$ for a factor two
when taking $\lambda$ and $1/\lambda$ together. Parameterize this
part by $u=Ps,\ v=Qst$, $0<s,t<1$, with Jacobian $PQs$.
Put
$$
\begin{aligned}
 K(\lambda,x,y,s,t)
 ={}&\frac{\lambda P Q^3 s}{147456\,x y^3 D^8}
 \sum_{\alpha,\beta,\gamma,d,e,f,g,h,i}
 p_{\alpha\beta\gamma defghi}\ c^\gamma\,H_{\alpha\beta}\\
 &\hspace{13mm}\cdot R^{5-m-n} E^d G^e F^f T^g\,
 \mathcal L_{h i m n}.
\end{aligned}
$$
The denominator uses $2359296/16=147456$.
Then, with every primitive on the unit interval,
$$
 \boxed{
 \pi^3 J_6(P_d)=
 \mathcal P_\lambda\mathcal P_x\mathcal P_y\mathcal P_t\mathcal P_s
 \left[K(\lambda,x,y,s,t)+
       \lambda^{-2}K(1/\lambda,x,y,s,t)\right].
 }\tag{2}
$$
This pairing first takes the complete rectangle result at the
two reciprocal values. It therefore uses the
[absolute bound](../resistance.md#convergence-and-another-integration)
for the original monomials at all subsequent endpoints.
The function **kernel** returns the four coefficients of $K$ at
the [sample points](check.json), for $1,\log((E+F+EF)/(EF))$,
$\arctan(C/\delta)$ and their product.

Use the [finite word rules](../square-opposite/README.md#a-finite-word-formula).
Specifically, shuffle products of words, take rational partial
fractions, append a simple pole and integrate by parts for higher
powers or polynomials. Moving endpoint words use logarithmic
differentiation of each pair of consecutive differences,
deleting the intervening letter. At each endpoint take the constant
of the power-log expansion with common cutoffs throughout the sum.
Higher expansion coefficients for rational poles follow from the
word differential by termwise integration.

## Letter calculation

First consider $K(\lambda,x,y,s,t)$ itself with positive
$\lambda$. The $s,t$ primitives use the
[opposite-square computation](../square-opposite/README.md#why-the-letter-set-closes)
with outer data
$$
 Z=P/R,\quad W_0=Q/R,\quad
 D_0=D/R,\quad k_0=1+Z,\quad Q_0=1+D_0^2,\quad
 B_*=k_0/\lambda^2 .
$$
In fact $D_0^2=Z+W_0+ZW_0$ and $B_*=(Q_0-k_0)/(k_0-1)$.
There is no external reciprocal factor $J$ from the longitudinal
determinant here. The same $s$ letters therefore suffice,
since the pole coefficients still use the sum of the two normalized
pole distances plus one. All external dependence of the two inner
primitives on $x,\lambda$ is covered by the list
$$
 0,\ B_*,\ -k_0,\ -1,\ -Q_0,\ -1\pm iD_0
 \tag{3}
$$
of possible letters in $B_*t$, the initial $s$ letters
$0,1,1+W_0/Z,1+W_0/(Z(1+W_0))$, and logarithms of $W_0$.
The [check](check.py) tests the slopes in $s$ and then factors
the differences in these lists after substitution.

At fixed $x,\lambda$, none of (3) depends on $y$. Thus the entire
$y$ integration can be done on the separate factor
$c^\gamma H_{\alpha\beta}/y^3$. In particular
$$
 C=y^{-2}-x^2,\quad A+C=y^{-2}+\lambda^2x^2,\quad
 B+C=y^{-2}+x^2/\lambda^2 .
$$
The arctangent equals
$\pi/2-\arctan(\lambda xy)-\arctan(xy/\lambda)$
by addition of angles using $\delta^2>AB$.
This gives the following outer lists, including endpoints.

| Variable | Finite letters |
|---|---|
| $y$ | $0,\ \pm1,\ \pm1/x,\ \pm i\lambda/x,\ \pm i/(\lambda x)$ |
| $x$ | $0,\ \pm1,\ \pm i\lambda,\ \pm i/\lambda$ |
| $\lambda$ | $0,\ \pm1,\ \pm i$ |

For instance the factors in the two earlier lists give
$P,Q,R,D,P+R,Q+R$, where $P+R=D^2+P^2$ and $Q+R=D^2+Q^2$.
These have zeros and poles only at the indicated $x,\lambda$.
The program checks the complete lists by division including leading
coefficients. They are unchanged under $\lambda\mapsto1/\lambda$.
All open integration intervals avoid the corresponding letters.

For the lower constants, the $t=0$ data are the initial $s$ letters
just given and the logarithm $-\log W_0$ from the pole term.
The $y=0$ arctangent is $\pi/2$. At $x=0$, the normalized $t$
letters outside $0,1$ all tend to $-\lambda^2$, and both extra
$s$ letters tend to $1+1/\lambda^2$. The constant of
$-\log W_0$ is $\log P$, since $W_0=x^2/(P(1-x^2))$. In the $y$
row only $0,\pm1$ stay finite. Words with any escaping letter
have zero limiting constant after endpoint shuffles.

Finally as $\lambda\to0^+$ the $x$ row has the pair
$\pm i\lambda$ approaching zero, and the pair $\pm i/\lambda$
escaping. Cut the $x$ interval at $\sqrt{\lambda}$, replacing
the small pair by zero above the cut and using $x/\lambda$
below. This gives only $0,\pm1,\pm i$ letters since the infinite
interval can be split at one and inverted above it. In the other
initial data the extra $s$ letter escapes and the $t$ letter
$-\lambda^2$ tends to zero. In the reciprocal summand the
$t$ letter escapes and the $s$ letter $1+\lambda^2$ tends to
one from above. Use the same cutoff argument for these two limits
with distance to the affected endpoint divided by $\lambda^2$.
The resulting scaled letters are $0,-1$. Each replacement or
omission costs at most a constant times $\sqrt\lambda$ times
powers of logarithms by the integrated kernel estimates in the
[opposite-square proof](../square-opposite/README.md#why-the-letter-set-closes).
No new constants enter.

Thus (2) is an expression in the level-four alphabet. The terminal
arctangent and the folded pole logarithm each have weight one,
and the five remaining primitives contribute at most one each.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B check.py | cmp - check.json
~~~
