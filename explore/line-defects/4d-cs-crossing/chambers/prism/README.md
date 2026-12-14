# The triangular prism gives level twenty-four through weight seven

For graph 5 in the [Wilson connection](../resistance.md),
the two signed numerators contain 14,820 and 2,330 monomials.
With either numerator $P$,
$$
 \pi^3 J_5(P)\ \in\
 \operatorname{span}_{\mathbb Q(\exp(2\pi i/24))}
 \left\{\int_{0<u_1<\dots<u_n<1}
          \prod_{j=1}^n \frac{du_j}{u_j-a_j}
   \ \bigg|\ n\le7,\quad a_j=0\ \text{or}\ a_j^{24}=1\right\}.
 \tag{1}
$$
Here the empty word is one and for nonempty words we require
$a_1\ne0,\ a_n\ne1$. The expression (5) below gives the coefficients
by a finite composition of rational operations and word primitives.
The [replay](check.py) reconstructs the signed input, checks the
star identity, scalar primitives and all letters, and gives the
four rational functions after three integrations at two exact
points per channel in the [receipt](check.json).

## Reducing the triangle away from the Wilson slots

Use $a,b,c,d,e,f,g,h,i$ for the edge resistances in order
$12,13,14,23,25,36,45,46,56$. In the exponent formulas below
the last letter is an integer exponent, and in the cyclotomic
alphabet $i^2=-1$. Set $m=(q-3)/2$, with $q=9$ for the $b$
channel and $q=7$ for $d$. Put
$$
 S=g+h+i,\qquad r=gi/S,\qquad s=hi/S,\qquad t=gh/S,
 \qquad L=rs+t(r+s).
$$
The inverse is $(g,h,i)=(L/s,L/r,L/t)$, $S=L^2/(rst)$,
with absolute Jacobian $L^3/(rst)^2$ by
[triangle inversion](../square-adjacent/README.md#the-triangle-touching-the-paired-spokes).
Put $E=e+r,\ F=f+s$ and take $d+E+F=1$ as the projective
section. The scaling derivative of its logarithm is one.
For $\xi=c+t$ the domain is
$$
 E,F,d>0,\quad 0<r<E,\quad 0<s<F,\quad
 \xi>0,\quad 0<t<\xi,\quad a,b>0.
$$
On this section the three cycle determinants satisfy
$$
 \begin{aligned}
 H=X=S,\qquad
 Y&=S\left((a+A)(b+B)+(a+b+A+B)C\right),\\
 A&=dE,\qquad B=dF,\qquad C=EF+\xi .
 \end{aligned} \tag{2}
$$
One can see this by replacing the remaining triangle $d,E,F$
by its three arms $dE,dF,EF$. The [check](check.py) verifies
(2) directly in the integer polynomial ring by clearing the
common denominator $rst$ in the original graph.

Write $p_{\alpha\beta\gamma\delta efghi}$ for the signed integer
coefficient in $P$ with exponents in the stated edge order. Then
$\alpha,\beta,\gamma\le m$, $g,h,i\le m+1$ and $g+h+i\le2m+3$.
For these last three powers the product with the Jacobian and
$S^{-(q+3)/2}$ gives exactly
$$
 \frac{r^{m+1-h}s^{m+1-g}t^{m+1-i}}{L^{2m+3-g-h-i}} .
$$

## Three elementary integrations

Write
$$
 D=\sqrt{AB+(A+B)C}=\sqrt{dEF+d(E+F)\xi}.
$$
For the $a,b$ integrations define
$$
 H_{\alpha\beta}=D^{-q}\left(\frac{D^2}C\right)^{\alpha+\beta+2}
 C^{(q)}_{\alpha\beta}\left(\frac DC,\frac{B+C}C\right)
$$
where $C^{(q)}_{\alpha\beta}(D,k)$ is the finite
[radial formula (2)](../square-adjacent/README.md#the-coefficient-functions)
of the adjacent square. Indeed rescaling $a,b$ by $D^2/C$ changes
$Y/(S D^2)$ into a polynomial with constant one, linear coefficients
$(B+C)/C,(A+C)/C$ and cross coefficient $D^2/C^2$.
The linear coefficients multiply to $1+D^2/C^2$. Only rational
functions and rational multiples of $\arctan(C/D)$ occur.

For the $r$ integral set $u=m+1-h$, $n=2m+3-g-h-i$,
$p=st$, $z=E(s+t)+p$, and define
$$
 I_{uen}=\frac{1}{(s+t)^{u+e+1}}
 \sum_{j=0}^{u}\sum_{l=0}^{e}
 \binom uj\binom el(-p)^{u-j}(-1)^l z^{e-l}
 \begin{cases}
 (z^v-p^v)/v,&v\ne0,\\
 \log(z/p),&v=0,
 \end{cases}
 \qquad v=j+l-n+1 . \tag{3}
$$
This is the integral of $r^u(E-r)^e/L^n$ on $0<r<E$
by substituting $L=p+r(s+t)$. The replay also differentiates
(3) in $E$ and checks its initial condition.

## Three rational outer coordinates

The signed polynomial is unchanged by the three simultaneous
exchanges $a,b$ and $e,f$ and $g,h$, so the integral equals twice
the part with $E<F$. Parameterize this part by $0<x,\lambda,y<1$,
using
$$
 d=x^4,\qquad F=\frac{1-d}{1+\lambda^2},\qquad
 E=\lambda^2 F,\qquad w=\frac{\lambda}y,\qquad
 \xi=\frac{F(w^2-\lambda^2)}{1+\lambda^2}.
$$
Now $D=x^2 Fw$ and the absolute Jacobian for $d,E,\xi$ is
$16x^3\lambda^3F^2/((1+\lambda^2)^2y^3)$. Since $E+F=1-d$
there is unit Jacobian between $d,E$ and $E,F$.
The decisive identities are
$$
\begin{array}{c|c}
 \text{factor}&\text{factor multiplied by }(1+\lambda^2)/F\\ \hline
 \xi&w^2-\lambda^2\\
 \xi+E&w^2+\lambda^4\\
 \xi+F&w^2+1\\
 \xi+EF/(E+F)&w^2\\
 A+C&w^2+x^4\lambda^4\\
 B+C&w^2+x^4\\
 C&w^2-x^4\lambda^2 .
\end{array}\tag{4}
$$
Thus the relation between $\xi$ and $w$ removes the square root
without introducing a quadratic extension in the next variable.

With the [finite word primitive](../square-opposite/README.md#a-finite-word-formula)
$\mathcal P$ taken on the intervals $0<s<F,\ 0<t<\xi$ and then on
the unit intervals for $y,\lambda,x$ in that order, the result is
$$
\boxed{\begin{aligned}
 \pi^3 J_5(P)
 &=\mathcal P_x\mathcal P_\lambda\mathcal P_y\mathcal P_t\mathcal P_s
 \left[
 \frac{x^3\lambda^3F^2}{73728(1+\lambda^2)^2 y^3}
 \sum_{\alpha,\beta,\gamma,\delta,e,f,g,h,i}
 p_{\alpha\beta\gamma\delta efghi}\,
 H_{\alpha\beta} I_{uen}\right.\\[-2mm]
 &\hspace{41mm}\left.
 {}\cdot(\xi-t)^\gamma d^\delta (F-s)^f s^{m+1-g}t^{m+1-i}
 \right].
\end{aligned}}\tag{5}
$$
Here $32/2359296=1/73728$ includes the symmetry factor. At fixed
$(x,\lambda,y,s/F,t/\xi)$ the function **kernel** gives the four
coefficients of the integrand in (5) for $1,\log(z/p),\arctan(C/D)$
and the product of these last two. The measure for this statement
is $ds\,dt\,dy\,d\lambda\,dx$.

In evaluating (5), multiply words by shuffling, take partial
fractions in the current variable, append a letter for every simple
pole and integrate by parts against the rational primitive for all
other powers. Convert moving endpoint words by deleting each letter
in turn and taking the logarithmic differential of the ratio of the
successive differences. At each endpoint take constant terms with
a common cutoff, retaining the power-log series through the order of
any rational pole. The original monomials satisfy the
[absolute convergence bound](../resistance.md#convergence-and-another-integration).
The sum is taken before removing cutoffs in each primitive.

## Why no higher level enters

For the successive integrations the following table includes
all letters and endpoints. In its $\lambda$ row let $\zeta$ run
through the four fourth roots of unity.

| Variable | Letters |
|---|---|
| $s$ | $0,F,-t,-Et/(E+t)$ |
| $t$ | $0,\xi,-E,-F,-EF/(E+F)$ |
| $y$ | $0,\pm1,\pm1/x^2,\pm i\lambda,\pm i/\lambda,\pm i\lambda/x^2,\pm i/(\lambda x^2)$ |
| $\lambda$ | $0,\zeta,\zeta x,\zeta/x,\pm ix^2,\pm i/x^2$ |
| $x$ | $0$ and roots of $x^8=1$ or $x^{12}=1$ |

Indeed (3) uses just $s,s+t,E(s+t)+st$ besides the upper
endpoint. Taking slopes and pairwise resultants gives the next row.
Differences in the $t$ row add $E,F,E\pm F$ and the four factors
starting with $\xi$ in (4). For the radial function there are the
last three factors in (4), and $D$, since $D^2+C^2=(A+C)(B+C)$.
This also accounts for its arctangent by
$$
 \arctan(C/D)=\pi/2-\arctan(x^2\lambda y)-\arctan(x^2y/\lambda).
$$
Indeed $D^2>AB$ and the addition formula gives this identity with
all three angles in $(0,\pi/2)$. Substituting $w=\lambda/y$
now gives the $y$ row. The differences in this row of 13 letters
are linear or quadratic in $\lambda$ after removing monomials.
Their roots give the displayed 17 letters. Two nonzero entries
of the $\lambda$ row can agree only at a fourth root of unity
raised to a reciprocal power of order at most four. More precisely
if the two exponents differ by $1,2,3$ their ratio of coefficients
is a fourth root, and if they differ by four the ratio is a sign.
This gives the last row. The [check](check.py) carries the leading
coefficients along with the roots, including the endpoint constants
below, and checks divisibility of the last square-free factors by
$x(x^{24}-1)$.

There is a positive interior $\lambda$ letter $x$ produced by
colliding letters off the $y$ path. Pass it above, for instance with
$\lambda=v+iv(1-v)/4$ for $0\le v\le1$. This prescription is
valid before doing the partial fractions. Keep $x,y,s/F,t/\xi$
real. The arguments of $E,\xi,F$ have absolute value at most
$2\arctan(1/4)$, and the same holds for $C=EF+\xi$.
All sums in $L$ and in the determinant (2) are in sectors with
positive real part and uniformly comparable in modulus to the
real values at $v$. In particular $A,B$ have the arguments of
$E,F$, and $|\arg C|$ has the stated bound since
$\arg(EF)=2\arg\lambda-2\arg(1+\lambda^2)$. At fixed positive
$a,b$ and other interior parameters the endpoint $\lambda=0$
causes no pole in the unreduced density after the star substitution.
In fact $s$ stays nonzero, $r,t$ each have order two in $\lambda$,
and $L$ has order two. With $r/E$ fixed, the product of the star
powers, $dr\,ds\,dt$, the factors $(E-r)^e,(\xi-t)^\gamma$
and the outer Jacobian gives order
$$
 3+2(2+2m+2-h-i-n+e+\gamma)=5+2(g+e+\gamma).
$$
Here the measure means its normalized density, including $E F\xi$
from the three finite intervals. The other endpoint is regular
for fixed $x<1$. Thus the contour follows by Cauchy's theorem,
with the sector comparison and monomial bound justifying integration
of the remaining variables. Take the power-log expansions in the
complex coordinate $\lambda$ itself and in $1-\lambda$ at the
other end, using the continuation of the positive branches.

### Constants at the start of the moving words

These details specify the evaluation of (5) when letters approach
one another. They also show that no further constants are required.

* For the normalized $s/F$ words at $t=0$, the two negative
  letters approach zero with common leading term $-t/F$.
  The scale logarithm is $\log(t/F)$. Replacing the letters by
  that common term for the leading constant is valid by cutting
  at $\sqrt{|t/F|}$ and scaling the near part by $t/F$.
  As in the [adjacent square](../square-adjacent/README.md#paths-and-starting-constants),
  the integrated errors are bounded by a constant times
  $\sqrt{|t/F|}$ times powers of logarithms. The limiting letters
  are $0,-1$ on the scale of the collision. The constants at
  infinity for these letters use $z/(1+z)$.
* For the $t/\xi$ words start the differential recursion in $y$
  at **one**, using reversed paths. Then $\xi\to0$ and all
  negative letters escape to infinity. The scale logarithms
  involve $E,F,\xi$ whose leading factors at this end follow from
  (4) and $w=\lambda/y$. Only the $\lambda$ letters $0,\pm i$
  and poles of $F$ in $x$, as well as $\log2$, are needed here.
  The arctangent at $y=1$ uses $\pi/2$ and the letters
  $\pm ix^2,\pm i/x^2$ in $\lambda$.
* As $\lambda\to0$ the $y$ row splits into letters staying finite
  away from zero, letters escaping, and the cluster at zero.
  Split at $\sqrt{|\lambda|}$. On the outer interval replace the
  cluster by zero. In the inner interval put $z=y/\lambda$.
  Besides zero the limiting letters there are
  $\pm i,\pm i/x^2$. Constants at infinity reduce by splitting
  at one and inverting the part above one, giving also
  $\pm ix^2$. The scaled ray deforms to the real axis without
  meeting any of those letters. Together with the unscaled
  $\pm1,\pm1/x^2$, these lists give only letters in the final
  $x$ row by taking differences. The two lists are differentiated
  separately before products are shuffled.
* Finally take $x\to0^+$. The three scales in the $\lambda$
  path are $1,x,x^2$. Cut at moduli $\sqrt x,x^{3/2}$ near zero.
  Divide each of the three pieces by its scale. On each piece
  collapse smaller letters to zero and omit words using larger
  letters there. All remaining nonzero letters are fourth roots
  of unity. In the two smaller pieces the scaled ray passes above
  the positive real letter. The constants on an infinite interval
  follow by splitting at one, a semicircle if necessary, and
  inversion. All scale logarithms use just $\log x$ and the
  ordinary complex cutoff logarithms, which cancel between pieces.

For the last two steps, after stripping fixed endpoint logarithms
by shuffling, each retained kernel gives at most logarithmic growth
on the scaled pieces. The smaller-letter replacement has integrated
error bounded by a constant times the ratio of its size to the
lower cutoff. An escaping kernel contributes at most a constant
times the upper cutoff divided by its modulus. These ratios are
bounded by $\sqrt{|\lambda|}$ or $\sqrt x$ in the respective steps.
Angles in each shrinking piece stay away from the nonzero limiting
letters by the choice of contour. Powers of the endpoint logarithms
preserve the vanishing of the errors. These arguments give the
leading constants. Higher terms for use with rational poles follow
by integrating the word differential recursion term by term.

All constants therefore lie in the stated alphabet. In particular
$\log2$ uses the letter $-1$ and $\pi$ is obtained from the two
letters $\pm i$. The arctangent and the elementary logarithm from
(3) cost at most two letters together. The five word primitives
in (5) increase the weight by at most five. This proves (1).

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B check.py | cmp - check.json
~~~
