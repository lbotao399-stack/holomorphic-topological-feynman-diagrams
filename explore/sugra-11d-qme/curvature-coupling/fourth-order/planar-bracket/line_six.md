# Zeros of the planar bulk and M2 line responses

In the [rank-one Yangian](comparison.md#which-algebra) the linear
projection onto a single mode in the symmetric word basis gives
$$
 \boxed{[\sigma_3^6 t_{0,0}]\,[t_{19,0},t_{0,19}]
          =\frac{1280158693241525213}{1052926875}.}
$$
The outer brackets extract the indicated coefficient. For exponential
modes $T(p),T(q)$ set $z=[p,q]$. Divide by $(19!)^2$ and use
[triality](triality.md), $\sigma_2=24sd$, $\sigma_3^2=-1536s^3V$
with $s=\lambda g$. This gives the term
$$
 -\frac{67376773328501327}{226287312821549721595290937500000}
    s^9V^3z^{19}T(p+q).
$$
The [ordered Wilson relation](interval_all.md) adds interval integrals
to this linear projection to give the bulk multiplier. The coefficient
$[V^3]c_9$ still requires those integrals.

For the fourth power of $\sigma_3$ the result is
$$
\begin{array}{c|r}
 i &[\sigma_2^i\sigma_3^4 t_{0,0}]\,[t_{13+2i,0},t_{0,13+2i}]\\\hline
 0 &74269156/5775\\
 1 &19477091562/5005\\
 2 &39968213150056/45045\\
 3 &129451652720448096/668525
\end{array}
$$

## Real normal backgrounds

Take the [normal endomorphism](README.md) with real parameter $t$,
$$
 M=\begin{pmatrix}0&0&t\\1&0&-1\\0&1&0\end{pmatrix},\qquad
 M^3+M=t\,1,\qquad
 d=-\tfrac12\operatorname{tr}M^2=1,\qquad
 V=(\operatorname{tr}M^3)^2=9t^2 .
$$
For the line, take the coefficient of $s^k z^{2k+1}T(p+q)$ in the
linear projection. At $k=9$ the complete coefficient is
$$
 \frac{3}{36212176000}
 -\frac{7552843 V}{409451031595856250}
 +\frac{70971300833579 V^2}{166289912420304028215234375}
 -\frac{67376773328501327 V^3}{226287312821549721595290937500000}.
$$
For the bulk, take the [integrated coefficient](soft_distinct.md)
$$
 c_6=\frac3{400400}
     -\frac{13310506579 V}{12175014514162500}
     +u_6 V^2.
$$
Each table entry is an open interval in $V$ with the endpoint signs
shown in its column. Each contains exactly one simple zero.

| Response | $2k+1$ | $+,-$ | $-,+$ | $+,-$ |
|:---|---:|---:|---:|---:|
| Linear line | 7 | $(202,203)$ | | |
| Linear line | 9 | $(58,59)$ | | |
| Linear line | 11 | $(26,27)$ | | |
| Linear line | 13 | $(14,15)$ | $(643,644)$ | |
| Linear line | 15 | $(9,10)$ | $(172,173)$ | |
| Linear line | 17 | $(6,69/10)$ | $(72,73)$ | |
| Linear line | 19 | $(5,6)$ | $(39,40)$ | $(1388,1389)$ |
| Bulk | 13 | $(69/10,7)$ | $(400,401)$ | |

The [sign tests](line_six.log) use rational arithmetic and the
[alternating bounds for $\pi$](soft_distinct.md) for the bulk row.
Each row has as many sign changes as its degree in $V$.
The consecutive line rows interlace through degree nineteen.

Both bulk zeros are transcendental. A nonzero algebraic zero would
express $\pi^2$ algebraically because $u_6$ has a nonzero rational
$\pi^2$ coefficient. Every symmetric linear line coefficient is a
rational polynomial in $V$ with nonzero Moyal constant
$6^k/(2k+1)!$. Thus at either bulk zero the degree-thirteen line
projection and Wilson contribution cancel and are separately nonzero.
At either degree-thirteen line zero the Wilson contribution supplies
the full nonzero bulk coefficient. The zeros constrain individual
terms, with higher symmetric word lengths retained in the line algebra.

On the same family the Wilson interval contribution at degree thirteen is
$$
 V\left(\left(u_6-\frac{1428253}{1825268867296875}\right)V
          -\frac{1760376946}{3043753628540625}\right).
$$
The unique positive zero of this difference lies in $(304,305)$.
Here the two degree-thirteen coefficients agree and are strictly
negative. The vanishing is for the sum over the ordered intervals.

## Two ordered recursions

On the modes $t(x^p y^q)$ use the derivations $x\partial_y,y\partial_x$.
For $2\le m\le n$, the [cubic recursion](line_six.cpp) follows by
Jacobi from $[t_{m-1,0},t_{2,1}]=(m-1)t_{m,0}$,
$$
 (m-1)[t_{m,0},t_{0,n}]
 =\frac{2n}{n+1}x\partial_y[t_{m-1,0},t_{0,n+1}]
   -[t_{2,1},[t_{m-1,0},t_{0,n}]] .
$$
For nonnegative mode labels the last action uses
$$
\begin{aligned}
 [t_{2,1},t_{r,s}]={}&
 (2s-r)t_{r+1,s}
 -\frac{r s(s-1)}4\sigma_2 t_{r-1,s-2}\\
 &-\frac{3\sigma_3 r!s!}{2(r+s)!}
 \sum_{\substack{a+c=r-1,\ b+f=s-2\\\mathrm{ordered\ mode\ splits}}}
 \frac{(a+b+1)!(c+f+1)!}{a!b!c!f!}t_{a,b}t_{c,f}.
\end{aligned}
$$
Apply $s!(x\partial_y)^r/(r+s)!$ to the [seed](comparison.md#which-algebra)
$[t_{3,0},t_{0,r+s}]$. The resulting pairs have
$a+c=r,b+f=s-3$ and the positive factorial weight above.
Apply $y\partial_x$, subtract $r[t_{3,0},t_{r-1,s+1}]$, then divide
by three. The three split contributions multiply the positive weight
by $b/3,f/3,-(s+1)/3$, whose sum is $-1$.

The [quartic recursion](line_quartic.hpp) uses
$$
 6t_{3,1}=[t_{3,0},t_{1,2}],\qquad
 (m-2)t_{m,0}=[t_{m-2,0},t_{3,1}]\qquad(m\ge3).
$$
Both identities follow since higher contractions require at least
three powers of $y$. Acting by the two cubics in opposite orders,
subtracting and dividing by six gives
$$
\begin{aligned}
 [t_{3,1},t_{0,n}]&=3n t_{2,n}
   +\tfrac14n(n-1)(n-2)\sigma_2 t_{0,n-2}\\
   &\quad+\sigma_3\!
   \sum_{\substack{j+k=n-2\\\mathrm{ordered\ mode\ splits}}}
     \frac{n(3jk+2j+2k)}{2(n+1)} t_{0,j}t_{0,k}.
\end{aligned}
$$
The slot $t_{2,n}$ uses $(x\partial_y)^2t_{0,n+2}/((n+1)(n+2))$.
All remaining slots have pure powers of $y$. Start both recursions
from $[t_{m,0},t_{0,n}]=mn t_{m-1,n-1}$ for $m=1,2$.

## Projection and checks

For an ordered word of length $L$, let $A,e$ count the powers of
$\sigma_2,\sigma_3$ in its projection on $t_{0,0}$. Each
commutation replacing two slots by $k$ slots at
$\sigma_2^j\sigma_3^{k-1}$ removes $2j+2k-1$ from each exponent
sum. Thus the number $D$ of commutations and each exponent sum obey
$$
 D=e+L-1,\qquad
 \sum_{\mathrm{slots}\ i}p_i=\sum_{\mathrm{slots}\ i}q_i
 =3D+2A-2L+2,\qquad L\le D+1 .
$$
A slot whose degree exceeds either sum cannot couple to a singlet
with the others by the $SL_2$ highest weight bound. At $L>1$ a
central factor kills this projection since it adds a symmetric letter.

For each multiset the adjacent differences are obtained by inserting
the commutators with $D-1$ commutations left. Set the mean over
orders to zero at $L>1$. For a mixed commutator transfer
$x\partial_y,y\partial_x$ to the other slots with a minus sign by
rotation invariance. The remaining brackets have pure powers.
In a bracket of two original generators the initial $\sigma_3$ power
is $L-1$, so its final power is $D$. At $\sigma_2^i$ the
[determinant power](comparison.md#linear-coefficients) is $1+2i+3D$,
necessarily odd. Through degree nineteen this gives $D\le6$.

The two recursions use opposite choices of adjacent descent.
They have different ordered contributions at $D=4,6$ and equal
rational totals. For example the [degree-thirteen sum](quantum.md)
in the quartic recursion is
$$
 \frac{3783554284}{848925}
 +\frac{3074610727733}{373527000}
 +\frac{9193485341}{53361000}
 =\frac{74269156}{5775}.
$$
The two independent ordered recursions were developed by `line_recheck`.
The [driver](line_six.py) compares all 22 coefficients and checks the
seven [endpoint values](endpoint.log) at $D=2$. Every Moyal coefficient
is checked against the binomial formula. Each recursion tests 4,805,093
adjacent differences and 2,218,761 rotation identities.
The [log](line_six.log) lists $D,A,L$ in each sector followed by
multisets, words, nonzero projections, adjacent differences, recursive
rotation evaluations and Ward equations. Coefficient rows give
$1+2i+3D,i,D$, the central value, its quotient by $((1+2i+3D)!)^2$
and the latter times $24^i(-1536)^{D/2}$.

Run with Python 3.10 or later, C++17, 64-bit `long` and GMP with
its C++ interface. Set `CXX` and `GMP_PREFIX` if needed.

~~~sh
python3 -IB line_six.py | cmp - line_six.log
~~~
