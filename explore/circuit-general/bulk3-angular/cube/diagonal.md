# Angular moments after changing the star dimension

The [calculation of 298](README.md) produces odd simple poles on the
real axis. The following evaluations apply to the separate integrals
before the cancellations in the signed sum.

Use $b=\bar z$, $W=z-b$, $A=zb$, $E=(1-z)(1-b)$, $X=\log A$,
$Y=\log E$ and the [word conventions](../../zigzag-angular/diagonal.md)
$F=P_{01}-P_{10}$, $G=P_{010}$. Put $g=G(1-z)$ and
$L=G-X^2Y/6$. For an even function $P$ under conjugation write
$$
 J(P)=\int_{\mathbb C}\frac{F P}{W b}\frac{d^2z}{\pi}.
$$
The same integral with $b-1$ in place of $b$ is $-J(P(1-z))$
by reflection. We obtain

| $P$ | $J(P)$ |
|---|---|
| $1$ | $2\zeta(3)$ |
| $X,\ X^3$ | $0$ |
| $Y$ | $-6\zeta(4)$ |
| $X^2,\ XY,\ Y^2$ | $8\zeta(5),\ 4\zeta(5),\ 6\zeta(5)$ respectively |
| $X^2Y,\ XY^2$ | $24\zeta(3)^2-40\zeta(6)$ |
| $L$ | $80\zeta(6)/3$ |
| $G$ | $4\zeta(3)^2+20\zeta(6)$ |
| $g$ | $8\zeta(3)^2-20\zeta(6)$ |

## Inversion and the combined sum

The differential equations are
$$
 \partial_z F=\frac X{z-1}-\frac Yz,\qquad
 6\partial_z L=\frac{XY+3F}z-\frac{X^2}{z-1}.
$$
The $b$ derivatives follow by conjugation and parity. On the unit disk
the equations with the value at zero give
$$
\begin{aligned}
 \frac F W&=\sum_{n\ge1}\left(\frac2{n^2}-\frac Xn\right)
                   \sum_{j=0}^{n-1}z^j b^{n-1-j},\\
 L&=\sum_{m\ge1}\left(\frac2{m^3}-\frac X{m^2}
                         +\frac{X^2}{6m}\right)(z^m+b^m).
\end{aligned}                                                   \tag{1}
$$
In fact $Y=-\sum_{m\ge1}(z^m+b^m)/m$ there. These series also give
$L(1)=4\zeta(3)$ by taking the radial limit.

Both $z\mapsto1-z$ and $z\mapsto1/z$ negate $F$, as seen from its
derivatives and its vanishing on the real axis. Substitution in
the equation for $L$ now gives
$$
 L(1/z)=L(z),\qquad L(z)+L(1-z)+L(1-1/z)=4\zeta(3).            \tag{2}
$$
For the first identity the difference is constant and the change
of variable is involutive. For the sum the new triples $(X,Y,F)$
are $(Y,X,-F)$ and $(Y-X,-X,F)$. Both derivatives of the sum
vanish. Send $z$ to zero along the real axis and use the first
identity to evaluate the last term. Reflection of the series gives
at most logarithmic growth for $F/W$ at one. The second identity
and inversion bound $L$ there. At zero $F/W$ grows at most
logarithmically by (1). These bounds and inversion give absolute
convergence for the moments in the table.

Under $z\mapsto1/z$ the measure with density $F/(Wb)$ acquires
$z$ in place of $b$ in the denominator. Conjugation changes this
back. Thus $J$ is invariant under substituting $(-X,Y-X)$ for
$(X,Y)$, with $L$ unchanged. In particular
$$
 J(X)=J(X^3)=0,\quad 2J(XY)=J(X^2),\quad J(XY^2)=J(X^2Y),
 \quad J(L)+2J(L(1-z))=4\zeta(3)J(1).                           \tag{3}
$$
Writing $I$ for the same functional on the unit disk, its angular
average in (1) without the second series requires $n=2k$. Integration
in $A$ gives
$$
 I(X^p)=(-1)^p p!(p+2)\zeta(p+3)/2.
$$
In particular $J(1)=2\zeta(3)$ and $J(X^2)=8\zeta(5)$.

To handle $Y^2$, apply $\partial_z+\partial_b$ to $XY^2 F/W$.
The boundary at infinity vanishes since $F/W$ is bounded there by
a constant times $(1+\log A)/A$. The small-circle terms vanish
by the logarithmic bounds above. Since the derivative of $F/W$
is $-X/E+Y/A$, reflection and conjugation give
$$
 2J(Y^2)-4J(XY)=
 \int_{\mathbb C}\left(\frac{X^2Y^2}{E}-\frac{XY^3}A\right)
 \frac{d^2z}{\pi}=-4\zeta(5).                                     \tag{4}
$$
For the last equality use the two-point integral
$$
 \int_{\mathbb C} A^{a-1}E^b\frac{d^2z}{\pi}=
 \frac{b}{a(a+b)}
 \exp\left(2\sum_{\substack{k\ge3\\k\ \mathrm{odd}}}
 \frac{\zeta(k)}k\big[(a+b)^k-a^k-b^k\big]\right)
$$
where $b$ here denotes a complex exponent. For
$\Re a>0,\ \Re b>-1,\ \Re(a+b)<0$ this follows by two Gaussian
parameters and the beta integral, giving
$\Gamma(a)\Gamma(1+b)\Gamma(-a-b)/
[\Gamma(1-a)\Gamma(-b)\Gamma(1+a+b)]$.
Subtract $A^{a-1}$ on $A<1$ and $A^{a+b-1}$ on $A>1$ to make
the remainder analytic at $(0,0)$, removing $1/a-1/(a+b)$.
The homogeneous degree-four term is
$2\zeta(5)b^2(a^2+ab+b^2)$. The required derivatives have values
$8\zeta(5)$ and $12\zeta(5)$ after reflecting the first term of
(4). The same infinity subtraction occurs in both and cancels.
Reflection shifts the cutoff circle by one, with boundary error
bounded by a constant times $(1+\log R)^4/R$ at radius $R$.

Equations (1) through (4) suffice for the full signed sum.
The [replay](evaluate.py) retains $J(Y),J(X^2Y),J(L)$ as three
separate formal inputs. All three coefficients vanish before
evaluating any of them.

## The separate paths

We now evaluate those three additional moments. In (1) multiply
by a term with $z^m+b^m$. Including the factor $1/b$, angular
integration requires $n+m=2k$ with $1\le m\le k$. Both monomials
contribute unless $m=k$, in which case only $b^m$ contributes.
The radial power is $A^{k-1}$. All termwise integrations below
are justified by absolute summability. For $r=|z|$ near one
the first series is majorized by
$\sum_{n\ge1}(2/n+|X|)r^{n-1}$, bounded by a constant times
$1+|\log(1-r)|$. The second series and that for $Y$ obey
the same bound there. At zero only logarithms remain after
cancelling $1/r$ against the area element.

For each $k,m$ multiply by $2-\mathbf1_{m=k}$ and sum. Using
$\int_0^1 A^{k-1}(-\log A)^j\,dA=j!/k^{j+1}$, the summands before
this multiplicity are
$$
\begin{array}{rcl}
 -I(Y)&:&
  \dfrac{1}{k^3}\left(\dfrac1m+\dfrac1n\right)+\dfrac1{k^2n^2},\\[3pt]
 -I(X^2Y)&:&
  \dfrac4{k^5}\left(\dfrac1m+\dfrac1n\right)+\dfrac2{k^4n^2},\\[3pt]
 I(L)&:&
 \dfrac2{k^3m^3}+\dfrac4{3k^4n^2}+\dfrac3{k^4m^2}
              +\dfrac8{3k^5}\left(\dfrac1m+\dfrac1n\right).
\end{array}
$$

Set $A_p=\sum_{k\ge1}\sum_{j=1}^{2k-1}k^{-p}j^{-1}$ and
$B_p=\sum_{k\ge1}\sum_{j=1}^{2k-1}k^{-p}j^{-2}$.
Use $\zeta(r,s)=\sum_{n>m\ge1}n^{-r}m^{-s}$, with a bar on
$r$ inserting $(-1)^n$. Sum the preceding rows using
$J(Y)=2I(Y)-I(X)$, $J(X^2Y)=2I(X^2Y)-I(X^3)$ and $J(L)=2I(L)$.
This gives
$$
\begin{aligned}
 J(Y)&=-4(A_3+B_2)+4\zeta(2,2)+7\zeta(4)/2,\\
 J(X^2Y)&=-8(B_4+2A_5)+8\zeta(4,2)+19\zeta(6),\\
 J(L)&=8\zeta(3,3)+20\zeta(4,2)/3+22\zeta(6)/3
                                      +16(B_4+2A_5)/3 .
\end{aligned}                                                     \tag{5}
$$

Even outer index selection gives
$$
 A_3+B_2=4[\zeta(3,1)+\zeta(\bar3,1)]
           +2[\zeta(2,2)+\zeta(\bar2,2)]=25\zeta(4)/8.
$$
The two ordinary terms are the shuffle of $\zeta(2)^2$,
the two signed terms the shuffle of $(-\zeta(2)/2)^2$.
Also $2\zeta(2,2)=\zeta(2)^2-\zeta(4)=3\zeta(4)/2$.

At weight six the extra identity needed is
$$
 \zeta(\bar4,2)+4\zeta(\bar5,1)=
             \frac34\zeta(3)^2-\frac{175}{192}\zeta(6).             \tag{6}
$$
An exact finite proof follows. Use words with letters $0,1,-1$
integrated on $0<t_1<\cdots<t_6<1$ with forms $dt/t$ at zero
and $a\,dt/(1-at)$ for the letter $a=\pm1$. Admit words beginning
with a nonzero letter and ending with a letter other than $1$.
By geometric expansion, a sum with decreasing indices $n_i$,
powers $s_i$ and signs $\epsilon_i^{n_i}$ has blocks
$(\epsilon_1\cdots\epsilon_i,0^{s_i-1})$ in reverse order.
For alternating outer exponent one, take the upper endpoint below one
then pass to the limit by Abel summation. Convergence follows by
summation by parts since the inner partial sum grows at most
polylogarithmically and its increments are bounded by a polynomial
in $\log n$ divided by $n$. Thus both sorting simplex coordinates
and sorting summation indices are valid. For the latter take
a common finite cutoff first.

[diagonal.py](diagonal.py) uses the following rational equations
among 196 words of depth at most four and the symbol $\zeta(3)^2$.

* Equate interleavings of two words to interleavings of their
  signed sums with ties allowed. A tie adds powers and multiplies
  signs. Use all weight splits $1+5,2+4,3+3$ with the stated
  convergence and depth conditions.
* For single sums at $2+4,3+3$, also expand the interleavings
  using $\zeta(2)\zeta(4)=7\zeta(6)/4$ and the single alternating
  factor $2^{1-s}-1$ at exponent $s$.
* Summing over all signs on a convergent ordinary word of depth
  $d$ gives $2^{d-6}$ times its value by even-index selection.

The 176 product, seven single and fifteen distribution equations
have rational rank 154. The [receipt](diagonal.json) gives
the multipliers for (6) by zero-based row number. The program
checks multiplication back on all 197 columns, simultaneously
with the three ordinary identities
$$
 \zeta(3,3)=\tfrac12(\zeta(3)^2-\zeta(6)),\quad
 \zeta(4,2)=\zeta(3)^2-\tfrac43\zeta(6),\quad
 \zeta(5,1)=\tfrac34\zeta(6)-\tfrac12\zeta(3)^2 .
$$
Only equalities are needed. No independence of periods enters.
Therefore
$$
 B_4+2A_5=8[\zeta(4,2)+4\zeta(5,1)+\zeta(\bar4,2)+4\zeta(\bar5,1)]
   =-2\zeta(3)^2+\tfrac{145}{24}\zeta(6).
$$
This proves the table by (5), with $G,g$ obtained from (3).
