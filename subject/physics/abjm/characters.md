# The genus-two flavour character of the shifted sector

**[P+C]** Take $U(1)_5\times U(2)_{-4}$ with the centre
shift and topological fugacities of [the Bethe sign calculation](twist.md).
For $a,b$ the two $A$ fugacities and $c,d$ the inverses of the
two $B$ fugacities, let $P=ab=cd=M^2$. The two doublet
characters are $u=(a+b)/M$ and $v=(c+d)/M$. Use the same
paired square-root choice as in [the complement identity](complement.md).
The sum of the [41 generic regular contributions](branches.md)
at genus two is independent of $M$ and equals

$$
 \boxed{\begin{aligned}
 Z_2={}&-33(u^4+v^4)+42uv(u^2+v^2)-9u^2v^2\\
       &+35(u^2+v^2)-674uv-510 .
 \end{aligned}}
\tag{1}
$$

In the [character convention](overlap.md) $[i,j]$ denotes
the two symmetric powers of the doublets. Substituting
$u^2-1,u^3-2u,u^4-3u^2+1$ for the first three higher
characters and likewise for $v$ gives

$$
\begin{aligned}
 Z_2={}&-33([4,0]+[0,4])+42([3,1]+[1,3])-9[2,2]\\
       &-73([2,0]+[0,2])-506[1,1]-581[0,0].
\end{aligned}
$$

This is a signed trace in the stated background convention.
At $u=v=5/\sqrt6$ one gets $-34445/12$, including the
[eleven pole limits](branches.md).

## Elimination without ordering the two colours

Write $x$ for the first holonomy and $v_1,v_2$ for the second
pair. Put $A=a+b$, $C=c+d$. The polynomials at fixed $x$ are

$$
 D(z)=z^2-Axz+Px^2,\qquad N(z)=z^2-Cxz+Px^2,\qquad
 Q(z)=z^4N(z)-D(z).
$$

Since $x^5=(v_1 v_2)^4$, the single variable $t=v_1v_2/x$
gives $x=t^4$ and $v_1v_2=t^5$. Set $S=v_1+v_2$ and
divide $Q(z)$ by $z^2-Sz+t^5$. Both coefficients of the
linear remainder must vanish. Their resultant in $S$ is

$$
 t^{37} p(t),\qquad
 \deg_t p=41,\quad [t^{41}]p=P,\quad p(0)=P^4 .
$$

The [replay](characters.py) constructs this resultant before
specializing the fugacities. At each interpolation point
$p$ is square-free and the coefficient of $S$ in the linear
subresultant is a unit modulo $p$. Solving it for $S$
makes both original remainders zero modulo $p$.
The discriminant $S^2-4t^5$, the matter denominators and
the scaled Jacobian are also units. This verifies that the
trace counts all 41 simple unordered solutions there.

For $T(z)=z(D'(z)-z^4N'(z))$, abbreviate evaluation at $v_i$
by a subscript $i$. From [the reduced determinant (4)](branches.md),
one handle in the quotient algebra is

$$
 H(t)=\frac{-3T_1 T_2-4(T_1D_2+T_2D_1)+80D_1D_2}
 {P x^2 t^{10}(4t^5-S^2)} .
\tag{2}
$$

To evaluate products use the linear remainders in $z$.
For example $(f v_1+g)(j v_2+k)$ plus its interchange
is $2fj t^5+(fk+gj)S+2gk$. Lagrange interpolation gives

$$
 Z_2=\frac{[t^{40}]\big(H(t)p'(t)\bmod p(t)\big)}{[t^{41}]p(t)} .
\tag{3}
$$

Indeed the polynomial interpolating $H p'$ is the sum over
the roots $\tau$ of $p$ of $H(\tau)p(t)/(t-\tau)$.

## Why a finite grid proves (1)

**Integrality.** Work over $\mathbb Q[A,C,P,P^{-1}]$.
Both $t$ and $1/t$ are integral by the two endpoint
coefficients of $p$. The $v_i$ are integral by monicity of
$Q$. The apparent diagonal pole in (2) cancels algebraically.
Put $L_i=T_i-4D_i=-v_i Q'(v_i)$. Its numerator becomes

$$
 -3L_1L_2-16(D_1L_2+D_2L_1).
$$

Factor $Q(z)=(z-v_1)(z-v_2)B(z)$ by monic division.
Then $L_i=-v_i(v_i-v_j)B(v_i)$ for $j\ne i$.
The first product contains $(v_1-v_2)^2$. The second contains
one difference explicitly and another from the antisymmetric
polynomial $D_1 v_2 B(v_2)-D_2 v_1 B(v_1)$, since $B$ is
symmetric in the two roots. Thus $H$ is integral over the
indicated ring. Its trace is rational over the fraction field
by (3), hence belongs to the ring by integral closure.

**The relative scale.** Replace $x$ by $X/M$.
All the matter and handle formulas now depend on $X,u,v$
and the two colours. The sole remaining scale in the
equations is $q=M^5$ in $X^5=q(v_1v_2)^4$.
Invariance under $M$ times a fifth root of unity makes
$Z_2$ a Laurent polynomial in $q$ with polynomial coefficients
in $u,v$.

For clarity, the orders below are powers of the indicated
local parameter in algebraic expansions, with nonzero leading
coefficients at generic fixed characters. As $q$ tends to zero
or infinity, $X$ must tend to zero or infinity. Otherwise
the monic second-node equation and its nonzero constant
term bound both colours away from zero and infinity.
At each end there are four colours of order one in magnitude
and two with the power of $X$, by the two rescalings in
[the branch count](branches.md). Let $j$ count how many
of the selected pair have the power of $X$.
For the order at $X=0$ use $X$ as local parameter, and
at $X=\infty$ use $1/X$. Equation (2) gives

| $j$ | order of $q$ at $X=0$ | lower bound on the order of $H$ at either end |
|---|---:|---:|
| 0 | 5 | $-2$ |
| 1 | 1 | $-2$ |
| 2 | $-3$ | $-4$ |

In fact the row $(D_i,T_i)/(X v_i)$, in the rescaled
polynomials, has pole order at most one for a bounded
nonzero colour. For a colour with the power of $X$ the row
has pole order at most zero at $X=0$ and four at infinity.
After multiplying by $v_i^{-2}$ the latter bound is two at
either end. The inverse vector determinant has a zero of
order one for the mixed pair. This proves the table.
The orders of $q$ at infinity have reversed signs.
Consequently the powers of $q$ lie between $-2$ and $2$.

**The flavour degree.** Replace $(u,v)$ by
$(\lambda u,\lambda v)$ at fixed $M\ne0$ and expand at
$\lambda=\infty$. In $p$ the degree in $\lambda$ is at most
four. A term $\lambda^j t^i$ has $j\le \min(i,41-i)$.
The degree-four terms have smallest and largest $t$ exponents
$4,37$ with nonzero coefficients. These are direct
[polynomial checks](characters.py). The upper Newton polygon
therefore gives four roots each of powers $-1,1$ in $\lambda$
and 33 roots of power zero. For each root, the powers of the
colours follow by balancing
$z^4(z^2-\lambda vXz+X^2)=z^2-\lambda uXz+X^2$.

| power of $t$ | power of $X$ | six colour powers | selected by $v_1 v_2=t^5$ | upper power of $H$ |
|---:|---:|---|---|---:|
| $-1$ | $-4$ | $-5,-3,0,0,0,0$ | $-5,0$ | 10 |
| 0 | 0 | $-1,0,0,0,0,1$ | $0,0$ or $-1,1$ | 4 |
| 1 | 4 | $0,0,0,0,3,5$ | $0,5$ | 10 |

For the last column include $v_i^{-2}$ in each scaled
Jacobian row. The upper powers for the first pair are $11,4$
and for the last $4,11$. The inverse vector factor subtracts
five in both cases. In the middle row two bounded colours
give powers $1,1$ and a mixed pair gives $3,3$ with two
subtracted. The four power-zero roots have distinct leading
coefficients, satisfying $z^4=1$ at the outer scales and
$z^4=u/v$ at the middle scale. This bounds the total degree
of the trace in $u,v$ by ten.

Finally take $M=1,2,3,4,5$. At each value evaluate (3) at
$u=3+i,v=15+j$ for nonnegative $i,j$ with $i+j\le10$.
These 66 points determine a polynomial of total degree
at most ten by successive restriction to $u=3,4,\ldots,13$
and division by the corresponding linear factor. After
multiplication by $q^2$ the five distinct values of $q$
determine the degree-four polynomial in $q$.
All 330 exact traces agree with (1).

Run `python subject/physics/abjm/characters.py` with SymPy
and `python-flint`. [Replay log](characters.log)
