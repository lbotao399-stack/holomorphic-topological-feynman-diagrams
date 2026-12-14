# Full neutral level comparison at spins nine and ten

Use the [all-spin lower-degree theorem](level_all.md), with two
nonzero real charges of unequal magnitudes and both flavour
charges zero. The *entire* relative series at zero level after
the quantum differential and at any nonzero level after the
classical differential are equal. With $x$ recording $R$, they are
$$
 \begin{array}{c|l}
 J&\text{common relative series}\\ \hline
 9&3x+33x^2+46x^3\\
 10&3x+36x^2+82x^3+x^4 .
 \end{array}
$$
For the absolute series multiply by $1+x$. At spin ten there
is a new nonzero differential in each of orders two and four,
both from $R=3$ to $R=4$.

## A two-loop detector at arbitrarily many ghosts

Use ordinary jets and the variable $a$ counting $B,\psi$ letters.
Normalize the charges to $(1,t)$, $t=v/u$. The general case follows
by rescaling the classical differential by $u$ and the two-loop one
by $u^3$. At
$$
 R=n,\qquad a=1,\qquad J=n(n+1)/2,\qquad n\ge3,
$$
a pure $B$ with $n$ positive ghosts is too expensive by one unit of
spin. On the remaining ordered words define a functional by
$$
 \lambda_n\left(\phi_{i,r}\psi_{i,s}
             c_1\cdots\widehat{c_d}\cdots c_n\right)
    = b_i\,(-1)^{d-1}\frac{r!s!}{d!},
 \quad d=r+s+1,\qquad b_1=-t,\ b_2=1 ,
$$
zero on other words. The hat omits the indicated letter.

This functional kills the classical image. A differentiated $B$
gives zero by $b_1+t b_2=0$. For a matter pair with $n-2$ spectator
ghosts the only relevant lists omit two indices $d<e$. Then
$r+s=d+e-1$ before the differential. Inserting $c_d$ or $c_e$
and pairing gives common magnitude factors
$q_i b_i r!s!/(d!e!)$. The two insertion signs are opposite
because $c_e$ passes the missing $d$ position. The remaining
multipliers are equal since
$$
 {\bf1}_{r\ge d}-{\bf1}_{s\ge d}
       ={\bf1}_{r\ge e}-{\bf1}_{s\ge e}.
$$
For example the first indicator compares
$\binom rd(r-d)!$ to $r!/d!$ when the scalar emits $c_d$.
Emitting from the partner has the opposite sign.

Let $Z_3$ denote the spin-six second generator at count three
obtained by the [double-pole connecting map](pure_bound.md#returning-to-ordinary-jets)
from
$$
 \frac{B^3}{p_1p_2}\,
 \frac{t\phi_{1,2}\phi_{2,1}-\phi_{1,1}\phi_{2,2}}{2},
 \qquad p_i=\phi_{i,0}.
$$
More explicitly, apply the classical differential omitting
$c_0$ to its numerator, keep the terms containing $p_2$, divide
those by $p_2$, apply the differential again and divide by $p_1$.
These are exact polynomial divisions. Its two-loop image satisfies
$$
 \lambda_n\left(\widehat Q_2(Z_3 c_4\cdots c_n)\right)
           =t(t-1)(t+1)^2(t^2+1)/2.                         \tag{1}
$$
Indeed the order-two graph never consumes any of the right-hand
ghosts, so all detected terms use the same matter slots as at
$n=3$. The [script](level_ten.py) computes the value for $n=4$
using the [direct path moments](../../../notes/reviews/2026-12-13-d4lift.py).
The charge degree is at most seven, one from the input, two
classical operations, three cubic vertices and the detector.
The values at $t=1,\ldots,8$ are
$$
 0,\ 45,\ 480,\ 2550,\ 9360,\ 27195,\ 67200,\ 147420 .
$$
These prove (1) by interpolation. This supplies a nonzero
two-loop image at every indicated triangular spin.

## Exhaustion through degree four and above

Use the [exact matrix replay](level_ten.json) over $\mathbb Q[t]$,
with the same [specialization method](level_eight.md#ranks-and-all-exceptional-ratios).
For each block perform sparse polynomial column elimination,
recording every nonconstant factor used to pivot or divide.
It gives the generic rank away from their roots. The recheck
modulo each irreducible candidate computes the exact losses
by division in the corresponding field. When two elimination
orders are used, only common exceptional factors require this
recheck. All nonzero losses here occur at $0,1,-1$.

At zero level compute the classical blocks at every count
out of $R\ge3$. For nonzero level compute the classical matter
blocks in the same degrees, using the
[contractible-pair reduction](level_six.md#exact-specialization).
The dimensions less consecutive ranks give the following complete
list of classical groups in $R\ge4$.

| Spin | Zero level, $(R,a)$ | Nonzero level, $R$ |
|---:|---|---|
| 9 | none | none |
| 10 | $(4,0),(4,1),(4,4)$ | $4$ |

All displayed groups have dimension one. At spin ten, (1) hits
$(4,1)$. The class $(4,0)$ is untouched at order two by the
[all-ghost theorem](pure_all.md), and is hit by $d_4[Xc_4]$,
where $X$ has spin six. Its coefficient on $c_1c_2c_3c_4$ is
$-(v^4-u^4)(v^3+u^3)/(6uv)$ in units of $N_2^2$.

The only possible source at count six for $(4,4)$ is
$H^3(D)_{6,10}$, a line by the extra classical block out of
$(2,6)$ in the replay. This line is the two-loop image of the
nonzero $R=2,a=8$ class by the
[injectivity theorem](pure_bound.md#detecting-every-source-with-at-least-five-counted-letters).
In particular it cannot support another two-loop arrow. All
$R=3$ classical sources at counts at least eight are zero, also
checked by the extra blocks in the replay. The class $(4,4)$
survives since it has no outgoing target. This proves the full
comparison above degree three.

Degrees zero through two agree by the all-spin theorem. Both
answers have the same Euler characteristic by finiteness at
each spin, $-16$ and $-48$ respectively from the monomial
counts. This determines the degree-three coefficients and
completes the proof.

~~~sh
python3 -B level_ten.py | cmp - level_ten.json
~~~
