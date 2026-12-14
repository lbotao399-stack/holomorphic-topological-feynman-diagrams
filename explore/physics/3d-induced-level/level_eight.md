# The nonzero-level comparison at spins seven and eight

Use the [spin-six conventions](level_six.md). In this fixed
two-flavour neutral relative sector, for each of the three spins
$J=6,7,8$ and any nonzero level $k$, one has
$$
 P_{J,0}(E_\infty(0))=P_{J,0}(H(Q_0(k)))
 \quad\Longleftrightarrow\quad u^2\ne v^2
$$
for real charges $(u,v)$. The absolute comparison follows by multiplying
both sides by $1+x$. This is a statement about graded dimensions.
For the algebraic family with $u\ne0$ and $z=v/u$ complex, equality
holds exactly off the roots of
$$
                    (z^4-1)(z^2-z+1).
$$
Take [the differentiated arrows](derivatives.md) for the generic
fourth-order input. An independent elimination proves the remaining
claims, in particular the specializations where those generic rank
bounds do not apply.

The subsequent [fourth and sixth computations](special_fourth.md)
give the exact discrepancy at every exceptional ratio. In the table
below the upper endpoint is attained in each case.

## Relative dimensions

For $z\ne0$ write $(a,b)$ for $3x+ax^2+bx^3$. The last column
bounds the integer $m$ in
$$
       P(E_\infty)-P(H(Q_0(k)))=m x^2(1+x).
$$
It suffices to bound the unknown exceptional ranks to decide equality.
All values in the third and fourth columns are exact.
Generic means $z\ne0$ off the displayed roots.

| $J$ | Condition | $P(E_3)$ | $P(H(Q_0(k)))$ | $m$ |
|---:|---|---:|---:|---:|
| 7 | generic | $(25,6)$ | $(24,5)$ | $0$ |
| 7 | $z^2-z+1=0$ | $(25,6)$ | $(24,5)$ | $1$ |
| 7 | $z=1$ | $(30,11)$ | $(26,7)$ | $2\le m\le4$ |
| 7 | $z=-1$ | $(31,12)$ | $(28,9)$ | $1\le m\le3$ |
| 7 | $z^2+1=0$ | $(27,8)$ | $(24,5)$ | $2\le m\le3$ |
| 8 | generic | $(28,21)$ | $(27,20)$ | $0$ |
| 8 | $z^2-z+1=0$ | $(28,21)$ | $(27,20)$ | $1$ |
| 8 | $z=1$ | $(36,29)$ | $(30,23)$ | $2\le m\le6$ |
| 8 | $z=-1$ | $(39,32)$ | $(33,26)$ | $1\le m\le6$ |
| 8 | $z^2+1=0$ | $(30,23)$ | $(27,20)$ | $2\le m\le3$ |

If exactly one charge vanishes, interchange the species if needed.
The third and final pages and the nonzero-level cohomology all have
series
$$
 \begin{aligned}
 J=7 &: 9x+57x^2+33x^3+x^4,\\
 J=8 &: 10x+78x^2+70x^3+6x^4 .
 \end{aligned}
$$
Here there are no surviving source-target pairs for higher orders.
If both charges vanish the entire zero-level complex survives, with
1,160 or 2,412 monomials. At nonzero level removing the free
gauge pairs leaves 164 or 288 matter monomials.

## Ranks and all exceptional ratios

The [calculation](level_eight.py) uses the jets and the polynomial
classical and two-loop operators of [derivatives.py](derivatives.py).
It checks the classical square and the anticommutator on every
monomial, and takes the classical, two-step and square block ranks
as in [the spin-six proof](level_six.md#recovering-the-arrows).
All induced squares are zero. At nonzero level the matter quotient
from that proof has dimensions in $R=1,2,3,4$ given by
$(14,84,60,6)$ and $(16,124,126,22)$. Its differential is the
classical action with the replacement
$$
 c_{j+1}=k^{-1}\partial^j(\psi_1\phi_1+z\psi_2\phi_2)
$$
after scaling $u$ to one. Only an overall factor depends on $k$.
For example the outgoing rank in $R=2$ is generically $49$ or $84$.
At $z=1$ the losses are $2,3$ and at $z=-1$ they are $4,6$.

Here is the specialization procedure. For each polynomial matrix
choose a pivot $p$ and an entry $q$ to clear in its row. Replace
the other column by $p/g$ times that column minus $q/g$ times
the pivot column, where $g$ is their polynomial greatest common
divisor. Record $p$ and every common factor divided out of any
column. Thus the resulting rank is proved at all points where
the recorded polynomials do not vanish. For longer lists repeat
from the initial matrix in reverse order and intersect the two
exceptional sets by taking greatest common divisors against the
second product. Either successful elimination suffices. Finally,
for every remaining irreducible factor $f$ redo elimination on
the original matrix over $\mathbb Q[z]/(f)$, using a Bézout
identity for every pivot inverse. Consequently no generic
denominator or particular choice of specializations is assumed
safe. The only actual rank losses for these lower-order matrices
occur on $z(z^4-1)=0$.

## Why the bounds decide equality

Use the [spin-six pair](fourth.md) $X,Y$. Write $j=J-6$.
At **every** $z\ne0$ adjoining $\partial^j X$ to the outgoing
classical matrix at $(R,a)=(1,4)$ raises its rank by one, and
adjoining $\widehat Q_2\partial^jX$ to the matrix at $(2,2)$
does not change its rank. No $d_2$ enters $(2,4)$ or $(3,0)$.
These statements are checked by the same polynomial elimination,
including the exceptional factors. Thus $[\partial^j X]$ is
nonzero on the third page, and $[\partial^jY]$ survives there
as a pure ghost. Current conservation gives
$$
 d_4[\partial^jX]=-\frac{(z^4-1)(z^3+1)}{6z}
                      [\partial^jY]
$$
in the rescaled rational convention. The differentiated lift used
here exists at $z=\pm1$ as well because the original
[polynomial certificates](fourth.json) have only powers of
$z$ in their nonconstant denominators.

For $z\ne0$ every further arrow must start at $R=2,a\ge4$
and end at $R=3$. At the generic ratios and the primitive sixth
roots that source has dimension one. At the other exceptional
ratios the displayed differentiated source lies in the kernel.
It has count four and cannot support a later outgoing arrow.
It has no incoming arrow either. Thus at most the total size
of these $R=2$ sources **minus one** can be lost over all
remaining orders. The sizes at $1,-1$ and the roots of $z^2+1$
are respectively $3,3,2$ at spin seven and $5,6,2$ at spin
eight. Subtracting the maximal losses from the third-page
differences gives the positive lower bounds in the table.
This argument leaves evaluation of the other exceptional arrows
separate.

The [receipt](level_eight.json) uses the spin-six matrix
labels with X and L denoting the two augmented matrices just
described. Each rank record gives generic rank, rank losses and
all retested factors, including those with zero loss. Coefficients
of polynomials are listed in ascending degree.

~~~sh
python3 -B level_eight.py | cmp - level_eight.json
~~~
