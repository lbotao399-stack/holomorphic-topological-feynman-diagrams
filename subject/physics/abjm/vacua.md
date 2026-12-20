# Generic Bethe vacua at arbitrary ABJ ranks

**[P+C]** Count the [regular Bethe solutions](complement.md)
of $U(r)_k\times U(n)_{-k}$, $k>0$, modulo both Weyl groups
at generic flavour and topological fugacities. The count is the
genus-one Bethe sum. Its generating function in rank variables
$X,Y$ is

$$
 \boxed{\displaystyle
 \prod_{j\ge0}(1+X^{j+1}Y^j)^k(1+X^jY^{j+1})^k.}
 \tag{1}
$$

At $r=n$ it equals the two-torus vacuum index of mass-deformed
ABJM computed by [Kim and Kim (1.2), §3](https://arxiv.org/abs/1001.3153).
The derivation here uses the undeformed two-node equations
with generic fugacities. It also determines the first nonzero
coefficient for every rank difference.

## Orbit of unequal ranks

Keep the more general signed levels $(k+h,-k)$, $h\ge0$ for
the moment. Use the [octahedron recurrence (1)–(3)](octahedron.md)
and take one occupied alternating orbit at $q=p$.
Write $R,S$ for its two ranks. Multiplication over this orbit
gives

$$
 (\xi_1(\omega/\sqrt P)^{k+h})^R
 (\xi_2\omega^{-k})^S p^L=1,\qquad
 L=(k+h)\sum_{\substack{i\ {\rm even}\\\mathrm{sites}}}i e_{0,i}
 -k\sum_{\substack{i\ {\rm odd}\\\mathrm{sites}}}i e_{1,i}.
 \tag{2}
$$

If $(k+h)R-kS=0$, independent topological sources exclude the
orbit. In particular **equal nonzero ranks in one orbit are
impossible for $h=0$**.

Let $M_m$ be the sum of the multiplicities over the sites in
row $m$. With no source in (3) of the recurrence,
$M_m=R+m(S-R)$ for every integer $m$. Nonnegativity in both
directions then requires $R=S$. For $R\ne S$ there must
therefore be a source, say $t_s(\omega p^{i_0})=1$.
Eliminating $\omega$ between this equation and (2) and
comparing the two independent powers of $\xi_1,\xi_2$ gives

$$
 R(s-1)=Ss.
$$

Thus $s$ is unique, $k+sh\ne0$, and $i_0$ is unique since
$p$ has infinite order. The single unit source makes
$M_{m+1}-M_m$ jump by one at $s$.

* For $s\ge1$, $(R,S)=l(s,s-1)$ with $l$ a positive integer.
  The slopes before and after $s$ are $-l,1-l$. Hence $l=1$.
* For $s\le0$, $(R,S)=l(-s,1-s)$. The slopes are $l-1,l$.
  Again $l=1$.

In either case $M_s=0$ and all rows on the empty side vanish.
The next nonempty row consists of the source site. The row
at distance $j\ge1$ on the occupied side has one copy at
each of

$$
 i_0-j+1,\ i_0-j+3,\ \ldots,\ i_0+j-1 .
$$

This follows directly by adding the two neighbouring translates
of one row and subtracting the preceding row. In rows $0,1$
together there is one consecutive odd interval. Its central
value $z=\omega p^{i_0}$ solves

$$
 \big[\xi_1(z/\sqrt P)^{k+h}\big]^s
 \big[\xi_2 z^{-k}\big]^{s-1}=1.
 \tag{3}
$$

There are exactly $|k+sh|$ choices. Different choices are in
different orbits by independence of the sources and the
infinite order of $p$. For $k+sh=0$ there are none.

## Lifting each collection

Choose any finite collection of different such intervals.
At an adjacent pair write $u=\sqrt P x_i$ for the first-node
coordinate and $v$ for the second. For the edge with
$v/u\to p^\sigma$, $\sigma=\pm1$, use

$$
 v/u=p^\sigma(1+\epsilon w),\qquad q=p(1+\epsilon).
$$

Together with one central value per interval these are
coordinates because each interval is a path. The edge
factor in the first-node equation tends to

$$
 \frac{(v-qu)(v-u/q)}{(v-pu)(v-u/p)}
 \ \longrightarrow\ \frac{w-\sigma}{w} .
$$

Its reciprocal occurs at the second node. All other
interactions tend to one. Multiply the equations on each
prefix of the path. A proper prefix leaves just one edge
factor or its inverse. The product of classical factors
on that prefix is finite and nonzero and cannot be one.
Indeed eliminating the centre using (3) would require its
two ranks to be proportional to the coprime ranks of the
full interval. This is impossible for a nonempty proper
prefix. Thus each $w$ is uniquely fixed, finite and different
from $0,\sigma$. This scaling is also necessary, since the
unscaled ratio of the two vanishing linear factors must
have a finite nonzero limit different from one.

The full product fixes the centre by (3) or its inverse.
The reduced logarithmic derivative there is $\pm(k+sh)$.
Each proper prefix has nonzero logarithmic derivative in
its own $w$, equal to $\pm\sigma/(w(w-\sigma))$.
The limiting Jacobian is triangular with nonzero determinant.
The equations in these coordinates extend across $\epsilon=0$,
so every collection lifts uniquely to a simple off-pole
solution. This argument counts unordered roots directly.

For $h=0$ these collections exhaust the solutions over the
algebraic closure of the generic parameter field, by the
Puiseux argument and the orbit classification. A positive
dimensional fibre would also give infinitely many points over
that algebraic closure. The finite simple count gives the
generic degree. The positive $s=j+1$ and nonpositive $s=-j$
families now give (1). When $h>0$ the same proof counts
all collections without an equal-rank orbit, with the two
exponents replaced by $k+(j+1)h$ and $|k-jh|$.

## Wrapped D6 bound and threshold degeneracy

Return to $h=0$. Fix $d=n-r$ and use $X=t/y$, $Y=y$.
The Jacobi triple product on each of the $k$ copies gives

$$
 \sum_{\substack{r\ge0,\ r+d\ge0\\\mathrm{ranks}}}
 \#\{\text{vacua at }(r,r+d)\}\,t^r
 =
 \frac{
 \displaystyle\sum_{\substack{
 \boldsymbol\ell\in\mathbb Z^k,\ \ell_1+\cdots+\ell_k=d\\
 \mathrm{lattice\ points}}}
 t^{(\ell_1^2+\cdots+\ell_k^2-d)/2}}
 {\displaystyle\prod_{j\ge1}(1-t^j)^k}.
 \tag{4}
$$

For $d=0$ this is precisely the cited index. In particular
$k=1$ gives the ordinary partition numbers.
Write $d=kL+f$, $0\le f<k$, allowing negative $L$.
Transferring one unit between two entries differing by at
least two strictly decreases the exponent. The minimum has
$f$ entries $L+1$ and $k-f$ entries $L$. Consequently

$$
 r_{\min}=kL(L-1)/2+fL,\qquad
 \#\{\text{vacua at threshold}\}=\binom{k}{f}.
$$

Using the [wrapped D6 endpoint number](page.md) in Page
gauge $j$,

$$
 Q(j)=r+jd+k j(j-1)/2,\qquad Q(j+1)-Q(j)=d+jk,
$$

gives the exact criterion

$$
 \boxed{\displaystyle
 \#\{\text{vacua}\}>0
 \quad\Longleftrightarrow\quad
 \min_{j\in\mathbb Z} Q(j)=Q(-L)=r-r_{\min}\ge0.}
$$

The denominator in (4) has a positive coefficient at every
nonnegative order. Shifting every $\ell_i$ by $-L$ reduces
the full count to ranks $(r-r_{\min},r-r_{\min}+f)$.
Thus the vacuum number is unchanged by reducing both the
Page gauge and the rank difference. This statement uses
opposite levels. For $h>0$ the Page polynomial is cubic.

Run `python subject/physics/abjm/vacua.py` with python-flint.
The finite-field check lifts the original rational equations to
fifth order before performing 36 polynomial divisions.

[Replay](vacua.py) · [Results](vacua.log) · [Nonzero level sum](mass_vacua.md)
