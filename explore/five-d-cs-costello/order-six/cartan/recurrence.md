# Rational differential equations with finite initial data for every Cartan integral

The [33 six-loop directions](poles.md) and the [ten five-loop
directions](fold.md#five-loops-with-a-distinguished-square-root)
admit a uniform construction by ordinary differential equations. It
also works with further polynomial current factors after clearing
their denominators. We give order bounds, an exact subset recursion for
the initial data and geometric error control at the physical argument.
The deformation acts on the determinant after extracting its leading
monomial in each ordered region. It is auxiliary and has no assumed
physical interpretation.

For a single numerator and fixed square-root factor, one can use an
equation over the rationals of order at most
$$
        15!\,56^{14}\quad\text{or}\quad 12!\,37^{11}
$$
respectively. Sum these bounds if different distinguished marks occur.
These are constructive upper bounds, far larger than practical orders.
We exhibit an actual short recurrence on one physical slice below
and compute seven exact Taylor coefficients after **five integrations**
on the same cube. No unknown graph periods enter the initial data.

## Ordered lengths

Take $m=d+1$ positive lengths, with one fixed to one as the projective
section. Take $U$ the cotree polynomial of degree $h$, with positive
rational coefficients allowed. For a monomial of the numerator express
the density using log measures as
$$
                \frac{\prod t_i^{\alpha_i}}{U(t)^q}
                \prod_{i\ne\mathrm{fixed}}\frac{dt_i}{t_i},
           \qquad \sum\alpha_i=hq .
$$
For the two cases $q=15/2$. Each $\alpha_i$ includes one for the
measure and one half extra at the distinguished mark when present.
The polynomial degrees before the mark are 30 and 25. The argument
allows general positive rational $q$ and rational $\alpha_i$ with
fixed fractional parts. For partial integrals collect the fixed
edges into a single dummy length, substituting each fixed resistance
times that length. Assign its exponent by homogeneity. The value on
the dummy section one is unchanged.

Sort the lengths from largest to smallest, putting ratios of successive
lengths $u_1,\ldots,u_d$ in the unit cube. One can fix the largest
length to one since in log coordinates the change of section translates
all coordinates by the same amount and preserves absolute volume on
differences. The resulting ratios also have unit log Jacobian.
Write $S_i$ for the tail of lengths beginning just below ratio $i$,
and $b(S)$ for the minimum sum of exponents on $S$ among monomials of
$U$. With a dummy, include all its edges when it occurs in $S$.

One cotree attains all these minima. Build a spanning tree processing
edges from the smallest lengths up and accepting an edge if it creates
no cycle. At the end of each tail the accepted edges connect every
component of that tail. This realizes the maximum forest size in every
tail simultaneously, proving the assertion by complementation. Hence
$$
      U=\prod_i u_i^{b(S_i)}\,V(u),\qquad
      0<\mu\le V(0)\le V(u)\le V(1)=\tau .
$$
One may take $\mu$ the least nonzero coefficient of $U$. On a full
graph the total degree of $V$ is at most $h(m-h)$ by comparing the
sums of the $h$ largest and $h$ smallest positions. For grouped edges
use the actual difference of extreme weighted position sums.

The exponents $\alpha(S_i)-q b(S_i)$ in log measure must all be
positive for an absolutely convergent density. Indeed, collect the
least power of any ratio in the combined numerator with its assigned
fractional part. Its coefficient is a nonzero polynomial times a
monomial in the remaining positive ratios, since the change of
coordinates is invertible on monomials of fixed homogeneity. A
nonintegrable least power contradicts absolute convergence on a small
open box in the other coordinates. Thus after combining like terms,
convergence also holds monomial by monomial. The original position and
triangle formulas give this hypothesis separately before sums over
marked terms. Consequently a sector has an ordinary polynomial $R$
times $\prod_i u_i^{\sigma_i-1}$ in ordinary measure, with
$0<\sigma_i\le1$ the positive fractional representatives of these
log exponents.

Replace $V^{-q}$ by $\tau^{-q}D^{-q}$, where
$$
                    D=1-s(1-V/\tau).
$$
Let $F(s)$ be the sum of these integrals with the common $\tau^{-q}$
removed. The physical answer is $\tau^{-q}F(1)$ with the original
overall constants restored. Set $\rho=1-\mu/\tau$. The Taylor series
is analytic for $|s|\rho<1$. Its coefficient of degree $n$ is bounded
in modulus by $M(q)_n\rho^n/n!$, with $(q)_n=q(q+1)\cdots(q+n-1)$
and $M$ the zero-order integral replacing coefficients by their
absolute values. The tail from $n$ onwards at one is bounded by this
expression divided by
$1-\rho\max(1,(n+q)/(n+1))$ as soon as the latter is positive.

## Finite reduction and a bound on order

Here is a direct proof including boundaries. For a sector choose
$L=1+\deg V$ and temporarily replace $D$ by
$D+\varepsilon s\sum u_i^L$, still denoted by $D$. Replace $q$ by a
generic parameter $\lambda$. Work over $\mathbb Q(s,\varepsilon,\lambda)$
and on all faces setting some coordinates to one. Every integration by
parts below uses $u_i\partial_i$, so the lower endpoints give zero.
These operations hold for small $s$ by uniform analyticity and
$\sigma_i>0$.

On a face with $j$ free coordinates put
$g_i=u_i\partial_iD/s$ for its free indices. Modulo the $g_i$ every
polynomial reduces to a combination of the $L^j$ monomials of
individual powers below $L$. Replace any $u_i^L$ by lower-degree
terms using its coefficient $L\varepsilon$ in $g_i$. Fix any tie rule
and extend the reduction linearly. For the low monomials $v$ form
the square matrix of reductions of $Dv$. At $s=0$ it is the identity.
Thus it is invertible over the function field and one can write
every polynomial as
$$
                         D H+\sum_i g_i Q_i .
$$
No uniqueness of multivariate remainders is needed.

Use this identity first to reduce any integrand with denominator
$D^{\lambda+k}$ for $k>0$. The $D H$ part lowers $k$ directly.
For $g_iQ_i$ use
$u_i\partial_i D^{1-\lambda-k}=s(1-\lambda-k)g_i D^{-\lambda-k}$.
The resulting interior and upper face terms have $k$ lower by one.

At denominator $D^\lambda$ the same replacement of high powers works
under integration. For a monomial $Q$ of degree $a$, summing the
weighted derivatives of $Q D^{1-\lambda}$ gives, with the common
measure understood,
$$
 \left(a+\sum_i\sigma_i+L(1-\lambda)\right)Q D
 +(1-\lambda)Q\left(\sum_i u_i\partial_i D-LD\right)
$$
over $D^\lambda$, equal after integration to upper-face terms.
The second term has degree below $a+L$ and the first multiplier is
nonzero. Thus $Q D$ reduces to lower total degree and faces.
Integrating the single derivative in coordinate $i$ now reduces
$Q g_i$ in the same way, since its other term is a multiple of $Q D$.
The leading monomial of $Q g_i$ is $L\varepsilon Q u_i^L$.
This completes the reduction by induction on free dimension,
then pole order, then total degree, writing each boundary factor
$D^{1-\lambda}$ as $D/D^\lambda$.

All derivatives in $s$ therefore lie in the span of at most
$\sum_{j=0}^d\binom dj L^j=(L+1)^d$ integrals, counting faces.
Stack these lists across sectors. Reducing through one derivative
beyond the dimension bound supplies a nonzero scalar equation by
linear dependence of the coefficient rows. Clear its denominators,
divide out any common power of $\lambda-q$ and specialize to $q$.
Then divide out common powers of $\varepsilon$ and specialize to zero.
The resulting operator is nonzero and still annihilates the integral,
since the identities hold analytically near $s=0$ in both auxiliary
parameters. This proves the stated orders.

## Rational seeds without listing sector permutations

For a polynomial operator $\sum c_{kj}s^j\partial_s^k$ take the
least $w=j-k$ among its nonzero terms. In the coefficient equation at
$s^{n+w}$ the multiplier of $[s^n]F$ is
$$
                  \sum_{j-k=w}c_{kj}\prod_{i=0}^{k-1}(n-i).
$$
This is nonzero as a polynomial by distinct degrees. For $n$ at least
the order and beyond all its nonnegative integer roots, every other
term uses earlier coefficients. Thus only finitely many rational
initial values are necessary, with an effective stopping rule.

To compute them set $H(\varnothing)=1$ and for each nonempty proper
subset $S$ of the labels use
$$
 H(S)=\frac{\sum_{i\in S}H(S\setminus\{i\})}{\alpha(S)-q b(S)} .
$$
Use only the numerator on the full label set. This sums exactly the
products of the ratio moments over all nested tails, by choosing the
largest element in $S$ first. Extend the resulting linear functional
to numerators and denote it by $H_q$. Then
$$
 [s^n]F=\frac{(q)_n}{n!}
        \sum_{j=0}^n(-1)^j\binom nj\tau^{-j} H_{q+j}(P U^j).
$$
Here $P$ denotes the prescribed numerator with measure and any fixed
mark understood. This follows from the binomial expansion of
$(1-V/\tau)^n$ since the stripped monomial powers are exactly
those at exponent $q+j$ after multiplying by $U^j$.
All shifted gaps remain positive by the definition of $b$.
The recurrence for $H$ uses $O(m2^m)$ rational operations per
monomial in place of a permutation sum.

## Seven coefficients of the five-length signed density

Use the exact [marked core one numerator](signed5.md) at the
specified exterior lengths for the sixth power of matrix size.
Here $P$ includes the two distinguished square roots evaluated at
the fixed lengths. Leave $\pi$ outside. All **2,616** nonzero
coefficients of this five-variable polynomial are negative by
the [integer lift](lift.md#recovering-the-polynomial-numerator).
Consequently the integrand is strictly negative on the entire
positive orthant of these variables, as is every Taylor coefficient
of our deformation. This sign test uses no numerical quadrature.

Put $T_i=7t_i$ on edges $0,1,2,7,10$ and include $7^5$ in $P$.
Use a dummy length for the fixed exterior, obtaining
$\tau=9018659$ and $\mu=255339$. Among the 720 orderings the
degrees $8,9,10,11,12$ of $V$ occur $48,240,192,48,192$ times.
Hence the order bound here is $212312256$. The exact coefficient
of degree zero is
$$
 -\frac{1197574033255342453252937698094540561386841182598277763}
        {42812430376859320320000}.
$$
The [receipt](recurrence.json) gives all coefficients through degree
six in the same normalization. They are a prefix of the series,
with no claim to suffice as seeds for the order bound.

For efficiency use the two sides of the dummy separately on the
monomials of $P U^j$. A subset of the five lengths is a forest, so
its $b$ is zero. The integral on lengths below one thus gives simply
$\prod 1/\alpha_i$. For the subset $S$ of lengths above one put
$r(S)$ equal to the maximum exponent sum in $U$ on those lengths.
The corresponding denominator in the subset recursion is
$(q+j)r(S)-\alpha(S)$ by complementation and homogeneity. Use the
recursion with this denominator and base one for the empty set,
then sum the two factors multiplied together over the 32 choices of
$S$. This is the split at the dummy in the ordered integral.
The largest polynomial processed, $P U^6$, has 142,919 terms.

## A minimal order-two physical slice

Now keep the same fixed exterior and take
$T_1=T_2=T_7=T_{10}=1$, with $t=T_0$ unscaled. Write
$P=\sum_{i=0}^5 p_i t^i$, $U=A+Bt$ with $A=561945$, $B=117218$.
The six exact coefficients $p_i$ are in the receipt. The two
intervals $0<t<1$ and $1<t$ give
$$
 F(s)=\sum_i p_i\big[I_{i+1}(cs)+I_{q-i-1}(ds)\big],
 \qquad c=\frac{B}{A+B},\quad d=\frac{A}{A+B},
$$
where inversion on the second interval gives
$$
 I_\lambda(z)=\int_0^1 v^{\lambda-1}(1-z+zv)^{-q}dv
 =\frac1\lambda\sum_{n\ge0}\frac{(q)_n z^n}{(\lambda+1)_n}.
$$
Integration of the derivative of $v^\lambda(1-z+zv)^{1-q}$ gives
$$
 \lambda(1-z) I_\lambda(z)+z(\lambda+1-q) I_{\lambda+1}(z)=1.
$$
All needed shifts from $1$ and $1/2$ are nonsingular as rational
identities. Direct integration and $w^2=v/(1-z+zv)$ give
$$
 I_1(z)=\frac{(1-z)^{1-q}-1}{(q-1)z},
 \qquad I_{1/2}(z)=\frac{2}{(1-z)^7}\sum_{j=0}^6
                 \binom6j\frac{(-z)^j}{2j+1}.
$$
Thus $F$ belongs to the space over $\mathbb Q(s)$ spanned by
$1,(1-cs)^{-1/2}$, closed under differentiation. Its rational
part is nonzero by the pole at $1/d$ from the second interval.
Indeed the integrals there diverge from the same side by the
negative coefficients. The first interval is regular there. Its
radical part is nonzero by the unique power $(1-cs)^{1-q}$ with
nonzero leading coefficient from $p_0 I_1(cs)$ at $1/c$.
A loop about the latter point fixes the rational part and negates
the radical part, hence does not act by a constant scalar. A
nonzero solution of a homogeneous first-order scalar equation over
$\mathbb Q(s)$ would acquire only a scalar factor by uniqueness
at a regular base point. The minimal homogeneous differential order
is therefore two.

For direct computation let $a,b$ be the ratios of successive
Taylor coefficients at $n$ in the two interval sums, respectively.
They are rational functions of $n$ since all $\lambda$ in each
family differ by integers. With $a_2=a(n)a(n+1)$ and
$b_2=b(n)b(n+1)$ a recurrence on consecutive triples is given by
the row
$$
                  (a b_2-b a_2,\quad a_2-b_2,\quad b-a).
$$
It kills both $(1,a,a_2)$ and $(1,b,b_2)$. Clearing denominators
and common factors gives degree twelve. The leading polynomial
has no nonnegative integer root. The receipt gives the three rows
of coefficients in ascending powers of $n$, both seeds and an
independent value at $s=1$ by the beta integral
$$
 \sqrt A\, (A+B)^{-q} F(1)
 =\sum_i\frac{p_i i!\,A^{i-6}}{B^{i+1}(q-1-i)_{i+1}}.
$$
The replay verifies 65 series terms and uses the
[same folded stream and optional lift cache](signed5.md#uniform-bound-and-certified-integration).

~~~sh
python3 -B recurrence.py /tmp/fold.jsonl --cache /tmp | cmp - recurrence.json
~~~
