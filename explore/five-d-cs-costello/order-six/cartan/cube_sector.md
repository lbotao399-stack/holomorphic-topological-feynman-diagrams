# A finite interval over all eleven projective lengths of the cube

Use the [two signed integer polynomials](cube_sign.md) in the
same normalization. This calculation bounds the magnitude from
both sides by integrating over the **entire** positive projective
domain. The upper bound uses a radial entropy inequality and a
finite sum of products of rational numbers. It applies to each
individual monomial in either polynomial. With $J_{97},J_{106}$
as there, the result is
$$
 \boxed{\displaystyle
 \frac{68654}{10^{12}}< -\frac{J_{97}+J_{106}}{\pi}<\frac{241}{40}.}
$$
Both bounds include the signed graph constants. The common external
factor $1/(6\pi^3)$ is still omitted. The interval has substantial
width and does not settle the full sixth-order coefficient.

## Sector gaps

Write $q=15/2$. Restore all twelve exponents by homogeneity
including the three marked lengths, the distinguished square root
and the conversion of ordinary differentials to logarithmic ones.
Thus for the exponent $k_i$ of an integer polynomial term put
$$
 \alpha_i=k_i+1+\mathbf1_{i\in M}+\tfrac12\mathbf1_{i=d},
 \qquad a_i=2\alpha_i,\qquad \sum a_i=75.
$$
In logarithmic lengths $x_i=\log T_i$ one may fix any one $x_i=0$.
Changing the fixed label has absolute determinant one. An unsigned
term after removing its coefficient and $\pi$ is the integral of
$$
 f(x)=\frac{\exp(\sum_i\alpha_i x_i)}{U(e^x)^q},
 \qquad U(e^x)=\sum_C \exp\Big(\sum_{i\in C}x_i\Big),
$$
over eleven unrestricted coordinates. Here $C$ runs through the
cotrees, the complements of spanning trees.

For each edge subset $S$ set
$$
 r(S)=\max_C|S\cap C|
     = |S|+1-\#\text{components of the graph with }S\text{ deleted},
 \quad \Delta(S)=15r(S)-\sum_{i\in S}a_i .
$$
Indeed a tree must use enough edges in $S$ to connect those
components. Sorting the $x_i$ in decreasing order, one can achieve
all these maxima at once on the initial segments $S_j$ of length
$j$, by building a spanning tree from the opposite end, accepting
an edge whenever it connects different components. With successive
gaps $y_j=x_{(j)}-x_{(j+1)}$, this gives
$$
 D(x)=q\max_C\sum_{i\in C}x_i-\sum_i\alpha_i x_i
     =\tfrac12\sum_{j=1}^{11}\Delta(S_j)y_j.
$$
The integer replay checks $\Delta(S)>0$ for every nonempty proper
subset of every supported monomial. Thus $D$ is coercive on the
section. The gaps have unit absolute Jacobian. Keeping the greatest
cotree alone gives the Hepp bound
$$
 F=\int f(x)\,dx<\int e^{-D(x)}\,dx
    =\sum_{\text{orders}}\prod_{j=1}^{11}\frac{2}{\Delta(S_j)}=A.
                                                               \tag{1}
$$

## Entropy gain

The following improvement needs only the histogram of the $a_i$.
$$
 \boxed{\displaystyle F< A e^{-L}\sum_{k=0}^{11}\frac{L^k}{k!},
 \qquad L=\sum_i\alpha_i\log(15/a_i).}                         \tag{2}
$$

Indeed $-\log f$ dominates $D$, so it attains a minimum on the
section. The probability on cotrees with weights proportional to
$\exp(\sum_{i\in C}x_i)$ at that minimum has inclusion probabilities
$b_i=\alpha_i/q=a_i/15$ by differentiation. The omitted marginal
follows by summing. Let $Z$ have as columns the signed edge
coordinates of a fundamental cycle basis, so $Z$ has five rows.
Its maximal minors are zero off cotrees and $\pm1$ on cotrees.
To see this, specify the flow on the five selected edges. The
remaining edges uniquely carry the balancing flow exactly when
they form a tree, in which case successively removing leaves
preserves integrality.

For $G=Z\operatorname{diag}(e^x)Z^t$, expansion by minors gives
$\det G=U(e^x)$. Put $v_i=e^{x_i/2}G^{-1/2}Z_i$ with $Z_i$ the
corresponding column. By logarithmic differentiation
$\|v_i\|^2=b_i$. The probability of $C$ equals
$\det(v_i\cdot v_j)_{i,j\in C}$ and hence is at most
$\prod_{i\in C}b_i$ by the Gram inequality. Its negative logarithm
therefore has expectation at least $\sum_i b_i\log(1/b_i)$.
Multiplying that expectation by $q$ gives the minimum of
$-\log f$, proving $f\le e^{-L}$ throughout the domain.

Finally $\{D\le z\}$ has volume $A z^{11}/11!$ for $z\ge0$,
either by the gap coordinates or homogeneity and (1). Integrating
$\min(e^{-D},e^{-L})$ against this volume proves (2), with strict
inequality on $D>L$.

## Exact summation

The [subset calculation](cube_sector.cpp) splits each order after
the sixth largest entry. For the first six labels $S$ in any
order the left gaps use the five proper nonempty initial segments.
The right gaps use the six nonempty final segments of the remaining
labels. For these use
$$
       \Delta(E\setminus B)=\sum_{i\in B}a_i-15(5-r(E\setminus B)),
$$
where $E$ is the entire edge set. In particular a right gap uses
only the exponents in $B$. For a subset with denominator $b$
the sum over orders is computed by summing the entries with one
label deleted and multiplying by $2/b$. The empty value is one.
Omit the last multiplier on the left at size six.

Use integer units $2^{-44}$ with upward rounding at each division.
A nonpositive denominator, or any child already invalid, sets a
zero sentinel. Both selected half tables must have positive entries
for every monomial and every cut. This checks all proper subset
denominators, including the size-six subsets. Tabulate all powers
$k_i=0,\ldots,4$ independently on each side. Stream the 924 cuts
of size six and pair entries by the original exponent codes of
the supported monomials. Their products bound (1) in units
$2^{-88}$. Each recurrence at size $m$ is bounded by
$2^{44}2^m m!$ by induction since the denominator is a positive
integer. The left and right final entries are below $2^{59}$ and
$2^{60}$ respectively.

For (2) the [rational calculation](cube_sector.py) uses the
798 possible histograms, allowing surplus cases. The exponential
is exactly the positive square root of $\prod_i (a_i/15)^{a_i}$,
rounded upward at 100 binary places. For each logarithm use
$$
 \log(15/a)=2\sum_{j=0}^{99}\frac{t^{2j+1}}{2j+1}+\epsilon,
 \quad t=\frac{15-a}{15+a},\qquad
 0<\epsilon\le\frac{2(13/17)^{201}}{201(1-(13/17)^2)}<2^{-64}.
$$
Round the sum for $L$ upward in units $2^{-64}$, adding 1000
such units to cover all logarithm tails. Evaluate the positive
polynomial in (2) at this upper bound. Round the product with
the exponential upward in units $2^{-48}$, capped at one.
Multiply each positive integer coefficient by this bound and
round upward to units $2^{-17}$. Since the original coefficients
are below $2^{34}$, each tilted integer is below $2^{51}$. Fewer
than $2^{21}$ terms per cut contribute, so the per-cut sum is
below $2^{191}$ and fits in three unsigned 64-bit words. All
remaining sums and denominators use unrestricted integers.

The [receipt](cube_sector.json) records the rational upper bounds
for the magnitudes divided by $\pi$, before and after (2), as
well as the hash of the 924 pairs of cut subtotals. The naive
bound for the sum exceeds 28000, while the improved one is
strictly below $241/40$.

## An independent lower bound on each monomial

Apply [the convexity estimate](cube_sign.md#a-quantitative-bound-over-the-whole-domain)
separately to each monomial, optimizing the choice of fixed edge
$s$ among all twelve possibilities for each one. Set
$$
 B_i=45045\,\mathrm B(a_i/2,(15-a_i)/2),\qquad
 Y_s=\sum_C\prod_{i\in C\setminus\{s\}}a_i
                 \prod_{i\notin C,\ i\ne s}(15-a_i).
$$
All $B_i$ are positive integers by the elementary beta integral
with one integer argument. For $T_s=1$ divide $U(T)$ by
$\prod_{i\ne s}(1+T_i)$. The resulting quantity has mean
$Y_s/15^{11}$ under the independent normalized densities
$T_i^{\alpha_i-1}(1+T_i)^{-q}$ on the other eleven coordinates.
Thus
$$
 F>\frac{\prod B_i}{45045^{11} B_s}
            \left(\frac{15^{11}}{Y_s}\right)^q .
$$
Choose a minimizer of the integer $B_s^2 Y_s^{15}$.
The [second calculation](cube_mean.cpp) multiplies by the absolute
integer coefficient of the monomial, omits the common denominator
$45045^{11}$, and rounds downward to 48 decimal places before
summing. This requires just integer division followed by integer
square root after squaring the expression. Finally divide by
$45045^{11}$ and the common polynomial denominator $1596672000$.

For an independent contraction of all the $Y_s$, take as $Z$
five square face cycles of the cube. The replay checks the set
of maximal minors is $\{-1,0,1\}$. The presence of a unit minor
proves the rows form an integral cycle basis. For $l=360360$ put
$$
  w_i=l a_i/(15-a_i),\quad M=\sum_i w_i Z_i Z_i^t,
  \qquad
  Y_s=\frac{\prod_{i\ne s}(15-a_i)}{l^5}
       \big(\det M+(l-w_s)Z_s^t\operatorname{adj}(M)Z_s\big).
$$
Indeed the determinant in parentheses replaces just $w_s$ by $l$.
Expansion by minors gives the required sum. The weighted sum of
the twelve quadratic forms with weights $w_i$ must equal
$5\det M$ and is checked for every monomial.

Each matrix entry has absolute value below $10^7$, since
$w_i\le 13l/2$ and the rows have only four edges. Each two by
two minor has magnitude at most $2\cdot10^{14}$ and each four by
four minor at most $24\cdot10^{28}$. The determinant and the
one-column replacements have absolute value at most
$120\cdot10^{35}$ each. The intermediate quadratic form uses
at most four signed entries of the adjugate, so its product by
$l-w_s$ is below $24\cdot10^{35}$. These bounds fit signed
128-bit arithmetic. Divide by $l^5$ modulo $2^{61}-1$, checking
the inverse explicitly. This recovers the unique integer because
$0<Y_s<15^{11}<2^{61}-1$. A 128-bit product is reduced by
folding the high bits at bit 61 twice and subtracting the modulus
if necessary. The comparisons and squared lower bound use arbitrary
precision integers. Fixing the section at the original edge 1,
this independent calculation also reproduces **both** earlier
rational masses and means exactly.

In the receipt the section counts use the same ordering as in the
integer streams, interchanging edges 1 and 11. The first index is
used in a tie.

## Replay

Reconstruct the [two streams](cube_sign.md#replay) with cache
directory `/tmp/cube`. Then from this directory use Python with NetworkX
and SymPy, and a C++17 compiler with OpenMP, 128-bit integers
and the GNU multiple precision C++ library.

~~~sh
OMP_NUM_THREADS=2 python3 -B cube_sector.py /tmp/cube | cmp - cube_sector.json
~~~
