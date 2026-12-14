# All multiplicities on the four-vertex paths with a separate pair

In the [Hermite expansion](hermite.md) of $\mathbb E C_6$ write
$H_P$ for the signed contribution of the 180 ways to place a path
on four labels and a disjoint pair on the remaining two. On the
path $1,2,3,4$ and pair $5,6$ the multiplicities are necessarily
$$
                 2a+1,\quad 2j,\quad 2b+1,\quad 2d+1
$$
in that edge order, with $a,b,d\ge0$, $j\ge1$. This completes the
list of possible supports of size four together with the
[three-leaf stars](star_bounds.md). Indeed the component sizes must
be even and the four-label component is a tree.

## A signed one-dimensional integral

Use the [offset identity](offsets.md) with $D^0=e_2$, and include
the overall Hermite sign by the
[determinant convention for six labels](matching.md#counting-matching-roots).
For generic fixed positions, hold fixed the four thresholds
$p=p_{12}, q=p_{43},p_{56},p_{65}$. Either the whole disk is active
or only the path labels are active, with the pair inserted in one
face. Treat the latter by the active disk alone, multiplied by the
inserted count. For this pair there is [at most one positive
solution](hermite.md#all-integrated-coefficients-at-two-positions)
across all its triangulations.

Write $P_{ik}=t_{ik}/m_i$ on the active disk,
$m_i=\sum_k t_{ik}$. Use the gauge $m_2=1$ instead of the threshold
equation at label 2. As [at a star](star_bounds.md), an active
root in the gauge can be rescaled to the required offset exactly when
$p_{21}<P_{21},\ p_{23}<P_{23}$. Both scalar rows, when evaluated
on the radial vector at their solutions, have positive signs. All
other rows vanish on that vector so the gauge preserves the orientation.

Omit also the threshold row at 3. The remaining linear equations
have a one-dimensional affine solution space if any regular
root contributes. Positivity cuts out a single interval on that
line. Orient its parameter so that the determinant sign including
the insertion sign is the sign of the derivative of the tight
$P_{3k}$ along it. This orientation works for either tight choice
because the other rows are fixed and the differential of
$t_{3k}-p_{3k}m_3$ there equals $m_3\,dP_{3k}$. Constant ratios
give no regular roots from that choice.

Integrate the four center thresholds with densities
$\nu s^{\nu-1}ds$ for half-multiplicity $\nu$. The contribution
before the coefficient and leaf measures becomes
$$
 \int P_{21}^{a+1/2} P_{23}^j\ d\big(P_{34}^{b+1/2}P_{32}^j\big).
$$
Indeed for each tight choice the change of variables uses the
signed differential, while the other threshold contributes the
probability of a lower interval. Ties have measure zero.

Set
$$
 A=\frac{(1-p)P_{21}}{1-p P_{21}},\quad
 B=\frac{P_{23}}{1-p P_{21}},\qquad
 C=\frac{(1-q)P_{34}}{1-q P_{34}},\quad
 D=\frac{P_{32}}{1-q P_{34}} .
$$
With $d\alpha(p)=dp/(\pi\sqrt{p(1-p)})$, summing the two pendant
multiplicities including their measures gives the path factor
$$
 d\alpha(p)d\alpha(q)\,
 \frac{\binom{2j}j}{4^j}\int\sqrt A\,B^j\ d\big(\sqrt C\,D^j\big).
                                                               \tag{1}
$$
For instance
$$
 \sum_{a\ge0}\frac{(2a-1)!!(2a+2j-1)!!}{(2a+1)!}
 (a+1/2)p^{a-1/2}P_{21}^{a+1/2}P_{23}^j
 =\frac{(2j-1)!!\sqrt A B^j}{2\sqrt{p(1-p)}}.
$$
Multiply the two sums by $(2/\pi)^2/(2j)!$. The sign of the
integral is retained in this calculation. At fixed $p,q<1$
the series and the series of derivatives in the square roots of
the shares converge uniformly. Each share is fractional linear
and monotone with bounded variation. For fixed $j$ the absolute sum
under the two pendant measures is finite too. Indeed in the
resummed primitive $\sqrt C D^j$, differentiating only $P_{34}$
with $P_{32}$ held fixed costs in absolute value at most
$(j+1/2)C^{-1/2}|dC|$, since
$|d\log(1-qP_{34})|\le |dC|/C$. Differentiating only $P_{32}$
costs at most $|d(D^j)|+j C^{-1/2}|dC|$. All individual
series terms of each such partial derivative have the same
sign. The resulting uniform variation bounds and the pair
box below justify the pendant and pair sums. Grouping the full
series by $j$ uses the integrated absolute convergence of the
[Hermite formula](hermite.md).

In the barycentric triangle put $Y=Y_2,V=Y_3$,
$X=(Y_1-pY)/(1-p)$ and $Z=(Y_4-qV)/(1-q)$.
The mean equations give $X,Z$ in the triangle and
$$
             AX+BV\le Y,\qquad CZ+DY\le V
$$
coordinatewise. Let $M_j(Y,X,V)$ be the maximum of $\sqrt A B^j$
under the first constraint with $A,B\ge0$. Use zero if the residual
$X$ is outside the triangle. The signed integral in (1) is at
most
$$
                       M_j(Y,X,V) M_j(V,Z,Y).                 \tag{2}
$$
In fact $C,D$ are affine numerators divided by the same positive
affine denominator $m_3-q t_{34}$. Reparametrize the interval
monotonically to make both affine, using the reciprocal of the
denominator if it varies. Then $\sqrt C D^j$ is log concave.
Its increasing variation is at most its supremum and the
decreasing part can only lower the integral.

For two free rows a [convex boundary estimate](variation.md)
controls the signed integral. A [moment comparison](downset.md)
applies to products of row integrals in any dimension.

## Counting possible positive contributions

Use the alternating forests of the [star calculation](star_bounds.md),
now with pivot 2, either tight neighbor $2,4$ at label 3, and
the four fixed targets at the other labels. Test every incident
active edge as the gauge, discard a separator containing an active
interior but missing the pivot from its strict interior, and take
the union of the surviving disks over the two tight choices. These
are sufficient candidates for upper bounds. If no positive root
is possible for either tight choice then the integral in (1)
is nonpositive since it was a sum with positive coefficients.

Every active nonpivot label has at least four neighbors in the
active disk. A three-neighbor mean would prescribe the tight
threshold in advance. A separating triangle with the two pair
labels strictly inside rules out an all-active contribution by
the same local scale argument as for the stars. Thus in a
surviving candidate, a pair vertex of degree three identifies
an insertion. Conversely, an inserted pair always has a vertex
of degree three. In this case retain just one record per active
disk, since there is at most one inserted solution at fixed
thresholds and positions.

Here is a further restriction that uses the fixed thresholds.
At any active leaf $i$ with target $k$, the point
$$
                    (Y_i-p_{ik}Y_k)/(1-p_{ik})
$$
lies strictly inside the convex hull of all its active-disk
neighbors other than $k$. This follows from the positive mean
with at least three noncollinear remaining neighbors. Ignore
the restrictions from 5 and 6 in the inserted case. If for
any of the four leaves a line through two of the nine points
weakly separates the corresponding two hulls, those two
candidates cannot occur simultaneously. Group the candidates
into classes with every two members incompatible by this test.
The number of classes bounds the number of disks that can
give a positive contribution for the same four fixed thresholds.
All hulls, tests and classes depend only on the orientation signs.

Use also the reversed path, with pivot 3. The change of pivot
holds for the total signed count by the offset identity, and the
bound (2) is symmetric in the two halves. Take the lesser of
the two class counts for each support $m$, calling it $F_m$.
The remaining pair factor is at most
$(2/\pi)\arcsin\sqrt{b_{56}b_{65}}$ by the
[matching box bound](matching.md#averaging-the-target-boxes).
This holds for insertions too, since the inserted mean still
uses points in the same exterior triangle. Write $J$ for the
second moment of the pair bound. Define
$$
 S=\int d\alpha(p)d\alpha(q)\sum_{j\ge1}
       \frac{\binom{2j}j}{4^j} M_j(Y,X,V) M_j(V,Z,Y).
$$
The pair is independent of $S$. Cauchy–Schwarz gives
$$
             H_P\le\sqrt{180\,\mathbb E\sum_m F_m^2\ J\,\mathbb E S^2}.
                                                               \tag{3}
$$

## The two linked maxima

Use Cauchy–Schwarz in the two measures
$(1-p)d\alpha(p),(1-q)d\alpha(q)$, each of mass $1/2$.
Change the two independent uniform leaves to $X,Z$. The
Jacobian is $(1-p)^2(1-q)^2$ and the available triangles
are full since $Y_1,Y_4$ are convex combinations. The same
two measures remain after using the Jacobian. Apply the triangle
inequality in the square-integrable functions of the four
independent uniform points $Y,V,X,Z$. This gives
$$
 \mathbb E S^2\le\frac1{16}
 \left(\sum_{j\ge1}\frac{\binom{2j}j}{4^j}\sqrt{I_j}\right)^2,
 \qquad I_j=\mathbb E\big(M_j(Y,X,V)^2 M_j(V,Z,Y)^2\big).
$$

Put $n=2j$. With a trial value $s$ for $B$, the largest $A$
is $A(s)=\min_i(Y_i-sV_i)/X_i$ where here subscripts denote
**barycentric coordinates**. Restrict to $Y>sV$ coordinatewise.
The product $s^n A(s)$ is log concave, zero at both ends.
Its maximum equals the integral of its positive derivative,
$$
 M_j(Y,X,V)^2=\int_{Y>sV} n s^{n-1} A(s)
        \left(1-\frac{sV_i}{n A(s) X_i}\right)_+ds,             \tag{4}
$$
with $i$ the minimizing coordinate and the subscript $+$ denoting
positive part. Use $t$ for the other trial value, and $l$ for its
minimizer. For fixed $s,t$ in $(0,1)$ change
$$
 Y-sV=(1-s)U,\quad V-tY=(1-t)W.
$$
The events $Y>sV,V>tY$ give independent uniform residuals $U,W$,
with inverse Jacobian $((1-s)(1-t)/(1-st))^2$ as in the matching
box calculation. Write
$$
 L=1-\frac{st}{n(1-st)},\qquad
 u=\frac{s(1-t)}{n(1-s)(1-st)},\qquad
 v=\frac{t(1-s)}{n(1-t)(1-st)}.
$$
The two positive parts in the product of (4) are
$(L-u W_i/U_i)_+$ and $(L-v U_l/W_l)_+$.

At fixed $X$ put $T=\min U_i/X_i$. Then
$U=T X+(1-T)E$ where $E$ is on the side opposite the minimizing
coordinate $i$. The area Jacobian gives density
$2(1-T)X_i\,dT$ times the uniform measure on that side. Thus
$\mathbb E T=1/3$ and $A(s)=(1-s)T$. After weighting by $T$
and normalizing, $i$ is uniform, $X$ has conditional density
$3 X_i$ relative to uniform measure, and independently $T$ has
density $6T(1-T)$. The second minimum has the same independent law.

If $i=l$, the product of positive parts is bounded by
$(L-\sqrt{uv})_+^2$ by the arithmetic-geometric mean inequality
when both factors are positive. Otherwise Cauchy–Schwarz bounds
the product expectation by $\sqrt{R(L,u)R(L,v)}$, where
$$
 R(L,u)=\mathbb E(L-u B_0/A_0)_+^2 .
$$
Here $A_0$ is the coordinate $U_i$ and $B_0$ the independent
coordinate $W_i$ conditional on $l\ne i$, under the normalized
weights just found. Their distribution functions for $0<x<1$ are
$$
 \begin{aligned}
 \Pr(A_0\le x)&=x^2(28x-(12x+18)\log x-27),\\
 \Pr(B_0\le x)&=x^2(6x\log x-8x+9).
 \end{aligned}                                                 \tag{5}
$$
Indeed $A_0$ is a product of two independent variables of density
$6r(1-r)$. For $B_0$ use $rH+(1-r)J_0$ with $r$ of that density,
$H$ of density $3(1-h)^2$ and $J_0$ uniform, independently.
Integrating out $J_0$ gives the integral in $r$ of
$6r\big(f(x,r)-f(x-1+r,r)\big)$, where
$f(y,r)=\mathbb E(y-rH)_+=y-r/4+(r/4)(1-y/r)_+^4$ for $y\ge0$
and zero otherwise. Integration split at $x,1-x$ gives (5).

Consequently
$$
 I_j\le \frac1{27}\int_0^1\!\!\int_0^1
 \frac{n^2(st)^{n-1}(1-s)^3(1-t)^3}{(1-st)^2}
 \left((L-\sqrt{uv})_+^2+2\sqrt{R(L,u)R(L,v)}\right) ds\,dt .   \tag{6}
$$
In particular dropping both positive-part factors in (4) gives
the simpler bound by expansion of $(1-st)^{-2}$,
$$
 I_j\le \sum_{k\ge0}\frac{4n^2(k+1)}
 {[(n+k)(n+k+1)(n+k+2)(n+k+3)]^2}.                             \tag{7}
$$

## Exact bounds

The [checker](paths.cpp) uses [the corner orbits](ternary.md#exact-certificate)
and [integer prices](paths.txt) in the same convention as the
matching computation. For packing, encode the four hulls by
nine-bit masks in the order $1,4,5,6$ starting at the least
significant end, using all nine bits for ignored tests. Sort
these codes first by total bit count and then numerically.
Place a code in the first class in which it conflicts with all
previous codes, starting a new class if necessary. On 55,239
orbits the maximum of $\sum_m F_m^2$ is 117,796. With constant
rank price $-99999917$, area statistic $L_{\rm area}$ and
tree statistic $V_{\rm tree}$, the checker verifies
$$
 1000\sum_m F_m^2\le -99999917+L_{\rm area}+V_{\rm tree}.
$$
The two statistic means are $-1724679293303/420$ and
$442822595008/105$. Thus
$\mathbb E\sum_m F_m^2\le4611121589/420000<10979$.

The [rational replay](paths.py) uses (6) for $1\le j\le16$.
Partition $s,t$ at $1-(k/384)^2$ and integrate the two polynomial
weights $ns^{n-1}(1-s)^3$ exactly. In each box bound $L$ by its
value at both lower endpoints, $u$ from below at lower $s$ and
upper $t$, and $v$ from below at upper $s$ and lower $t$ by
monotonicity. The corner box meeting $(1,1)$ has $L\le0$.
Use the upper endpoints for $(1-st)^{-2}$ elsewhere.

For (5) split at multiples of $1/256$. Evaluate negative
logarithms after scaling by powers of two into $[1/2,1]$.
Use the first 32 odd powers of $w=(1-x)/(1+x)$ in
$2\operatorname{arctanh}w$ and a tail below $3/3^{65}$ per
logarithm. The distribution values rounded up to units of
$10^{-20}$ then exceed the true values by at most two units.
Add two units to each bin difference. Round the lower endpoint
of the ratio $B_0/A_0$ down to a multiple of $1/4096$ and use
the cumulative first three moments of these binned masses
(degrees zero to two) to upper bound $R$. For $u=0$ use $L_+^2$
directly. All subsequent rounding in (6) is outward, with square
roots obtained by integer square roots.

For $17\le j\le256$ use (7). The tail $k\ge K$ costs at most
$4n^2/(6(n+K-1)^6)$ by comparison with $(n+k)^{-7}$, here
$K=1024$. For $j>256$ use the same estimate with $K=0$, giving
$\sqrt{I_j}<1/(4j^2)$. The central binomial coefficient divided
by $4^j$ is at most $1/\sqrt{3j+1}$ by induction, hence below
$3/(5\sqrt j)$. This leaves at most $1/(10\cdot16^3)$ for the
series tail. The resulting series is below $1901/10^5$.
With $J<61396825/10^9$, (3) gives
$$
                            H_P<5/3.
$$

Let $R_{\ge5}$ be the signed sum for supports of size at least
five. Combining with the [smaller supports](star_bounds.md#a-sufficient-bound-on-the-remaining-signed-sum)
gives the physical inequality
$$
 46080 k_6^{\rm top}<R_{\ge5}-\frac{3975127111691}{9653364000000}.
$$
Thus $R_{\ge5}\le 2/5$ suffices for strict negativity. These
bounds leave that condition open. The [joint hull estimate](hulls.md)
improves the sufficient threshold to $109/50$. Reproduce the [receipt](paths.json)
with the dependencies of the star calculation.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B paths.py | cmp - paths.json
~~~
