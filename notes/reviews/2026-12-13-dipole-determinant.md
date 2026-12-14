# Inverting the simultaneous dipole formula

Keep the letters $a,b,l,r,W,p,u,v$ of
[the two dipoles](../../explore/circuit-general/bulk3-angular/simultaneous.md#two-dipoles).
For any fixed graph and all nonnegative exponents the **individual**
joint moment is given by
$$
\begin{aligned}
 K[W a^m b^k]
 &= \sum_{h=0}^{\min(m,k)}
 (-1)^h \binom{m}{h}\binom{k}{h}
 \frac{h!}{(p+h-1)_h}\\
 &\qquad{}\times
 \frac{(u+h)_{m-h}(v+h)_{k-h}}
 {(p+2h)_{m-h}(p+2h)_{k-h}}
 K[W(lr)^h].
\end{aligned}
$$
Thus the required inputs are just mixed cross currents weighted by
a fixed determinant power. The formula takes no quotient by a graph
integral. In particular it applies to signed measures of zero mass.

To prove it substitute this expression into equation (2) of the
linked note. Replacing $W$ by $W(lr)^h$ adds $2h$ to $p$ and $h$
to both $u$ and $v$. For fixed total shift $t$ the shifted ratio of
rising factorials is therefore common to all the subterms. After
factoring out $\binom mt\binom kt t!$, the remaining sum is
$$
 \sum_{h=0}^{t}
 \frac{(-1)^{t-h}\binom th}
 {(p)_h(p+h+t-1)_{t-h}} .
$$
It is one at $t=0$. For $t>0$ the reciprocal denominator equals
$(p+h)_{t-1}/(p)_{2t-1}$. The sum is its $t$th forward difference
in $h$ at zero, hence zero since the numerator has degree $t-1$.
The original equation is triangular with leading coefficient one,
so this solution is unique.

For graph zero the two cross currents are products of individual
shares. Integrating those shares with the stated beta and Dirichlet
parameters gives
$$
 \frac{K[l^i r^j]}{K[1]}=
 \frac{(5)_i}{(7)_i}
 \prod_{t=1}^3\frac{(t)_i}{(t+3)_i}
 \prod_{t=2}^5\frac{(t)_j}{(t+2)_j}
 \frac{(4)_i(1)_j}{(8)_{i+j}} .
$$
Using these inputs with determinant power zero now gives each of
the four-current moments with a single sum. Any positive determinant
power can first be expanded by $\det M=ab-lr$.

## Independent checks

The [verification](2026-12-13-dipole-determinant.py) compares the
single sum to the direct integral over the nine share blocks on
graph zero. All 1,820 monomials of total degree at most twelve agree.
The comparison includes a further 343 tests with the seven weights
in the [original calculation](../../explore/circuit-general/bulk3-angular/simultaneous.json)
and its four individual examples. The [new receipt](2026-12-13-dipole-determinant.json)
also evaluates three larger moments, ending with $K[a^{100}b^{100}]/K[1]$.

For each of the 22 graphs the reverse-order tree and cycle equations
in the [original chart test](verify_20261213_bulk3_angular.py) give
the 16 edge currents and the signed volume at the two resistance
lists, before and after simultaneous rescaling. To compare signs,
let $s_0<\cdots<s_{10}$ be the indices of the forward greedy tree
and let $B_T$ be its grounded incidence matrix. Its chord orientation
relative to the positive cycle basis is
$$
 (-1)^{\sum_j(s_j-j)}\det B_T .
$$
In fact permuting the tree rows to the front gives the displayed
parity, and a fundamental cycle basis has identity on the chords.
Equivalently in the determinant of stacked incidence and cycle rows
the remaining factor is the positive determinant of their cycle Gram
matrix. The source basis change contributes $(-1)^5$. Transposing
the order of the five chords and three directions has even parity.
After these corrections all 88 signed densities agree. Multiplying
the transformed dipoles by the two by two determinant checks both
cofactor rules on every edge without a Laplacian solve.

From the review directory run

~~~sh
python3 -B 2026-12-13-dipole-determinant.py | cmp - 2026-12-13-dipole-determinant.json
~~~
