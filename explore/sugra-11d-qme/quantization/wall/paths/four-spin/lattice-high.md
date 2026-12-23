# The current counts above degree three

At determinant nine use $H^1(\mathcal H^{18-h})$ with the physical permutation sign and $h$ vector arguments. Take the [first-jet quotient](lattice-three.md#the-second-rotation) and filter by spatial degree so that nonlinear fields act trivially on each graded term. Let $s,r$ count all current slots $D,C_4$, put $n=s+r$ and let $q=18-h-2s-4r$ be the degree of the remaining exterior words.

## Odd numbers of fields

The second quaternionic rotation forces at least three odd open words. Thus $q\ge9$ and $n\le(9-h)/2$. In particular there is no coefficient for odd $h\ge11$.

Let $\mu$ be the passive polynomial type and let $j\le h$ be the number of nonlinear fields, allowing the remaining degrees on the linear algebra. In the momentum convention put $e=45-|\mu|$, the total Lie weight. The upper slots of these $j$ fields add at most $j$ boxes to the rectangle $(9^5)$. Interlacing before the $n$ horizontal current strips gives
$$
     \mu_1+\cdots+\mu_n\le 9n+j,\qquad
     \mu_{n+1}+\cdots+\mu_5\le q+s+3r=18-h-n .
$$
Indeed the second bound is the total size before the strips, while the first uses the inclusion of $\mu$ in the final covariant diagram. Consequently
$$
                    e\ge27+h-j-8n .
$$
At $h=5,7,9$ this gives respectively $e\ge11,19,27$, including the terms with linear fields. At $h=5$ the [passive calculation through degree four](passive.md) excludes every $j<5$ in this range. For $j=5$ the [degree-five list](fifth.md) has only $e=5,6,7$, excluding that term as well. This proves vanishing in degree five.

## Four fields

Consider a relative closed four-cochain at $h=4$. By [passive detection](passive.md#consequence-for-nonlinear-coefficients) the required test is a restriction on $K_4$, modulo the alternating action on $K_3$, with outgoing equation on $K_5$. This is a necessary test. Any further outgoing differential can only reduce its answer.

Filter by the number of closed currents. Count first just the positive-derivative ones, with counts $s_+,r_+$ and $n_+=s_++r_+$. Put $q'=14-2s_+-4r_+$ so constant currents remain in the lattice calculation. At $j=3,4,5$ quadratic slots the first $5-n_+$ rows must each reach nine before adding the current momentum strips. Thus
$$
           9(5-n_+)\le14-n_++2j
$$
when $n_+<5$. Even at $j=5$ this forces $n_+\ge3$. Consequently $q'\le8$, so the [first-jet lattice ranks](lattice.md#dual-sections-and-the-exact-rank-test) show no additional kernel in passing to the associated current count. In particular at the first nonzero count the outgoing equation holds on the separated tensor of an open multiplicity and the full jets of the old currents.

Return to the counts $s,r,n$ of **all** old currents. The same strip bound gives $n\ge3$ at $j=4$. To analyze the physical sign when all words have even length, let $p$ be the number of open paths. The first rotation on the corresponding line cohomology has spin $8-p$. As in the [zero-open-degree calculation](lattice-pair.md#the-permutation-sign-at-zero-open-degree), harmonic polynomials in $x,y,z$ invariant under even sign flips have all exponents of the same parity. In even degree alternation in $x^2,y^2,z^2$ requires degree at least six. In odd degree the factor $xyz$ already gives the sign, so the remaining polynomial is symmetric in the squares. In degree five this is divisible by $x^2+y^2+z^2$, giving zero harmonic class. Thus products of even words at $p=3,4$ are excluded, as is $p=0$ by the cited spin-eight calculation.

At $n=3$ there are $14-3+8=19$ boxes before the horizontal strips, so at most one can lie below the first two rows. Every four-form potential loses at least one box there. Each open word of length $a$ loses at least $a-2$. The number of odd words is even. Thus at most one four-form occurs and all open words are doubletons, with $p=4$ or $3$, both excluded. The remaining separated possibilities are
$$
\begin{array}{c|c|c|l}
 s&r&q&\text{open lengths}\\\hline
 6&0&2&2\\
 5&0&4&4\text{ or }2,2\\
 4&0&6&2,4\text{ or }3,3\\
 4&1&2&2\\
 3&1&4&4\text{ or }2,2\\
 2&2&2&2
\end{array}
$$
These are upper bounds on the support of the relative fourfold restriction before its outgoing equation.
The additional term from degree three on the linear algebra vanishes. It has relative degree one, so only $K_1,K_2$ are needed for restriction and closure by generation. The preceding strip bound even at $j=2$ now forces $n_+\ge4$, hence $q'\le6$ and the same lattice comparison applies. With $n\ge4$ and $q>0$ we must have $s>0$ and $r\le2$. The [rank-four stabilizer calculation](stabilizer.md#the-finite-test) applies directly. Indeed the four-form Taylor bound without a passive strip is $d\le(9-r)r+1+r\le17$. Thus the stabilizer weight is $45-14-d\in[14,31]$, in the recorded range. The separated one-cochain is a boundary and the finite current filtration yields vanishing.
