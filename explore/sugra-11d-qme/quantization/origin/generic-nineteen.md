# Order nineteen on nonresonant invertible pencils

For the [absolute supported obstruction](README.md) at order $k$, set $T=2k-3$. The restriction of every global class of degree $T+12$ and weight $5T$ to the [nonresonant open](generic.md) is zero at $k=19$. The entire component with one nonlinear normal vector ghost also vanishes at $k=20,21$.

## The first occupied indices

Fix a frame component and a number $h>0$ of nonlinear normal vector ghosts. Take a first nonzero index $R$ and length $m$ in the [commuting restriction](toric.md). The occupied list consists of $m$ positive indices of sum $R$, including repetitions. In this list choose a nonzero exterior placement $I$ with minimum sum of indices. It omits the largest occupied index. Indeed if the largest index occurred in $I$, replace that odd letter by its even counterpart. Any other contribution to the same monomial of $\delta\Gamma$ would have to come from a placement replacing the largest index by a strictly smaller one. The [contraction equation](cyclic-leading.md#an-equation-on-the-first-toric-coefficient) rules this out.

For the resulting component let $v$ be the order of vanishing on a repeated-root line after clearing determinant poles. From [commuting powers](cyclic-leading.md#multiplicity-from-commuting-powers), permutation and the [double-root equations](generic-seventeen.md),
$$
 v\ge \max\left(2,R+m-2\sum_{i\in I}(i+1)\right),\qquad
 v\equiv R-m\pmod 2 .
$$
The value equation excludes order zero. For odd parity we must also exclude order one. At $h=1,m\ge3$ the smaller exterior index gives $v\ge2m-3$. Otherwise we test the two lengths at all
$$
 h+1\le m,\qquad m+\binom{h+1}2\le R\le20,\qquad
 R-m\ \text{odd},\qquad 41-2R-2h+m\ge9.
$$
Outside the last inequality even order one exceeds the available degree after the six cubic factors. The [rational elimination](generic-nineteen.py) gives full column rank in 73 systems, 3656 columns in total, at most 336 in one system.

At the cubic spectrum the value equation holds in every case. For three lists of parameters use the [first derivative test](generic-seventeen.md#a-first-jet-at-the-cubic-spectrum) as well. The first block retains every charged column of total length $m+1$ including the parameter, and the length-$m+1$ toric columns. The second block adds the first derivative of the length-$m$ toric term. In exterior degree $h+1$ of the kernel of the Euler contraction $H$, the two successive ranks are
$$
\begin{array}{ccc|rr|rr}
 h&R&m&\text{first columns}&\text{added columns}&
             \text{first rank}&\text{joint rank}\\\hline
 1&4&3&43&1&25&26\\
 1&5&3&96&2&65&67\\
 1&5&4&142&1&87&88 .
\end{array}
$$
Thus each of these cases has at least two zeros on each of the six cubic lines. The calculation uses $\delta H\Gamma=2R\Gamma$ to detect the original coefficient.

Let $q$ be the determinant pole order of the selected area coefficient, allowing negative values, and put $s=m-h-q$. The [puncture test](vertical.md#the-vertical-puncture) gives $s\ge0$. Interchanging the horizontal directions with determinant one gives sign $(-1)^{R+T-2R-s}$ by [the axis action](scalar-axis.md#keep-the-horizontal-difference-field). Each $D_{ij}$ has sign $(-1)^j$ for both parities. Hence $s\equiv T-R\bmod 2$. After dividing by the known factors the [degree test](generic-fourteen.md#a-uniform-degree-test) requires a nonnegative degree other than one,
$$
 T-2R-2h+m-3s-3v-6
 -6\mathbf1_{h=1,\ R>2m-1}
 -6\mathbf1_{(h,R,m)\in\{(1,4,3),(1,5,3),(1,5,4)\}}.
$$

## The vertical projection at index four

There is an additional test at $(h,R,s)=(1,4,3)$. Work with the [vertical fields](vertical.md#the-axis-and-two-horizontal-variables) $D_{ij}$ after the two horizontal residues. The coefficient of $C_{00}$ is held fixed and invertible. Write $a=Y_{00}$ for the even translation coefficient, $X$ for the odd vector and $Y$ for the even vector in the vertical algebra. The remaining supported complex is Laurent polynomials in $a$ modulo ordinary polynomials, with
$$
 dX=-[X,X]/2,\qquad dY=-[X,Y].
$$
A source monomial contains two exterior slots, a symmetric word of length $l$ excluding $a$, and the factor $a^{3-l}$ with $l\ge4$. The sums of the $i$ and $j$ labels over the slots are $9,4$. For a split with inputs $(i,j),(k,l')$ the bracket coefficient is $(j+1)k-(l'+1)i$ at $(i+k-1,j+l')$. On the symmetric word use every multiplicity including the signed exponent of $a$.

In the final shift $t\mapsto t+z$ take the odd translation and insert $D_{j+1,j}$ at every other nonlinear slot. If $\lambda$ is the vertical eigenvalue then $a=\lambda z$. The coefficient at $(i,j)$ is multiplied by $\binom{j+1}{i}z^{j+1-i}$, also on the odd slot. After removing the translation the total power of $z$ is
$$
              4+(l+1)-9+(3-l)=-1 .
$$
At fixed toric profile the remaining power of $\lambda$ is three minus the number of positive even indices. Thus the residue is a row on the source, with that common power stripped.

The [supported differential](axis-four.py) has 10578 rows and 7416 columns. For each residue row the [digit solver](axis-digits.cpp) produces a candidate linear combination of the differential rows modulo $251^{24}$. After rational reconstruction the replay multiplies by the common denominator and checks the integer equality in **every** column. For odd index one and even index three the denominator is $593161093324800000000$ and 3596 differential rows occur. The [seven equalities](generic-nineteen.log) cover
$$
 (1;1,1,1),\ (1;1,2),\ (1;3),\ (2;1,1),\
 (2;2),\ (3;1),\ (4;\varnothing).
$$
Every projected residue therefore annihilates every supported cocycle. A nonzero leading determinant coefficient would give one of these residues times a unit, by the [two horizontal shifts](vertical.md#the-axis-and-two-horizontal-variables). This excludes the component.

## Remaining ranks and descent

Discard the vanishing [ordinary vertical rows](vertical.md#ordinary-ranks-and-the-pole-bound), [translation kernels](generic-fourteen.md#ranks) and [order-eighteen ranks](generic-eighteen.md#vertical-ranks). The additional [translation ranks](generic-nineteen.cpp), in the same chain convention at prime 251, give
$$
\begin{array}{ccc|rrr}
h&R&s&\dim K_{h+2}&\text{incoming}&\text{outgoing}\\\hline
3&11&0&2014&196&1818\\
1&8&1&281&9&272\\
1&9&0&5&0&5\\
1&10&1&481&11&470\\
1&7&2&2498&208&2290\\
1&6&3&7095&1031&6064
\end{array}
$$
In each row the two lower bounds exhaust the rational dimension. The [enumeration](generic-nineteen.log) now leaves no $h\ge2$ at $T=35$. In exterior count one it leaves only $R=3$ at $T=35,37,39$. At $T=41$ it also leaves $R=4,s=5$.

At $h=1,R=3$ the [plane factor](eight-pencil.md#the-normal-projection-at-arbitrary-weight) has degree eleven minus the ambient frame degree and weight $2(T-3)$. For positive frame degree the plane degree is at most eight. The [low degrees](../planar-six.md), [degree seven](plane-seven.md) and [degree eight](plane-eight.md) vanish at these weights, including the absolute linear contribution. At frame zero the degree-eleven calculation by the independent reviewer uses the following bounds on the kernel and image of the first differential increasing the number of transverse inputs. Entries give the dimensions at two, three and four transverse inputs respectively. All other counts vanish.
$$
\begin{array}{c|c|c|c|c}
 k&5T+50&2(T-3)&\text{kernel at most}&\text{image at least}\\\hline
 19&225&64&(0,3,16)&(0,3,16)\\
 20&235&68&(0,3,6)&(0,3,6)\\
 21&245&72&(0,3,5)&(0,3,5)\\
 22&255&76&(0,3,0)&(0,3,0)
\end{array}
$$
The [first two weights](plane-witt-64-68/) and [last two weights](plane-witt-72-76/) therefore remove index three. The [scalar calculation](scalar-multiplicity.md#scalar-vanishing-through-order-twenty) completes order nineteen on this open.

On the normalized ordered affine cover the [supported comparison](generic.md#forgetting-the-plane-support-in-positive-index) uses the full Taylor cutoffs shown above. The diagonal, plane and frame complexes at zero plane constant have torsion-free cohomology over the spectral ring since their differentials in this trivialization are independent of the spectrum. Vanishing over its fraction field therefore suffices on this cover. Trace descends the result. No conclusion about the entire resonant locus follows.

Run `bash generic-nineteen.sh | cmp - generic-nineteen.log` here, together with the two linked degree-eleven replays.
