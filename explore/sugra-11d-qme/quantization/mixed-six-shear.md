# Six exterior letters in frame degree zero

At every order $k\ge17$, the global absolute image in [scalar exterior count six](mixed-six-bound.md) vanishes in frame degree zero. This includes all polynomial jets. It does not require a choice of lower interactions.

## The six ideal arguments

Use the [two translations](mixed-unary.md#removing-both-translations-on-ordinary-cochains) in the ordinary group $H^8(C)$ of the [support sequence](mixed-six-bound.md#removing-two-translations), now with $c=1$, $T=2k-3$. Write $L_Y$ for the number of commuting slots and $m$ for the total second index of the exterior slots. Then
$$
                 L_Y\ge2,\qquad m=L_Y+k-1\ge18 .
$$
The remaining six exterior slots have at most $8-b$ units of first index on the positive ideal $I^+$, where $b$ counts the $B$ arguments of that ideal. By the [triple frame calculation](mixed-triple.md#two-fewer-arguments) all ideal degrees below six vanish. For six ideal arguments the total first index including the commuting slots is $8-b$. At $m\ge24$ the [two-position result](mixed-six-split.md) suffices. At $m=22,23$ use that result on $I$ for $m+b\ge24$. To start the [induction deleting the index-zero fields](mixed-unary.md#the-remaining-four-slots), the other cases $(22,0),(22,1),(23,0)$ on $I^+$ have the following two adjacent ranks at frequency degree $8-b$.
$$
            22219=9484+12735,\qquad
            94207=34646+59561,\qquad
            29542=11967+17575 .
$$
For sharpness at the lower indices use the [same exterior boundary](mixed-fourth-count.md#detecting-the-remaining-classes) on $I^+$ directly. The [computed ranks](mixed-six-shear.log) are modulo $251$. For $18\le m\le21$ the only nonzero modular dimensions at $8-b$ are listed below. Each already occurs at the indicated frequency degree $s$.

| $m$ | $b=0$, $(s,\dim)$ | $b=1$, $(s,\dim)$ | $b=2$, $(s,\dim)$ |
|---:|---:|---:|---:|
| 18 | $(6,2)$ | $(3,4)$ | $(0,1)$ |
| 19 | $(6,2)$ | $(3,3)$ | $(0,1)$ |
| 20 | $(3,1)$ | $(3,2)$ | |
| 21 | $(3,2)$ | $(0,1)$ | |

For $(21,0)$ the dimensions at degrees zero and two are both one. By [translation injectivity](mixed-fourth-count.md#translation-and-the-top-frequency-degree) these equalities give surjectivity of the corresponding translation maps over the rationals. Indeed at frequency degree $d$ and ideal degree $q$ the eigenvalue of $e_1$ is $m+q-b/2-d$. The injectivity test holds in degrees six and seven through $8-b$ and $9-b$ respectively, in both characteristics. Hence degree six of the cone of the required power of $e_0$ vanishes modulo $251$ and then over the rationals. The zero entries require just rank comparison and translation injectivity.

In degree six filter by the spans of all translates of classes starting in degrees at most $s$, in increasing $s$. The line fields $e_j=z^j\partial_z$, $j\ge2$, lower degree by $j-1$. Commuting them through $e_0$ shows that the filtration is preserved. On each quotient use a basis of generators at degree $s$ modulo earlier translates. The fields $e_j$ for $j\ge2$ kill the generators there. Their translates are independent through degree $8-b$ by injectivity. Thus one can test a single generator of $e_1$ weight
$$
                         \lambda=m+6-b/2-s .
$$
The table gives upper bounds on $s$. At $(21,0)$ only zero and three are needed.

## Positive shears and line fields

Take the largest $b$ with a nonzero ideal class. On the remaining $n=L_Y-1=m-k$ labelled commuting slots use the [frequencies](mixed-unary.md#removing-both-translations-on-ordinary-cochains) $p_i,u_i$. The sum of the $u$ degrees is $T-1+(1+b)-L_Y=2k-4+b-n$. After projection to a nonzero generator quotient, write $F$ for the polynomial coefficient, with values in its translation string. The part multiplying the $r$th translate has total $p$ degree $8-b-s-r$. The next equation on each $B_0(z^j)$ is
$$
       \sum_{\substack{1\le i\le n\\\mathrm{remaining\ slots}}}
                     u_i\,\partial_{p_i}^j F=0,\qquad j\ge1 .
$$
The [other term in this action](mixed-unary.md#the-two-positive-shears) lowers $b$. An incoming correction with an outside slot contributes only an ideal boundary to this equation.

Over the fraction field of the $u_i$ the first $n$ differential symbols form a regular sequence. Indeed if the nonzero coordinates of a common zero take $l$ distinct values, the first $l$ equations give a Vandermonde matrix times the diagonal of those values on the $l$ sums of the corresponding $u_i$. Each such sum is nonzero. Thus the only common zero is the origin. The quotient of the polynomial ring by these $n$ homogeneous symbols of degrees $1,\ldots,n$ has Hilbert series
$$
       \prod_{j=1}^n(1+x+\cdots+x^{j-1}).
$$
Duality by differentiation at zero bounds the total $p$ degree by $\binom n2$. This bound descends to polynomial coefficients.

On the $r$th translate the coefficients of $e_2$ and $2e_3$ going down one and two places follow from $[e_j,e_0]=-j e_{j-1}$. They are
$$
               -r(2\lambda-r+1),\qquad r(r-1)(6\lambda-2r+4).
$$
On $p_i^v u_i^t$ the respective coefficients lowering $v$ by one and two are
$$
                  -v(v+t+2),\qquad -v(v-1)(2v+5+3t).
$$
These are the duals of $g\partial_z+(1+(t+1)/2)g'$ on the slot of second index $t+1$. In the $e_2$ equation the highest $p$ degree receives only the action on the string. It is injective at $r>0$. Hence a nonzero solution must have
$$
                         8-b-s\le\binom{m-k}2 .
$$
For $17\le k<m$ the table leaves only $k=17$, $m=21$, $b=0$, $s=3$.

## The remaining comparison

Here $n=4$, $2\lambda=48$, the $u$ degree is $26$ and the $p$ degree is $5-r$. We still have symmetry in the four remaining slots. Use monomials with sorted exponent pairs $(v,t)$, averaged over permutations. A common slot operator summed over all four slots commutes with averaging, so one acts on the representative and sorts each output, retaining multiplicities. This gives the [joint matrix](mixed-six-shear.cpp) of $e_2$, $2e_3$ and the positive shears. Its $41543$ rows have rank $20887$ on all $20887$ columns modulo $251$. Thus the rational kernel is zero. Descending first through the filtration of translates and then in $b$ eliminates every six-slot class. All other ideal degrees were zero, proving the assertion by the two translations and the support sequence.

Run `python3 -IB mixed-six-shear.py | cmp - mixed-six-shear.log` with a C++20 compiler.
