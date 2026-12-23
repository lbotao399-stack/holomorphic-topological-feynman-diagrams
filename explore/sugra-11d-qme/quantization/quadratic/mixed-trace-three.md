# Fourteen triples suffice in the three-factor sector

Use the [supported count-four representative](mixed-trace-pair.md) on the noncubes. All $196089$ supported coordinates involving three higher factors can be reduced to the span of the **402 individual Laurent monomials** in the [replay](mixed-trace-three.log). In particular this sector has no remaining term of deviation degree $-2$ or lower. The higher-factor sectors retain the previous lower bound $-2$ on deviation degree.

The rows of the list use the common two translation residues and the support slice $a=0,b=1$. At rotation pole order $u$, a row with level $N$, orders $r,s$, jet degrees $n_i$, retained indices $h_i$ and last two entries $j,l$ represents
$$
        \frac{Y_{n_1,h_1}Y_{n_2,h_2}Y_{n_3,h_3}}
             {f^r h^s\gamma^u c^j d^l},
        \qquad j+2l+h_1+h_2+h_3=N .
$$
Here $h$ denotes the passive Hessian determinant. For $r=s=1$ the retained jet triples and their numbers are
$$
\begin{array}{c|c|r@{\qquad}c|c|r}
 u &(n_1,n_2,n_3)&\#&u&(n_1,n_2,n_3)&\#\\ \hline
 2&(8,11,12)&31&1&(10,11,13)&124\\
 2&(8,10,13)&3 &1&(9,12,13)&64\\
 2&(7,11,13)&12&1&(8,12,14)&33\\
 2&(6,12,13)&6 &1&(7,13,14)&34\\
 2&(5,12,14)&6 &1&(6,13,15)&24\\
 2&(4,13,14)&8 &1&(5,14,15)&27\\
   &&           &1&(4,14,16)&29
\end{array}
$$
The one further coordinate is
$$
                    \frac{Y_{4,1}Y_{14,0}Y_{15,7}}
                         {f h^2\gamma c^3d^2}.
$$
The levels are $15$ at $u=2$, $17$ at $u=1$ with simple poles and $15$ for this last term. These are spanning coordinates for the quotient. They may satisfy further relations, and the projection of the actual obstruction onto this span is still required.

## Three factors in the same trace

Use the [exact passive transition](mixed-trace-pair.md#the-whole-passive-transformation) at fixed $k=3,u$. The weight condition now has $p-2q=r-s-14$ in the scalar $d^p\Delta^q$. The level is $N=23-2(r+s+u)$. For each of the three factors, take the coefficient of $h^{A_i} f^{B_i}$ in the translated kernel row, increasing its jet degree by $A_i+2B_i$. A term $j$ of the Laurent expansion of the linear pole then gives
$$
 \begin{aligned}
 r'&=r+j-B_1-B_2-B_3,\\
 s'&=s-2j-A_1-A_2-A_3,\\
 N'&=N+2(j+A_1+A_2+A_3+B_1+B_2+B_3).
 \end{aligned}
$$
Use only $r',s'\ge1$. Take all six assignments to the sorted target degrees and divide by the factorial of each target degree multiplicity. These are the symmetric dual coordinates of the product. The resulting column scalings are invertible modulo $251$. The [homogeneous residue argument](mixed-trace-next.md#homogeneous-overlap-rows) applies to the entire row at once.

At $N=3,5$ the diagonal linear rank is full. These levels can therefore be removed first, with their higher-level changes retained. For the remaining map $7\le N\le17$ the passive expansion needs degree at most five, since the increase of $N$ is twice the total displayed order. No higher jet degree exceeds $26$ by the excess bound with the two other degrees at least four.

## Rank and representatives

For this larger matrix use the prime $251$. The [row generator](mixed-trace.py) checks all rational reductions and the [passive recursion](mixed-trace-pair.py) verifies its gauge equations. The three roots are distinct on every selected fibre and the same normalized minors are used for all three. The total dimension, including levels $3,5$, and the resulting lower ranks are
$$
\begin{array}{c|r|r|r|r}
 u & \text{dimension}&\text{full rank at }3,5&
                    \text{total rank at least}&\text{retained}\\ \hline
 2&58175&1104&58109&66\\
 1&137914&1594&137578&336
\end{array}
$$
Thus the total rank is at least $195687$.

The [elimination](mixed-trace-three.hpp) reads each trace row as a homogeneous equation on a dual vector. Process profiles from largest $N$ downwards. At the same $N$ the row has only its own profile. Substitute the previously obtained expressions for the later-level variables. Pivot on the current profile first. A row whose current part has been eliminated is a relation on free columns of later profiles and goes into a second echelon matrix. Solve the current pivots by descending substitution and append its free columns. This proves the induction by ordinary elimination. The second echelon matrix pivots from the last free column so that the listed early profiles are preferred for representatives. Its free entries are actual coordinates of the original dual vector since each local free entry was kept unchanged.

The fixed seed and the cutoff after six consecutive rows without a new pivot only select a subset of rows. Appending the listed coordinate vectors to these rows gives full rank over the prime field, because a dual solution vanishing on every retained coordinate now vanishes identically. Thus the augmented map has full rank over the rationals. This proves the spanning assertion without assuming an exact upper bound on the rank of an unaugmented matrix. Terms of lower rotation pole or higher factor count are dealt with in that order as in the [filtration argument](mixed-trace-pair.md#filtration-on-the-overlap-and-support). For four or more factors the earlier [two-degree elimination](mixed-trace-next.md#coupled-ranks) still applies within those factors.

For the arithmetic, the simultaneous product of three factors and a scalar is at most $250^4<2^{32}$. Products are reduced before summing over assignments. Each dot product has at most $1000$ entries. There are fewer than $25000$ free columns, so an echelon accumulator is bounded by $25000\cdot250^2+1000\cdot250<2^{32}$. The optional ARM dot-product instruction and the ordinary integer loop compute the same sum.

Run with Python FLINT and C++20 from this directory.

```sh
build=$(mktemp -d)
c++ -std=c++20 -O3 -DMIXED_TRACE_THREE mixed-trace.cpp -o "$build/trace"
python3 -IB mixed-trace.py --three > "$build/rows"
python3 -IB mixed-trace-pair.py --three > "$build/passive"
"$build/trace" "$build/passive" < "$build/rows" | cmp - mixed-trace-three.log
```
