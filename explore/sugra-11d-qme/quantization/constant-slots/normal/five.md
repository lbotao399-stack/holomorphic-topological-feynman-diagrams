# Five inputs in the strict normal algebra

Use the [normal point complex](point.md). For $h+r\le5$ the complete list
of highest weights with $10\le\lambda_1\le13$ in
$H^h(\mathfrak n,(\mathfrak s^*)^{\otimes r})$ is
$$
\begin{array}{c|r|l}
(h,r)&\text{total weight}&\lambda\\\hline
(4,0)&6&(10,-2,-2)\\
(4,1)&5,6,7&(10,-2,-3),\ (11,-2,-3),\ (12,-2,-3)\\
(5,0)&7&(10,0,-3)\\
(5,0)&8&(10,0,-2),\ (10,2,-4),\ (11,0,-3),\ (12,0,-4)
\end{array}
$$
Each occurs once. The labels are ordered and have all Taylor orders,
including zero. The bound on the first part refers to the highest weight.
A torus weight in the same interval can also come from a larger first part.

## Finite reduction

Write $e=|\lambda|$ for total weight. Filter by the weight $s$ before
the last label. A contributing preceding type $\nu$ must satisfy
$$
 s=|\nu|,\qquad m=e+1-s,\qquad
 \lambda\in\nu\otimes L_m^*,\qquad
 \nu_1\le\lambda_1+1,\qquad m\le\lambda_1+1-\nu_3 .
$$
These are the [Pieri bounds](point.md#a-calculation-keeping-the-final-argument-separate).
For each target fix $S$ at least the largest such $s$ obtained from
the preceding upper list. The subcomplex $s>S$ has zero middle cohomology
on the preserving page. Hence the quotient $s\le S$ receives an injection
from the full middle cohomology. Keep all three cochain degrees through
the same $S$. One may increase $S$ to $e+1$ to test the full complex.

For the strict groups start with the scalar and $L_2^*$ in degrees zero
and one. Apply [Euler marking](../../odd/quartic/coadjoint.md#a-marked-vector)
to degrees $2,3,4$ with $m\ge2$, using $S=2,4,6$ and preceding first
part bounds $17,16,15$, respectively. Test every survivor directly
without marking. For the unrestricted labels use the following
successive cutoffs, again retesting survivors in the full complex.
Each step retains first parts through $18-h-r$.
$$
\begin{array}{c|c|r}
h&S\text{ at }r=1,\ldots,4-h&
 \text{types retained at }h+r=4\\\hline
0&1,0,0,0&11\\
1&2,1,1&10\\
2&4,4&21\\
3&6&22\\
4&\text{strict}&21
\end{array}
$$
The [calculation](five.py) verifies these five preceding lists before
using them. It retains all products with the last label in the indicated
first-part interval. For each product start one above its largest
preceding $s$, capped at the allowed maximum. Raise $S$ if a class
remains. The [ranks](five.log) are summed over separately checked types.
$$
\begin{array}{c|r|r|r|r|r}
(h,r)&\text{types}&\text{middle}&\text{incoming}&\text{outgoing}
 &\text{remainder}\\\hline
(0,5)&52&83948&0&83948&0\\
(1,4)&104&185856&29412&156444&0\\
(2,3)&168&335720&81232&254488&0\\
(3,2)&240&492852&132680&360172&0\\
(4,1)&280&577977&156265&421709&3
\end{array}
$$
For $(4,1)$ and $e\ge9$ the preceding strict weights have $s\le6$.
The calculation takes $S\le e-1$, so $m\ge2$ on the whole quotient.
The unrestricted and strictly marked quotients therefore coincide.
Their vanishing in this range also gives the strict degree-five vanishing
by Euler marking, since pairing the marked cochain with the Euler
derivation multiplies its class by $e$. For $e\le8$ the direct strict
degree-five test gives $263-137-121=5$ across 21 types.

## Ranks and witnesses

The [rank worker](five.cpp) uses the [bracket on exponential waves](point.md#exact-ranks-of-the-two-maps).
The moving argument contributes $m_i+m_j$ linear factors. Reading their
coefficients in reverse order allows extraction at $\min(m_i,m_j)$.
Equal strict orders are alternated. For two repeated pairs of strict
orders the character calculation multiplies one exterior square by
the remaining character, sorting with the Weyl sign after the shift
$(2,1,0)$. The label factors use Pieri without alternation.

The sampled matrices lift to characteristic zero. A nonzero minor modulo
either prime $1009,1013$ gives a rank lower bound. The worker accumulates
at most $21\cdot720$ reduced bracket terms per entry and reduces after
every 1024 elimination steps, with $1024\cdot1012^2+1012<2^{31}$.
In a vanishing row the two lower bounds add to the character dimension.
For each survivor the transcript gives three consecutive dimensions
$q,d,e'$ and four consecutive rank lower bounds $b,x,y,z$ in the order
$b,q,x,d,y,e',z$. They satisfy
$$
 b+x=q,\qquad y+z=e',\qquad d-x-y=1.
$$
The first two equalities force the two middle ranks, by the vanishing
of consecutive composites.

The [rational check](five-witness.py) also constructs a highest cocycle
and a dual cycle with [nonzero pairing](five-witness.log) in each case.
A tuple records three exponents followed by a zero-based component.
In one-based mathematical notation keep $x^\alpha\partial_i$ when
$\alpha_i=0$. Otherwise for $i=1,2$ use the divergence-free field
$$
 x^\alpha\partial_i-
 \frac{\alpha_i}{\alpha_3+1}x^{\alpha-e_i+e_3}\partial_3 ,
$$
where $e_i$ adds one to exponent $i$. The script takes ordinary monomial
brackets, tests both simple raising operators and checks both cycle
equations over the rationals. As an extra witness outside the interval,
the alternating coefficient on
$$
 x_1^2\partial_2,\quad x_1^2\partial_3,\quad
 x_1^3\partial_2,\quad x_1^3\partial_3,\quad x_1^4\partial_3
$$
pairs to one in strict degree five at $(14,-2,-3)$. This last test
makes no further assertion about first parts above thirteen.

## Replay

Run the following beside [normal.py](normal.py) using Python 3.11 or
later and a C++20 compiler.

```sh
python3 -IBu five.py
python3 -IBu five-witness.py
python3 -IBu five-witness.py --terms
```

The rank calculation accepts `--part lower`, `--part strict`,
`--part exact` or `--part` followed by $h=0,\ldots,4$ for the terminal
labelled rows. A terminal row can be split by `--first` from 10 to 13.
The assembled transcript uses both primes across the split checks.
The lower lists, low strict test and nine adjacent-rank tests agree
at both primes. Use `--prime 1013` to change the default prime 1009.
