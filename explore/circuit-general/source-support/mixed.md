# Exactly when shortest mixed-edge words cancel

On the [plane family](diamonds.md) with $m$ blocks the first
nonzero length is $m$. Here we compute the **entire** tensor at
this length using only the occurrences of the four edge types.
Even with all readings in the second direction the shortest
tensor can have zero entries. The first such cancellation occurs
at $m=13$, or 26 loops. Infinitely many loop orders exhibit it.

## Entry formula

Write $r_0$ for the number of readings on $U\to W$. In block $i$
let $a_i$ count $U\to V_i$, let $b_i$ count both edges incident
to $Z_i$ together, and let $c_i$ count $V_i\to W$. Put
$$
 r_i=a_i+b_i+c_i,\qquad
 L_i=\begin{cases} a_i-c_i& b_i=0,\\ -r_i-4 & b_i>0 .\end{cases}
$$
Here $r_0+\sum_{i=1}^m r_i=m$. Define integer coefficients $p_j$
by the polynomial
$$
 \sum_{j=0}^m p_j z^j=\prod_{i=1}^m(1+r_i+L_i z).
$$
For unit second readings in all slots the moment is
$$
 \boxed{\displaystyle
 \left(-\frac13\right)^m \frac{(r_0+1)!\,m!}{(3m+1)!}
 \prod_{i=1}^m\frac{r_i!\,b_i!\,(a_i+1)!}{(a_i+b_i+2)!}
 \ \sum_{j=0}^m p_j\frac{\binom{3m+1}{j}}{\binom m j}.}
 \tag{1}
$$
Use a factor $1/2$ inside the product even on an empty block.
Arbitrary directions multiply (1) by the product of their second
entries. Thus $m+1$ integers suffice for the sign test once the
occupancies are given.

### Derivation

In the [signed density](diamonds.md#signed-product-measure) each
$t_i$ occurs to odd degree one. Among products of $m$ affine
readings only the coefficient of $t_1\cdots t_m$ can survive.
Its integral in the $t_i$ alone supplies $(2/3)^m$.
Write $S=\sum s_jt_j$. Suppress a block index in this table.
The constant terms of all readings can now be dropped.

| Occurrence | Global term | Local term |
|---|---|---|
| Direct | $u_0 S$ | $0$ |
| Short | $(1-p)uS$ | $(1-p)(1-s)t$ |
| Either edge at $Z$ | $puS$ | $-(ps+1-p)t$ |
| End | $uS$ | $-st$ |

Take the global term everywhere except in a subset of $j$ blocks
where one slot per block contributes its local term. No block
can contribute twice locally. The remaining $S^{m-j}$ gives
$(m-j)!$ times one $s_i$ per unselected block. The unselected
weight from $s,p$ in any block, including $(1-p)$ in the density, is
$$
 \frac12\int_0^1 p^b(1-p)^{a+1}dp
   =\frac{b!\,(a+1)!}{2(a+b+2)!}.
$$
Relative to this weight, and setting aside the lost power of $u$,
the selected block contributes $a-c$ if $b=0$. Otherwise it gives
$$
 a-c-b-2b\,\frac{\int_0^1 p^{b-1}(1-p)^{a+2}dp}
                    {\int_0^1 p^b(1-p)^{a+1}dp}
      =-r-4 .
$$
The simplex integral contributes $(r_0+1)!/(3m+1-j)!$ times
$r_i!$ on each selected block and $(r_i+1)!$ on each unselected
one. Combining factors proves (1).

## An infinite family

Choose a positive integer $a$ and put $m=6a(a+1)+1$. On two
blocks use only the short and end edges, with counts respectively
$(a,2a)$ and $(a,2a+1)$. Put the remaining $6a^2$ slots on the
direct edge or use equally many short and end readings on each
further occupied block, with any excess on the direct edge.
These further blocks have $L_i=0$. Up to a positive factor the
polynomial in (1) is
$$
 (3a+1-az)(3a+2-(a+1)z)
 =\frac{3m+1}{2}-mz+\frac{m-1}{6}z^2.
$$
The sum in (1) is
$(3m+1)/2-(3m+1)+(3m+1)/2=0$.
This is an integrated cancellation. The coefficient of
$t_1\cdots t_m$ before the simplex integral is nonzero, for example
by its unequal powers of $u_1,u_2$ after integrating $s,p$ with
only the two active blocks and the direct edge occupied. More
explicitly the term with neither local choice has highest total
degree in the independent $u_i$ after dividing out $u_0^{r_0}$
and the simplex density.

## Exhaustion through sixteen blocks

Call the blocks with $L_i\ne0$ active. The following are **all**
zeros through $m=16$, counting words with labelled slots and
labelled edges. In each row the pairs are $(r_i,L_i)$ on active
blocks, in arbitrary block order. Remaining blocks have $L_i=0$.

| $m$ | Active pairs | Vanishing words |
|---:|---|---:|
| 13 | $(3,-1),(4,-2)$ | 17,982,537,693,120 |
| 16 | $(1,-1),(6,-2),(9,1)$ | 508,540,032,000 |

For $r>0$ the choices of the $r$ labels **within** a block use
$4^r-2^r$ words with $L=-r-4$ and $\binom r j$ words with
$L=2j-r$ for each $0\le j\le r$. Enumerate nondecreasing active
pairs whose total occupancy is at most $m$. Multiply by the
number of ways of choosing their distinct blocks and disjoint
sets of slots, dividing by the factorial of each repeated type
multiplicity. With $k$ unused blocks and $s$ free slots the number
of completions is
$$
 T(0,s)=1,\qquad
 T(k,s)=\sum_{j=0}^{\lfloor s/2\rfloor}
          \binom{s}{2j}\binom{2j}j T(k-1,s-2j).
$$
Indeed a neutral block has no readings at $Z$ and as many short
as end readings. No choices remain once all blocks are assigned.
As a normalization check the counts sum to $(4m+1)^m$ at each $m$.

The [replay](mixed.py) performs 5,350 exact comparisons with
direct expansion in individual slots and checks the infinite
family identity at its first hundred indices. See the full
[census](mixed.json).

~~~sh
python3 -B mixed.py | cmp - mixed.json
~~~
