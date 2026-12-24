# Plane degree nine at every positive weight

Let $L$ be the Lie algebra of formal Hamiltonians on the symplectic plane modulo constants. Use polynomial degree minus two as weight. For $w>0$,
$$
 \boxed{\dim H^9(L,\mathfrak{sl}_2)_w=\dim H^9(L)_w=
       \begin{cases}1&w=14,22,\\0&\text{otherwise}.\end{cases}}
$$
The two nonzero groups are the [known relative classes](../../../further-twist/coherence/translations/area.md#other-weights-used-in-the-calculation). Odd weights have no relative cochains by the central element of $SL_2$. Taking the linear fields first gives the absolute assertion since the only other possible row uses degree six and an incoming differential could only come from degree five. Both vanish by [collinearity](../../planar-six.md).

## Position systems

Put $w=2T$. The finite calculation below covers $T\le15$. At $T\ge16$ use the [Cartan injection and moment filtration](../plane-witt.md) with $m$ transverse inputs of second-coordinate degree at least two, $b$ blocks and $s$ tails. Write $q_0$ for positive Witt degree after translation and $D-k$ for coefficient polynomial degree at Witt weight $k$. The formulas are
$$
 q_0=8-m-b-s,\quad \deg_u=T+s,\quad
 D=T+1-b+2m-\binom m2-ms+d .
$$
Use the [alternating blocks](../plane-witt-blocks.md) at $m\le4$, with $d$ their total internal position degree. At $m\ge5$ use ordered positions, so $d$ counts canceled pairs and in particular $d\ge0$. Only $2\le m\le7$ and $1\le b<m$ occur. The first two rows of the following list and the row for $2+1$ will use the uniform argument for $T\ge34$ and [finite tests](finite.py) below that threshold. Every row with $m\ge4$ uses the uniform argument starting at $T=16$.

| $m$ | Block sizes | $s$ | $q_0$ | $D$ |
|---:|---|---|---|---|
|2|2|0 to 5|$5-s$|$T+3-2s$|
|3|3|0 to 4|$4-s$|$T+3-3s+d$|
|3|2+1|0 to 3|$3-s$|$T+2-3s$|
|4|4|0 to 3|$3-s$|$T+2-4s+d$|
|4|3+1 or 2+2|0 to 2|$2-s$|$T+1-4s+d$|
|4|2+1+1|0 or 1|$1-s$|$T-4s$|
|5|$b=1,2,3$|0 to $3-b$|$3-b-s$|$\ge T+1-b-5s$|
|6|$b=1,2$|0 to $2-b$|$2-b-s$|$\ge T-2-b-6s$|
|7|$b=1$|0|0|$\ge T-7$|

Retain the [degree-eight notation](../plane-eight.md#reduction-to-positive-witt-degree). At position $i$ let $a_i$ be its coefficient of $f'$, and $c_{ij}$ the subtracted divided difference coefficient. Each ordinary block of size $n$, internal degree $d_i$ and total $u$ degree $v$ has $a_i=2n-\binom n2+v+d_i$. Two blocks of sizes $n,n'$ have $c_{ij}=nn'$. A tail has $a_i=0$, coefficient $n$ with each block and zero with another tail. For ordered blocks cancel the specified pairs. Choose position zero among the blocks. Put $A_i=1-a_i$ and $B_i=\sum_{j\ne i}c_{ij}$ for the other positions, including the center in the sum. In addition to the separate actions
$$
 y_i^h\longmapsto (h+(j+1)A_i+B_i)y_i^{h+j}
$$
of the Witt field $e_j$, each noncentral pair $i,l$ contributes multiplication by $c_{il}\sum_{v=1}^{j-1}y_i^v y_l^{j-v}$.

At $b=1,s=0$ only the [Goncharova weights](../plane-seven.md#position-systems-at-large-weights) $D=q_0(3q_0\pm1)/2$ are possible. At $m=2$ we require $T$ even by pair exchange, so $T+3\ge37$ is odd and misses $35,40$. The remaining rows have $D$ strictly larger than the last possible weight at that degree. With $b=1$, $q_0=0$ and $s>0$, only $D=\binom{s}{2}$ could survive by the [alternating tail calculation](../plane-seven.md#alternating-tails). In each row $D$ exceeds this number.

## One variable

For a single noncentral variable use $A=A_1$, $N=D+B_1$ and
$$
 g=2A+N-1,\quad h=3A+N-2,\quad
 U=4A^2+4AN-4A+N^2-5N,\quad
 V=U+Ag-2N,\quad W=U-9N+24 .
$$
At successive weights $0$, $1,2$, $5,7$ the first two [boundary matrices](../plane-eight.md#one-variable) are $(g,h)$ and $(-h,g)^{\mathsf T}(U/2,-(g-1)V/6)$. The first has rank one since $h-g=A-1$ and $N>0$. At $A=1$ or $-1$ the second has rank one in our degree-one and higher tests since $U=N(N-1)$ or $(N-1)(N-8)$ respectively and $N>8$. For two ordered blocks without tails take $a_0\ge a_1$, so $g=a_0-a_1\ge0$ and $A\le-1$. Indeed the largest possible block at $b=2$ here has size five and each nonroot consumes at least one unit of $u$ degree. Thus $V-U<0$. At $g=1$ we have $U=6A-6\ne0$, and otherwise the two factors cannot both vanish.

The [rational calculation](rational.py) gives the additional entries, with arrows denoting Witt weights,
$$
 330(12\to7)=gUW,\qquad 990(12\to5)=g(g-1)VW,\qquad
 51480(15\to7)\big|_{g=0}=210UA(A^2-1).
$$
For $A=1$ and $N>8$, or $A=-1$ and $N>16$, the first is nonzero. For two pairs take the lesser $u$ degree $j$ on the second pair. Then $A=-2-j\le-4$, $B_1=4$, and $g=T-2j$ is even and nonnegative. Now $W=24A+g^2-12g+11$ is odd. At $g>0$ one of the first two entries is nonzero. At $g=0$ the third is nonzero since $U=6A-4$. This proves rank one from degree three wherever needed.

The entry $22\to15$ times $428400$ is monic in $N$, with roots $-1,0,1,4,6,11,14$ at $A=1$ and $1,2,3,6,8,16,27$ at $A=-1$. At $A=1$, the entry $35\to26$ times $2167704000$ is the first of these monic polynomials times $(N-21)(N-25)$. The latter entry uses only the part of the bracket transfer ending at or above weight $26$, since each coefficient action decreases the weight. These entries give the further incoming ranks in degrees three and four. All the specified source weights are available in the corresponding tests. The sole degree-four one-variable case has $m=2,s=1$ and odd $T\ge35$, so $D=T+1\ge36$. In each positive degree one nonzero outgoing and one nonzero incoming entry exhaust the two middle slots.

## Polynomial minors with more variables

Write $x$ for the first noncentral variable. Use the subcomplex with its exponent at least $D-K$ and filter the quotient by that exponent. At fixed exponent $l<D-K$ the quotient has the remaining variables with unchanged coefficients $A_i,B_i,c_{ij}$ at parameter $D-l>K$. If $x$ is a tail, retain alternation in all the remaining tails. Vanishing there suffices, since the fully alternating part is a direct summand. Likewise one can retain ordered blocks in testing a summand with block exchange.

The [minor sizes](rational.log) at fixed coefficients are as follows. The table specifies $(m,b,s)$, with the $3+1$ block used for $m=4,b=2$. In the last row take the full ordered space. For $b=1$ distinguish any tail, otherwise take $x$ at a singleton.
$$
\begin{array}{ccc|r|rr|rrr}
m&b&s&q_0&K&D_0&\dim&\text{out}&\text{in}\\ \hline
2&1&2&3&29&29&33&21&12\\
2&1&3&2&23&23&162&109&53\\
2&1&4&1&17&17&225&147&78\\
3&1&2&2&17&17&24&15&9\\
3&1&3&1&12&12&66&42&24\\
3&2&1&2&17&20&24&15&9\\
3&2&2&1&12&14&66&42&24\\
4&1&2&1&8&8&15&9&6\\
4&2&1&1&8&9&15&9&6\\
4&3&0&1&10&10&19&11&8\\
3&2&3&0&7&8&11&0&11\\
4&2&2&0&4&4&6&0&6\\
4&3&1&0&7&7&36&0&36
\end{array}
$$
The retained quotient at positive $q_0$ is one variable as above or one of the [ordered modules](../plane-eight.md#two-and-three-ordered-variables) with two or three positive-slope tails. At $q_0=0$ use the alternating tail result for the quotient, except in the last row where the two-variable argument below applies.

Here is the check for all $D\ge D_0$. A basis label of the subcomplex consists of bracket weight $k$ and the vector $\beta$ of remaining exponents, with $u=k+|\beta|\le K$. The exponent of $x$ is $D-u$. An entry from $u$ to $v$ is zero if $v>u$ and has degree at most $u-v$ in $D$ otherwise. Each occurrence of $D$ comes with a positive increase of the first exponent. After clearing column denominators choose minors at $D=70$ modulo $1009$. The degree bound is the sum of $u$ over their columns minus the sum of $v$ over their rows.

To evaluate each selected minor, first eliminate any pivot with $u=v$. It is a nonzero constant. The elimination multiplies columns by nonzero integers and adds polynomial multiples of pivot columns, dividing out only integer content. Thus the remaining determinant differs from the original one by a nonzero constant and keeps its degree bound. The largest remaining determinant has size six. At consecutive integers from $D_0$ through $D_0$ plus the bound, compute the determinants exactly. The first value is nonzero and all initial forward differences have its weak sign. Newton interpolation in $\binom{D-D_0}{i}$ proves the claimed ranks.

## Two-variable coinvariants

This covers the ordered $m=5$ cases at $q_0=0$ with two noncentral variables, as well as the quotient of the last table row and the outgoing rank for two pairs with one tail below. Write $(A,B),(C,E)$ for the coefficients of $x,y$, $F$ for their cross coefficient, and
$$
 X=D-1+2A+B,\qquad Y=2C+E.
$$
Take $x$ at an ordinary block, so $A\ne1$. Let $H_i$ be a functional on $x^{D-i}y^i$ annihilating the images of $e_1,e_2$, either on the full degree or restricted to $i\le K$. Put $K=D$ for the full degree. For $K\ge7$,
$$
 \begin{aligned}
 (X-i)H_i+(Y+i)H_{i+1}&=0 &&(0\le i<K),\\
 (X+A-1-i)H_i+F H_{i+1}+(Y+C+i)H_{i+2}&=0 &&(0\le i<K-1).
 \end{aligned}
$$
Elimination without division gives $P(i)H_i=0$ for $0\le i\le K-2$, where
$$
 P(i)=(X+A-1-i)(Y+i)(Y+i+1)-F(X-i)(Y+i+1)
             +(Y+C+i)(X-i)(X-i-1).
$$
The quadratic coefficient is $A+C+F-X-Y-1=-a_0\ne0$. For the quotient with a singleton and a tail, the same coefficient is $-D-7$. Among $i=0,\ldots,5$ at least one of the pairs $(0,1),(2,3),(4,5)$ therefore has both entries zero. Two consecutive zeros propagate forward, since $Y+i+1$ and $Y+C+i$ cannot both vanish. If $C=1$, the second variable is a tail with $Y>0$. At the last nonzero entry the recurrences would require $X-i=X+A-1-i=0$, contradicting $A\ne1$. Thus every entry vanishes.

## Two pairs with tails

Keep the lesser pair degree $j$ on $x$ and the central pair at zero. For $s=1,2$ we have $D=T+1-4s$, $A=-2-j\le-4$, $B=4+2s$. Put $g=D-1+2A+B=T-2s-2j\ge-3s$, since $2j\le T+s$. The remaining alternating tails have slope one, shift four and cross coefficient two with $x$. Use $K=10$ at one tail and $K=6$ at two. The quotient is exact in the required degree by the one-variable or alternating tail calculation.

For one tail the middle dimension is $19$ and the outgoing rank is $11$ by the recurrence. In the incoming matrix cancel all constant pivots at $u=v$ as above. There are six and the remaining matrix is $13\times4$. In zero-based rows $(1,5)$ and $(3,5)$ take the six two-column minors for each pair. The two lists differ up to nonzero scalar factors by their respective common factors
$$
 Ag+24A+3g^2+8g-24,\qquad 6A+g^2+3g-6 .
$$
Their resultant in $A$ is up to sign $g(g+3)(g+6)$. With $g\ge-3$ either possible root would require $A=1$. After division and monic normalization the lists coincide. If these six polynomials vanish together, $g$ must annul the gcd of the five resultants of the first with each other polynomial in $A$. Taking the integral roots $g\ge-3$ and then the common integral roots in $A$ gives only $A\in\{-1,0,1\}$. Thus two further pivots exist.

At two tails the degree-zero space has dimension $12$. There are eleven constant pivots in the incoming matrix. The same resultant and gcd test on the remaining four entries, with $g\ge-6$, gives only $A\in\{-2,1\}$. Hence the last dimension is reached. The [replay](rational.py) computes these polynomials by the transferred action before factorization.

## Finite weights

The [small relative ranks](finite.log) through weight sixteen, the [translation calculation](../../../further-twist/coherence/translations/area.md#other-weights-used-in-the-calculation) through weight twenty-four and the [integrated calculation](../../planar-chains.md) at weights $26,28,30$ leave only the two stated classes.

For $16\le T\le33$ only $m=2,3$ still require a check. The [finite replay](finite.py) uses the [marked maps and rational cone comparison](../plane-witt-64-68/) with the same weights and the ordinary degree now set to nine. In every test starting with $s$ tails it checks vanishing of the preceding marked group at all tail counts at least $s+1$. At $m=2$ all terms are detected except that weight $34$ requires the [full marked calculation](weight34.md) instead of the leading map.

At $m=3$ the only residual bounds are one dimension at each weight $32,34,38$, always on a pair and a singleton. The first transverse differential has rank at least one into each of them by the following degree-eight one-position sources at $m=2$.
$$
\begin{array}{c|rrr|c}
 w&s&q_0&D&(N_0,N_1,N_2,N_3,N_4)\\ \hline
32&2&2&15&(8,14,9,2,0)\\
34&1&3&18&(1,2,2,2,0)\\
38&1&3&20&(1,2,2,2,0)
\end{array}
$$
Here $N_i$ are the dimensions after bracket contraction. Every degree other than $q_0$ is exact, so the Euler characteristic puts one rational class at $q_0$. In these transverse layers degree seven vanishes and degree nine is zero up to the indicated tail counts. Each class therefore lifts independently. The marked test in degree eight detects its image. The composite of the incoming and outgoing transverse differentials is zero, so these last three bounds are exhausted. This finishes the proof.

Run the following checks here with Python, SymPy and a C++20 compiler.
```sh
python3 -IB rational.py | cmp - rational.log
python3 -IB finite.py | cmp - finite.log
python3 -IB weight34.py | cmp - weight34.log
```
