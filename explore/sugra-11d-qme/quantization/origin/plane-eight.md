# Degree eight on the symplectic plane

For the formal Hamiltonians on the plane, including translations, with weight equal to polynomial degree minus two,
$$
  \boxed{\ H^8(\mathfrak{ham}_2,\mathfrak{sl}_2)_{2T}=0\qquad(T>0).\ }
$$
Odd weights have no relative cochains by the central element of $SL_2$. The absolute group in degree eight also vanishes. The other row from the linear fields uses relative degree five, zero by the [collinear calculation](../planar-six.md).

For weights $2,4,6$ the relative chain space in degree eight is zero. At $8,10,12,14,16$ its dimensions and the two adjacent boundary ranks from the [direct relative calculation](../../further-twist/coherence/translations/area.md#rank-certificates) are
$$
 4=4+0,\quad 15=10+5,\quad 74=59+15,\quad
 232=145+87,\quad 719=446+273.
$$
The [replay](plane-eight.log) uses prime $251$. The [same calculation](../../further-twist/coherence/translations/area.md#other-weights-used-in-the-calculation) covers $18,20,22,24$ and the [conserving waves](../planar-chains.md) cover $26,28,30,32,34,36$. We now take $T\ge19$.

## Reduction to positive Witt degree

Use the [Cartan injection and position calculation](plane-witt.md) with $m$ inputs of transverse degree at least two, $s$ horizontal tails, $b$ independent block positions and $r=b+s$. The same proof in ordinary degree eight gives
$$
  e=\deg_u=T+s,\qquad q_0=7-m-r,\qquad
  D=\sum_i a_i-\sum_{i<j} c_{ij}-(r-1).
$$
Here $q_0$ is positive Witt chain degree after taking translation, and $D-k$ is polynomial degree at total Witt weight $k$. The sums are over positions and their unordered pairs. Positive $e$ requires $m\ge2$ and $1\le b<m$, so $q_0\ge0$ requires $m\le6$.

For $2\le m\le4$ use the [alternating calculation](plane-witt-blocks.md), whose moment argument holds for every such $e$. A block of size $\nu$ with total $u$ degree $v$ and internal position degree $d_i$ has coefficient $a_i=2\nu+v+d_i-\binom{\nu}{2}$. The pair coefficient between blocks is the product of their sizes. A tail has $a_i=0$, pair coefficient $\nu$ with a block of size $\nu$ and zero with another tail. Thus for total internal degree $d$,
$$
  D=T+1-b+2m-\binom m2-ms+d .
$$
A pair has even positive $v$, a singleton has $v=0$, and both have internal degree zero. In particular $T+s$ is even for a pair with any number of singletons and for two pairs. For $m=5,6$ take the [ordered filtration](plane-witt.md#separating-the-positions). The same expression with $d=0$ is a lower bound because each canceled pair increases $D$ by one. We may pass to the full ordered space when a required symmetry is a direct summand.

Choose the center among the blocks. For each of the other $r-1$ positions put $A_i=1-a_i$ and $B_i=\sum_{j\ne i}c_{ij}$, including the center in this sum. Then (5) of [the position calculation](plane-witt.md#translation-and-the-small-witt-calculation) acts on a monomial by
$$
 \rho_j y^\alpha =
 \sum_i(\alpha_i+(j+1)A_i+B_i)y^{\alpha+j\mathbf e_i}
 +\sum_{i<l} c_{il}\sum_{h=1}^{j-1}
           y^{\alpha+h\mathbf e_i+(j-h)\mathbf e_l}.
$$
Here the sums are over noncentral positions, their pairs and the internal splittings of $j$, and $\mathbf e_i$ increments a single exponent.

Use Goncharova's theorem on the positive Witt algebra in the [degree-seven calculation](plane-seven.md). The bracket contraction has one letter in chain degree $q$ at each distinct weight $q(3q\pm1)/2$. Use the transferred differential there, with [rational operators](plane-witt.py). At $r=1$ only $k=D$ can occur. For $m=2$, $q_0=4$ and $D=T+3$ is odd, excluding $22,26$. For $m=3,4,5,6$ the lower bounds on $D$ are $T+3,T+2,T,T-3$ respectively, all above the last weight of degree $6-m$.

## One variable

At $r=2$ the possible modules are
$$
\begin{array}{c|c|c|c|c|c}
m&q_0&\text{blocks}&s&(A,B)&D\\\hline
2&3&2&1&(1,2)&T+1\\
3&2&3&1&(1,3)&T+d\\
3&2&2+1&0&(-1,2)&T+2\\
4&1&4&1&(1,4)&T-2+d\\
4&1&3+1&0&(-1,3)&T+1+d\\
4&1&2+2&0&(-2-j,4)&T+1\\
5&0&5&1&(1,5)&\ge T-5\\
5&0&\text{two blocks}&0&\text{ordered}&\ge T-1
\end{array}
$$
For two pairs choose as noncentral the one of smaller $u$ degree $j\le T/2$. In the last row $B\ge0$ and $A\le-1$, since each block there has size at most four and coefficient at least $2\nu-\binom{\nu}{2}\ge2$.

Let $N=D+B$ and set
$$
\begin{aligned}
 g&=2A+N-1,&h&=3A+N-2,\\
 U&=4A^2+4AN-4A+N^2-5N,&V&=6A^2+5AN-5A+N^2-7N .
\end{aligned}
$$
On the one-dimensional coefficient space at each bracket weight, in increasing order of weights $0$, $1,2$, $5,7$, the first two boundaries are
$$
 (g,h),\qquad
 \binom{-h}{g}\left(\frac{U}{2},-\frac{(g-1)V}{6}\right).
$$
Indeed a word acting from weight $k$ starts at exponent $D-k$ and for each letter $i$ from right to left multiplies by the current exponent plus $(i+1)A+B$, then adds $i$ to the exponent. The [replay](plane-eight.py) checks the resulting polynomial identities on $0,\ldots,7$ in each parameter. The degree is bounded by the weight drop, at most seven in every univariate entry used here.

The first map is onto since $h-g=A-1$, and for $A=1$ we have $g=N+1$. For $A=1,-1$ the factors $U=N(N-1),(N-1)(N-8)$ respectively give rank one for the second map in the indicated range. This proves exactness also for a single tail at $q_0=1$, $B=2,3$ and $D>8$. For two pairs $g=T-2j\ge0$ is even and $V-U=Ag-2N<0$. Thus $g-1\ne0$ and at least one entry of the second factor is nonzero.

For $(A,B)=(1,2),(1,3),(-1,2)$ the entry from weight $12$ to $7$, multiplied by $330$, is respectively
$$
 \begin{aligned}
 &(D-4)(D-2)(D+1)(D+2)(D+3),\\
 &(D-3)(D-1)(D+2)(D+3)(D+4),\\
 &(D-14)(D-6)(D-1)D(D+1).
 \end{aligned}
$$
This gives exactness at $q_0=2$, including a single tail with $B=2$ for $D>17$. For $(A,B)=(1,2)$ the entry from weight $22$ to $15$ multiplied by $428400$ is
$$
 (D-12)(D-9)(D-4)(D-2)(D+1)(D+2)(D+3).
$$
At $q_0=3$, $T+1$ is even, so these entries prove exactness except at $T=19$ where weight $22$ is absent.

## Two and three ordered variables

For $r\ge3$ and $q_0>0$ use the full ordered coefficient spaces. The following table includes one auxiliary row for induction. The only nonzero cross coefficient among the noncentral variables occurs for a singleton and a tail. With $K$ defined below, the last columns give the dimension in degree $q_0$ in the restricted complex and the outgoing and incoming minor sizes.
$$
\begin{array}{c|c|c|c|c|c|rrr}
q_0&A&B&c_{12}&K&D\text{ at least}&\dim&\text{out}&\text{in}\\\hline
1&(1,1)&(2,2)&0&8&8&15&9&6\\
1&(1,1)&(3,3)&0&8&8&15&9&6\\
1&(-1,1)&(3,3)&1&8&10&15&9&6\\
1&(1,1,1)&(2,2,2)&0&12&12&144&91&53\\
2&(1,1)&(2,2)&0&17&17&24&15&9
\end{array}
$$
After the auxiliary row these are respectively a triple with two tails, a pair and singleton with one tail, and a pair with three or two tails. Their actual $D$ are $T-3+d,T-1,T-3,T-1$.

Restrict the transferred chain complex to first exponent at least $D-K$. This is a subcomplex since all actions increase exponents weakly. Filter the quotient by that exponent. At exponent $l<D-K$ the associated piece discards actions increasing the first exponent. This leaves precisely the retained variables with their original $A_i,B_i,c_{ij}$ at parameter $D-l>K$. Thus the one-variable calculation and the auxiliary row prove vanishing in degree $q_0$ for the quotient in each case.

For the subcomplex label a basis element by bracket weight $k$ and the vector $\beta$ of remaining exponents. Its first exponent is $D-u$, $u=k+|\beta|\le K$. The entry from $u$ to $u'$ has degree in $D$ at most $u-u'$, since every factor involving $D$ requires an increase of the first exponent. For each matrix the [replay](plane-eight.py) clears column denominators and chooses a square minor by reduction at $D=30$ modulo $1009$. Its polynomial degree is at most the sum of $u$ over selected columns minus the sum of $u'$ over selected rows. These bounds for the two minors are
$$
 (2,8),\quad(2,8),\quad(2,8),\quad(6,30),\quad(8,18).
$$
Starting at the indicated lower bound $D_0$, take exact integer determinants at consecutive arguments through $D_0$ plus this degree bound. The initial determinant is nonzero and every forward difference at $D_0$ has the same weak sign. Newton interpolation in $\binom{D-D_0}{i}$ proves nonvanishing for every integer $D\ge D_0$. The two minor sizes sum to the middle dimension. This proves exactness in each row.

## Degree-zero coinvariants

For $q_0=0$ and a single block all remaining variables are alternating tails. By the [alternating tail calculation](plane-seven.md#alternating-tails) only $D=\binom{s}{2}$ can survive. Here $(m,s)=(2,4),(3,3),(4,2),(5,1)$ have $D\ge T-5,T-6,T-6,T-5$ respectively, excluding this value.

For a pair, a singleton and two tails choose the pair as center. Write $x$ for the singleton variable. The coefficients are $A=(-1,1,1)$ and $B=(4,3,3)$, with a cross coefficient one from $x$ to each tail. Here $D=T-4$. Filtering by $x$ exponent reduces to the two alternating tails except at their Vandermonde degree one. Put $N=D-1$. In the subcomplex with $x$ exponent at least $N-3$ the degree-zero basis is indexed by decreasing tail exponents
$$
 (1,0),(2,0),(3,0),(2,1),(4,0),(3,1).
$$
Take $\rho_1$ on the first four and $\rho_2$ on the first two, with source $x$ exponent set by total degree. The [determinant](plane-eight.py) is $-56(N-3)(N+7)(N+10)\ne0$. In the quotient every tail degree exceeds one, so its degree-zero homology vanishes as well.

The other cases with $r\ge3$ have exactly two noncentral variables $x,y$. Denote the two pairs of coefficients by $(A,B),(C,E)$ and the cross coefficient by $F$. The possibilities are
$$
\begin{array}{c|c|c|c|c|c}
\text{blocks}&s&(A,B)&(C,E)&F&D\\\hline
3+1&1&(-1,4)&(1,4)&1&T-3+d\\
2+2&1&(-2-j,6)&(1,4)&2&T-3\\
2+1+1&0&(-1,3)&(-1,3)&1&T
\end{array}
$$
For two pairs $j\le(T+1)/2$ is the lesser $u$ degree. If a functional annihilates the images of $\rho_1,\rho_2$, denote its value at $x^{D-i}y^i$ by $H_i$. Put $X=D-1+2A+B$, $Y=2C+E$. Then
$$
 \begin{aligned}
 (X-i)H_i+(Y+i)H_{i+1}&=0 &&(0\le i\le D-1),\\
 (X-1-i+A)H_i+FH_{i+1}+(Y+i+C)H_{i+2}&=0 &&(0\le i\le D-2).
 \end{aligned}
$$
For $C=-1$ the two equations at zero give $-2H_0=0$. For $C=1$ elimination gives
$$
 \big((X-i)(X+Y-1-F)+(A-1)(Y+i)\big)H_i=0.
$$
If $H_0\ne0$, then $X\ne0$ since $Y=6$ and $A\ne1$. Thus $H_1\ne0$ and the two coefficients at $i=0,1$ require $(A-1)(X+Y)=0$. But $X\ge-3$. Hence $H_0=0$ in every case and the first recurrence gives zero throughout.

## Weight thirty-eight

Only $m=2,b=1,s=1,q_0=3,D=20$ remains. Use the [quadratic mark](plane-witt-mark.md#the-leading-marked-map), valid for $m=2$ by the [incoming calculation](plane-witt-incoming.md#detecting-all-the-incoming-classes). The leading marked target has two alternating tails, one mark, $q_0'=2$ and $D'=19$. On chains delete the mark of exponent $a$ and a tail of exponent $j$, inserting $e_{a+j+1}$ first among Witt inputs with the alternating tail sign.

The [replay](plane-eight.log) at prime $251$ gives unmarked dimension, outgoing rank, incoming rank and additional rank from marked cycles
$$
                         2=1+0+1 .
$$
It lifts cycles and tests the full boundary before and after the map. The preceding marked space at $q_0'=1$ has dimension $171=100+71$ exhausted by the two boundary ranks. The [cone comparison](plane-witt-mark.md#detection-before-and-after-the-filtrations) therefore proves injectivity over the rationals. At marked tail count $s'>2$ the only other preceding degree allowed by $q_0'\ge0$ would be $s'=3$. Its $u$ degree $T-1+s'=21$ is odd, excluding the pair. There are no other unmarked block positions or internal orders at $m=2$. Thus no primitive in another piece can remove the marked image. The first transverse differential kills the last possible source, proving vanishing.

Run `python3 -IB plane-eight.py | cmp - plane-eight.log` with a C++20 compiler.
