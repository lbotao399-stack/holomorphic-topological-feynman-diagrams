# Plane degree eleven at every multiple of four from weight sixty

Let $L$ be the Lie algebra of formal Hamiltonians in $p,q$ modulo constants, with translations included. Give a homogeneous polynomial of degree $j$ weight $j-2$, and put $E=-pq$. Then
$$
 H^{11}(L,E)_w=H^{11}(L,\mathfrak{sl}_2)_w=H^{11}(L)_w=0
 \qquad (4\mid w,\quad w\ge60).
$$
The cases [60](../plane-witt-six/), [64 and 68](../plane-witt-64-68/), [72 and 76](../plane-witt-72-76/) are already known. We prove the Cartan-relative assertion for $w=2T$ with $T$ even and $T\ge40$. The [Cartan injection](../plane-witt.md) gives the quadratics-relative assertion. The other possible row for absolute cohomology is [degree eight](../plane-eight.md), zero at positive weights.

## Position systems

Use the [position filtration](../plane-witt.md) with $m$ transverse inputs of second-coordinate degree at least two, $b$ independent blocks and $s$ horizontal tails. At $m\le4$ take the [alternating blocks](../plane-witt-blocks.md) and let $d$ denote the sum of their internal degrees. At $m\ge5$ use ordered positions, with $d$ the number of canceled pairs. Write $q_0$ for the positive Witt degree after translation and $D-k$ for polynomial degree at bracket weight $k$. Then
$$
 \deg_u=T+s,\qquad q_0=10-m-b-s,\qquad
 D=T+1-b+2m-\binom m2-ms+d .
$$
Only $2\le m\le9$ and $1\le b<m$ occur. At $m=2$, at a pair with singletons for $m=3,4$, and at two pairs for $m=4$, the moment degree must be even, hence $s$ is even.

We use the [degree-ten conventions](../plane-ten/). Take one block at the translation center. For a remaining position $i$ write $a_i$ for its coefficient of $f'$, $c_{ij}$ for the subtracted divided difference coefficients, $A_i=1-a_i$ and $B_i=\sum_{\substack{j\ne i\\\text{positions}}}c_{ij}$, including the center. The action of $e_j=t^{j+1}\partial_t$ for $j\ge1$ at exponent $h$ is
$$
  y_i^h\longmapsto (h+(j+1)A_i+B_i)y_i^{h+j}.
$$
Each noncentral pair $i,l$ also contributes multiplication by $c_{il}\sum_{\substack{1\le v<j\\\text{power splits}}}y_i^v y_l^{j-v}$. A tail has slope one and shift $m$, a singleton slope $-1$. For an ordered block of size $n$, the $n-1$ nonroots have positive moment degrees, whence $a_i\ge 2n-\binom n2+n-1$.

### Minimal resolution

Continue the [rational positive Witt resolution](../plane-ten/#positive-witt-degree-five-and-six). Its generating weights up to degree seven are
$$
0,\quad 1,2,\quad5,7,\quad12,15,\quad22,26,\quad35,40,\quad51,57,\quad70,77 .
$$
We need only one new column at weight 57. Solve against the entries $35\to26$ and $40\to26$. Vanishing in the other row follows from the nonzero $22\to15$ entry and the domain property of the enveloping algebra. In the component at 40 exclude words starting with eleven $e_1$'s. The normalized entry $51\to40$ has leading word $e_1^{11}$ with coefficient one, so those coordinates restrict to a triangular isomorphism on the weight-six right multiples of the 51 column. This fixes the new generator modulo those multiples.

The [calculation](pbw.py) commutes through a run of $n$ equal letters using
$$
 e_a e_b^n=\sum_{\substack{0\le i\le n\\\text{commutator orders}}}\binom ni
   \left(\prod_{r=0}^{i-1}(b-a-rb)\right)e_b^{n-i}e_{a+ib}.
$$
There are 1002 unit leading columns and 286 residual columns. The residual rank is at least 285 and the recovered nonzero vector annihilates every equation. The two entries have 924 and 286 nonzero coefficients.

### Zero or one variable

With no variables only $D=q_0(3q_0\pm1)/2$ can contribute. This leaves $m=2,T=74$ and $m=3,T=48,54$.

With one variable put $A=A_1$, $N=D+B_1$ and $g=2A+N-1$. At positive $q_0$ a nonzero outgoing and incoming entry exhaust both slots. Use the [lower entries](../plane-nine/#one-variable) and [higher entries](../plane-ten/#positive-witt-degree-five-and-six). For $A=1$ it suffices that $D\ge8,12,22,35,51$ at $q_0=1,2,3,4,5$ respectively. At $A=-1$ the bounds $D\ge 8,16,27$ suffice in degrees one to three since $B_1>0$. In degree four we use $N>41$ with $D\ge35$. For a pair and a singleton at $m=3$ with no tails, $q_0=5$, $D=T+2$ and $N=T+4$. The [integral roots](variable.log) of $51\to40$ at $A=-1$ are
$$
 1,2,3,6,8,13,16,23,27,41,58 .
$$
Thus $T\ge56$ suffices.

For two nonsingleton blocks without tails put the greater $a_i$ at the center, giving $g=a_0-a_1\ge0$. At $m=5,6,7$ the required positive degrees are $3,2,1$ respectively. The [degree-two through degree-four tests](../plane-ten/#positive-witt-degree-five-and-six) apply with $A\le-2$. For the two pairs at $m=4$ one needs the degree-five matrix as well. The [four entries](variable.py) at $A\le-4,g\ge0$ have possible simultaneous integral zeros only at
$$
 (A,g)=(-6,0),\ (-4,0),\ (-4,2).
$$
Here $g-2A=D+B_1-1=T+4\ge44$, excluding all three. At degree zero one variable is exhausted by $e_1,e_2$ since their coefficients differ by $A-1$ for an ordinary variable. One can always take the smaller block by size there, giving $A\le-1$. With only tails in degree zero, the [alternating calculation](../plane-seven.md#alternating-tails) requires $D=\binom s2$, strictly below the parameters here.

## Several variables at fixed shifts

For first variable $x$ retain the subcomplex with exponent at least $D-K$. At smaller exponent $l$, filtering by this exponent leaves the remaining variables with the same shifts and mutual coefficients at $D-l>K$. When $x$ is a distinguished tail, exactness with the remaining tails alternating implies exactness on the fully alternating summand. Further ordered enlargements likewise suffice by averaging.

Write $u=k+|\beta|$ for bracket weight plus the sum of the other exponents. A column with label $u$ has $x$ exponent $D-u$. Entries to a row labeled $v$ vanish for $v>u$ and have degree at most $u-v$ in $D$. At $D=70$ modulo 1009 the [fixed calculation](fixed.py) selects square minors. Eliminate constant pivots at $u=v$ over the rationals. The degree bound for the determinant is the column sum of $u$ minus the row sum of $v$. Exact determinants at consecutive integers from $D_0$ through $D_0$ plus that bound have initial forward differences of the weak sign of the nonzero first value. The Newton expansion gives nonvanishing at every integer $D\ge D_0$.

The [rank transcript](check.log) includes the following largest pure-tail cases. The ranks are on the clipped space with the first tail distinguished.
$$
\begin{array}{cc|c|rr|rrr}
m&s&q_0&K&D_0&\dim&\text{out}&\text{in}\\ \hline
2&2&5&62&62&51&33&18\\
2&4&3&46&46&2002&1422&580\\
2&6&1&30&30&1702&1125&577\\
3&2&4&44&44&42&27&15\\
3&3&3&37&37&301&207&94
\end{array}
$$
If there is one nonsingleton block of size $n$ and $r$ singletons, put the former at the center and a singleton first. The singleton shifts are $v_i+r+s-1$ with $v_i=n$ at $m\le4$, and $1\le v_i\le n$ for ordered blocks, as the root pair survives. All cross coefficients involving a singleton are one away from the center. The replay takes all such shifts, ordering the singletons by shift. With multiple singletons it keeps ordered variables. At $m=3,r=1,s=2$ the threshold is $D_0=41$, with $K=37$ and ranks $207+94=301$. In every other such multivariable case with $m\le6$ the replay checks $D_0\le40-r+2m-\binom m2-ms$.

The quotient induction uses the same tests with one fewer variable and the one-variable bounds above. For two ordered variables in degree zero at $D\ge7$ use the [two-variable recurrence](../plane-nine/#two-variable-coinvariants). With fixed shifts its quadratic coefficient is nonzero since the shifts are positive and $D\ge7$. If both variables are tails the forward recurrence has no vanishing denominator and its first coefficient $X-i$ is nonzero for $i<D$. One zero among the first three terms forces all zero. At $m\ge7$ the only systems with several variables beyond pure tails have two variables at degree zero. The quadratic coefficient there is $-a_0<0$ by the position formulas.

## Variable coefficients

When two blocks have variable coefficients, take $a_0\ge a_x$ on those two blocks. Write $f$ for the size at $x$, $r$ for the number of additional singleton blocks and $y_i$ for their cross coefficients with the center. Then
$$
 A=1-a_x,\qquad
 g=a_0-a_x+r-\binom r2-\sum_{\substack{1\le i\le r\\\text{singletons}}} y_i-(m+1-f)s .
$$
Each singleton has cross coefficients between one and the size of each variable block. A tail has coefficient $f$ with $x$ and one with a singleton. In the [bivariate tests](variable.py) only $g$ and $A$ are needed since $D=g-2A-B_x+1$ cancels the first shift in each action. The following list gives $K$ in the stated order of $s$.
$$
\begin{array}{c|c|c|c}
m&\text{block sizes}&s&K\\ \hline
4&2+2&2,4&24,12\\
5&3+2&1,2,3&18,13,8\\
5&2+2+1&0,1,2&23,14,9\\
6&4+2\ \text{or}\ 3+3&1,2&11,7\\
6&3+2+1&0,1&12,7\\
6&2+2+1+1&0&7
\end{array}
$$
At $m=4$ use $A\le-4$ by the minimum even pair degree two. For ordered positions use $A\le 2-3f+\binom f2$. In all rows $D\ge K$ and $g-2A=D+B_x-1\ge24$. The quotients with pure tails follow from the fixed minors, one variable or the degree-zero alternating calculation. With one singleton and tails retained in order use the auxiliary fixed shifts in the replay. Two remaining variables in degree zero with a singleton use the recurrence above.

For each boundary eliminate the constant pivots at equal $u$. Select minors of the residual matrix at $A=-21,g=17$. Their sizes plus the constant ranks for the two boundaries add to the middle dimension. Since composition is identically zero this proves the selected sizes are the generic ranks, so the matrices of maximal minors have rank one over $\mathbb Q(A,g)$. For a nonzero anchor minor compute the gcd of a list with its rows held fixed and the gcd of a list with its columns held fixed. Their product equals the anchor up to scalar by the [exact test](variable.log). Thus the crossed minors are the products of the two normalized lists up to nonzero scalars, by a polynomial identity valid also at zeros of the anchor. For each list take the gcd of the resultants in $A$ of the first member with the others. At its integral roots $g$ above the specified lower bound take the integral roots in $A$ of the common gcd after substitution. All remaining pairs in the allowed slope range have $g-2A<24$. This proves the ranks at every required specialization.

### Three pairs

At $m=6$ with three ordered pairs take $a_0\ge a_x\ge a_y\ge4$. The coefficients $F=c_{xy}$ and $b'=c_{0y}$ each belong to $\{2,3\}$. Indeed, of the four inter-pair edges, the nonroot of the pair with later root cancels its edge to the earlier root and possibly to the earlier nonroot. Here
$$
 A=1-a_x,\quad C=1-a_y,\quad B_y=F+b'+2s,\quad
 g=a_0-a_x+a_y-b'-1-5s .
$$
At $4\le a_y<22$ use the same bivariate test, with $K=11,7$ at $s=0,1$. For $a_y\ge22$ set $a_y=22+u$, $a_x=a_y+v$, $a_0=a_x+w'$ with nonnegative gaps. The [three-variable check](cone.py) uses
$$
 (A,g,C)=(-21-u-v,\ 21+u+w'-b'-5s,\ -21-u).
$$
At $s=0$ use $K=8$. The degree-one space has dimension 15. The outgoing and incoming minors of sizes 9 and 6 have degrees 9 and 18, with 96 and 660 terms. At $s=1$ use $K=7$. The degree-zero minor of size 36 has degree 29 and 432 terms. In each determinant the constant term is nonzero and every coefficient has its sign, for all four pairs $(F,b')$.

For the first quotient only $y$ remains, at degree one and $D'>K$. Its own $g$ can be negative. In the [degree-two matrix](../plane-nine/#one-variable) the two factors requiring a common zero are
$$
 U=g^2-3g+6C-4,\qquad (g-1)V,\qquad V-U=(C-2)g+4C-2.
$$
At $g=1$, $U=6C-6$. Otherwise $U=V=0$ requires $g=-4-6/(C-2)$. For integral $C\le-3$ this leaves $C=-4,g=-3$, where $U=-10$. For the second quotient use the degree-zero recurrence with first slope $C$, second slope one and cross coefficient two. Even if the quadratic coefficient vanishes, $X+Y=C+2$ in that recurrence, and $P(-Y)=(C+2)(C-1)\ne0$. The same consecutive-zero argument applies.

## Remaining finite terms

The [finite calculation](finite.py) takes the following 53 systems, including the one-variable shortfalls. Only the indicated parameters are needed, with even $T\ge40$ throughout.
$$
\begin{array}{ccc|c|l}
m&b&s&q_0&\text{condition}\\ \hline
2&1&0&7&D=77\\
2&1&2&5&D<62\\
2&1&4&3&D<46\\
3&1&0&6&D=51,57\\
3&1&1&5&D<51\\
3&1&2&4&D<44\\
3&1&3&3&D<37\\
3&2&0&5&T\le54\\
3&2&2&3&D<41
\end{array}
$$
The [marked maps and incoming classes](marked.md) exhaust the entire degree-eleven row.

## One nonlinear ghost at normal index three

Use $T=2k-3$ here as in the [normal projection](../eight-pencil.md#the-normal-projection-at-arbitrary-weight). At exterior count $h=1$ and normal index $R=3$ this projection uses the plane with
$$
 n=6+2R-a-h=11-a,\qquad w=2(T-R)=4(k-3),
$$
where $a$ is the ambient frame degree. At $k\ge18$ and $a=0$ the theorem gives zero. For positive $a$ one has $n\le8$. The [low degrees](../../planar-six.md), [degree seven](../plane-seven.md) and [degree eight](../plane-eight.md) vanish at all these weights, including the linear-field row three degrees lower. This removes the index-three projection in every frame. At order twenty-two the [next open test](../generic-nineteen.md#remaining-ranks-and-descent) has $R=4$, $a=0$, hence $(n,w)=(13,74)$.

## Replay

Use Python with SymPy and python-flint, and a C++20 compiler. The calculations used SymPy 1.14 and python-flint 0.9.0.
```sh
python3 -B check.py | cmp - check.log
python3 -B variable.py | cmp - variable.log
python3 -B cone.py | cmp - cone.log
python3 -IB direct.py | cmp - direct.log
```
