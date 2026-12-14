# A sign and an inertia threshold for the bare six-loop sum

Consider the original sum of all **4,420 bare graphs** with the
normalization of [the separated tables](resolve.md). Take real
two-dimensional momenta with sum zero and real traceless diagonal
matrix inputs of size $N\ge2$. In the notation of the
[momentum basis](../tensor/README.md#1-how-to-read-the-answer), the
squared forms $U,V,W$ are nonnegative. The three unknown differential
coefficients drop out since all six single-trace words agree and
the matching sum of $D$ is zero.

**Identical colors.** At all sizes, on four copies of a nonzero
matrix the sign is exactly the sign of $S=(U-V)(V-W)(W-U)$,
including its zeros. In particular the
[indefiniteness at sizes six and above](../tensor/README.md#4-a-rank-threshold-on-the-cartan-subalgebra)
of the combined four- and six-loop coefficient does not occur
in this bare sum.

**Symmetric pairs.** Write the momentum-ordered contact as a bilinear
form on pairs of colors, taking the first two slots against the last
two. Evaluate its quadratic form on real symmetric pairs, using the
trace metric. In the chamber
$$
                         0\le V<U<W
$$
its inertia is as follows. Put $m=N(N-1)/2$, the dimension of this
space.

* At $N=2$ the form is negative definite.
* At $N=3,4$ it has $m-1$ strictly negative directions. The last
  eigenvalue takes both signs as the momenta vary and passes through
  zero. Its sign is given below by an explicit quadratic polynomial.
* At every $N\ge5$ the form has exactly one positive eigenvalue and
  $m-1$ negative eigenvalues throughout the chamber.

The assertions are for the integrated order-six contact itself.
A symmetric pair includes arbitrary real linear combinations of
squares, so the sign of the trace direction can differ from that
of every individual square.

## Sign of each matching

Use the [bare array](resolve.json) with entries $r+s\pi^2$.
Let $A,B$ be the sum of the even and the sum of the odd rank powers,
respectively, of the $S$ column. Include the factors $N^d$.
Similarly write $d,b,c$ for the sums of the odd powers of the
$D,B,C$ columns, respectively. The contact is
$$
 6 A S\,\operatorname{tr}(X_0X_1X_2X_3)
       +H_1 L_1 + H_2 L_2 + H_3 L_3 ,
$$
where $L_i$ denotes the product of two traces pairing slot zero
with $i$. The first coefficient is
$H_1=d D_1+b B_1+c C_1+B S$, and the others are its cyclic
translations in $U,V,W$. Thus $\sum_i H_i=3B S$. The nonzero
coefficients of the polynomials $A,B$ are all positive, as certified
below. On four copies of $X$ the result is
$$
 3S\left(2A\operatorname{tr}(X^4)+B(\operatorname{tr}(X^2))^2\right),
$$
giving the identical-color assertion.

In fact $H_1$ has sign exactly that of $W-V$. Write
$$
 x=15d/32-b+B,\qquad y=-15d/32+b+c+B,\qquad
 z=d/32,\qquad h=B-c-z .
$$
Substitution gives $H_1=(W-V)Q$ with
$$
 Q=x U^2-y U(V+W)+z(V+W)^2+hVW.
$$
At $N\ge2$, we have $x,h,4xz-y^2>0$. Completing the square shows
strict positivity of $Q$ away from $U=V=W=0$. This proves the sign
claim, including coincidences. In our chamber $H_1>0$ while
$H_2,H_3<0$.

## The trace eigenvalue

Use trace-orthonormal Cartan matrices $F_a$ and a real symmetric
array $T_{ab}$ of coefficients in the pair basis $F_a\otimes F_b$.
Write $D(T)=\sum_{ab}T_{ab}F_a F_b$, a diagonal matrix of size $N$.
The quadratic form is
$$
 6A S \operatorname{tr}(D(T)^2) +
 H_1(\operatorname{tr}T)^2 + (H_2+H_3)\operatorname{tr}(T^2).
$$
The first coefficient is negative. The last one is also negative,
so the form is strictly negative for any nonzero trace-free $T$.
For the identity array $I$, the diagonal entries of $D(I)$ equal
$(N-1)/N$. Indeed adjoining the normalized constant diagonal to
the $F_a$ gives an orthonormal basis of all real diagonals, with
sum of squares one at each index. Since $\operatorname{tr}D(T)
=\operatorname{tr}T$, the cross term between $I$ and trace-free
arrays is zero. The eigenvalue on $I$ is
$$
 (N-2)H_1+gS=(W-V)E,\qquad
 g=3B+6A(N-1)/N,\qquad E=(N-2)Q+g(U-V)(U-W).
$$
At size two this is negative since $S<0$. In general $E$ has the
same quadratic expression as $Q$ with coefficients
$$
 x'=(N-2)x+g,\qquad y'=(N-2)y+g,\qquad
 z'=(N-2)z,\qquad h'=(N-2)h+g.
$$
At $N\ge5$, all of $x',h',4x'z'-(y')^2$ are positive. The same
square completion proves the strict positive sign.

For $N=3,4$, $E$ is strictly negative at $(U,V,W)=(4,0,9)$
and strictly positive at $(225,0,256)$. Both are realized by
taking $U=a^2,V=0,W=b^2$ for $0<a<b$, with determinant coordinates
$(x,y,z)=(-b/2,(a+b)/2,-a/2)$ of the momentum basis. For example,
take $p_0=(1,0),p_1=(0,x),p_2=(-z/x,y)$ and balance the fourth.
Varying $a/b$ between the indicated ratios gives a zero inside the
specified chamber by continuity.

## Rational certificates

The [calculation](rank.py) encloses $\pi$ with
$16\arctan(1/5)-4\arctan(1/239)$ using 20 and 21 terms of the two
alternating series. Indeed the tangent of four times the first
angle is $120/119$, and the difference after subtracting the second
angle belongs to $(0,\pi/2)$ and has tangent one. The positive
endpoints are squared. For each polynomial in $\pi^2$ the lower
bound uses the lower endpoint on positive coefficients and the
upper endpoint on negative ones.

The [receipt](rank.json) records these lower bounds multiplied by
$10^{18}$ and rounded down. The common column uses powers $2,4,6$
then $1,3,5$. The next two arrays give the three claimed positive
polynomials in order, coefficientwise in ascending powers of $N-2$
or $N-5$ respectively. The final pairs apply to $-E$ at the first
point and $E$ at the second. All entries are strictly positive.

~~~sh
python3 -B rank.py | cmp - rank.json
~~~
