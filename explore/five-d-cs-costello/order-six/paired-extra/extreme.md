# The three maximum faces of core 28

Use the two sums of logarithmic powers in
[the six-vertex reduction](stars.md#2-a-six-vertex-network),
$$
     S_5=a_6+a_7+a_{14},\qquad S_4=a_9+a_{10}+a_{13}.
$$
On the entire core in [the paired detector](periods.md),
$$
 S_5\le16,\quad S_4\le16,\quad S_5+S_4\le30 .
$$
All three bounds are attained. This calculation integrates the
**union of their equality sets**, with every word contributing to
each exponent included. The [exact values](extreme.json) in the
normalization of (1) of the paired detector are
$$
\begin{aligned}
 \Delta c_2&=-\frac{414101465267159093}{42930323758822500000}
          +\frac{43727195339037883}{44741293896499200000}\pi^2,\\
 \Delta c_4&=-\frac{1412622193812917}{24977642914224000000}
          +\frac{7178656806399643}{1252756229101977600000}\pi^2,\\
 \Delta c_6&=0.
\end{aligned}
$$
The earlier [fifteen monomials](stars.md) all occur in this answer.
The field `increment_after_stars` subtracts their exact value.
Both new contributions to $c_2,c_4$ are strictly positive, certified
by the alternating arctangent bounds of [leading.py](leading.py).
There are 36,985 distinct powers in the union, 36,970 additional.
The rest of the core has $S_5,S_4\le15$ and $S_5+S_4\le29$.
No claim about cancellation of that remainder is used.

| Disjoint part | Ordinary monomials | After fusion | Distinct last integrals |
|---|---:|---:|---:|
| $S_5=16$ | 16,569 | 1,066 | 454 |
| $S_4=16$ | 20,391 | 1,352 | 430 |
| $S_5=S_4=15$ | 25 | 5 | 96 |

## Recovering the boundaries exactly

For either star put weight $-1$ on its three edges and zero on
all others. In [the position formula](periods.md#2-rational-construction-of-the-output)
keep the minimum total cost over all partitions, all pairings and
all choices of terms in each cut or signed minor. For a product
the costs add and for a sum their minimum is a lower bound.
The denominator has cost $6\min \mathrm{wt}(U)+\mathrm{wt}(T_{14})$,
where $U$ is the cotree polynomial. Its leading part is exact by
positivity. Subtract this cost and include the obligatory mark
powers. On all six labels the bound is $-13$, hence a maximum
of 16 for the three logarithmic powers. The same algorithm on
the union of the two triples gives $-24$ as the best of the
six bounds. This gives the upper bound 30 for the sum.

For the joint maximum use direct multiplication with exact
division as in [the earlier face](stars.md#1-exponents-and-signs).
The two larger faces use an additional finite reconstruction.
In the direction of a single star retain only the terms at cost
$-13$. Before possible cancellation this gives
$$
  P_*=\frac{F}{8d\,T_{14}\,U_*^6}.
$$
Here $U_*$ retains all minimum cotrees, $d$ clears the two-coordinate
moment table and $F$ includes every tied term with its determinant
and orientation signs. If no term survives the cancellations this
formula gives zero. Otherwise it gives the corresponding full part
of the degree-30 polynomial, since the denominator has nonzero
leading term and no lower term exists on the output side.

For each variable $T_j$ separately use the same min rule on these
tied terms with weights $+1$ and $-1$ at $j$. Subtract the respective
denominator costs, including $T_{14}$. This bounds the minimum and
maximum exponents in the quotient, regardless of signed cancellations.
Intersect with $[0,6]$ by [the polynomial support](periods.md).
Call the resulting endpoints $l_j,h_j$ for that label. They agree
on all three chosen star coordinates. Divide $8dP_*$ by
$\prod_j T_j^{l_j}$. This is an integer polynomial by the primitive
polynomial lemma, since the monomial and $U_*^6$ are primitive.
Fix $T_{13}=1$ in the first calculation and $T_{14}=1$ in the second.
Homogeneity recovers its missing exponent by subtraction after
interpolation. Call the fixed index $i$.

Over the six labels take the coordinatewise maximum $b_j$ of
$h_j-l_j$, with $b_i=0$, and the maximum $D$ of $30-\sum l_j$.
The [integer calculation](extreme.cpp) evaluates at
$$
        T_j=1+v_j,\qquad 0\le v_j\le b_j,\quad
        v_j\in\mathbb Z,\quad\sum v_j\le D.
$$
There are 100,000 points on the first grid and 137,818 on the
second. Every division is checked exactly. Since decreasing one
index preserves the grid, the Newton products
$\prod_j\prod_{k=1}^{v_j}(T_j-k)$ form a triangular monic basis
for all possible monomials. Successive ordinary divided differences
on each axis recover their coefficients, with the division at
step $s$ given by $s$. Backward multiplication by the linear
factors recovers every ordinary coefficient. The [driver](extreme.py)
checks all recovered exponents against the separate box of their
own label. The two faces are disjoint. On their intersections
with the joint face every coefficient is checked again by the
direct polynomial division above, leaving precisely the equal-15
row of the table.

## Integration and a general cancellation

Use the beta factor at [four-length fusion](stars.md#2-a-six-vertex-network)
and reflect $0\leftrightarrow2,\ 4\leftrightarrow5$ when the chosen
star is 4. All the resulting networks have $S_5=15,16$.
Remove 5 by the Schur complement, then use the two independent
triangles of [the odd-dimensional integral](stars.md#4-an-odd-dimensional-two-triangle-integral).
For $S_5=16$ both of the latter power sums are strictly below 15,
so $m=0$ suffices. When both sums in the original network are 15,
vertex 4 still has power sum 15 after removing vertex 5. Use
$m=1$ at 4 and $m=0$ at 0. In particular the three monomials of
$\Delta$ at 4 replace each order $q-\alpha_i$ in turn by
$q-\alpha_i-1$, with the other two unchanged. The radial power
in (7) at 4 becomes $7-\sum j_i$ and the power of two prefactor
for the pair of triangles becomes $2^{-10}$. With the three merges
and the final link $13$ this implements all gamma factors of
that formula.

There are 460 distinct last integrals $J(a,b,c)$ in (8) there.
The symmetry in $a,b$ puts $a\ge b$. Allow negative $b$ by
$$
 J(a,b,c)=2J(a,b+1,c-1)-J(a,b+1,c)-J(a-1,b+1,c),
$$
using $B=2(1+u)-1-A$. Every intermediate triple satisfies
$a,b<14,\ a+b+c>13$, the absolute convergence test at the
two corners and at infinity. This gives the moment table in
the receipt.

**No logarithm of two is necessary for any convergent star
integral in (2) of [the earlier result](stars.md).** More generally,
for arbitrary integers $a,b,c$ with $a,b<14$ and $a+b+c>13$,
$$
                J(a,b,c)\in\mathbb Q+\mathbb Q\pi^2 .
$$
Indeed perform the inner rational integral in $v$, put $t=u/(1+u)$
and include the Jacobian. The integrand is
$R(t)+S(t)\log t$ with rational functions over $\mathbb Q$ having
possible poles only at $0,1,-1,\infty$. This follows by partial
fractions in $A=u+v,\ B=1+u-v$, with $A+B=1+2u$, including
polynomial terms when exponents are nonpositive. The logarithms
are exactly the endpoint logarithms of the two simple poles.

By [the elementary endpoint table](stars.md#5-endpoint-arithmetic),
the formal coefficient of $\log2$ in the integral equals
$$
           \operatorname{Res}_{t=-1}
              (R(t)+S(t)\log(-t))\,dt .
$$
The branch is real for negative $t$. In fact the simple pole of
$R$ contributes its residue, and $(1+t)^{-j}\log t$, $j>1$,
contributes $-1/(j-1)$, exactly the Taylor coefficient of
$\log(1-(1+t))$. There are no other contributions. The argument
uses constant terms at the endpoints, valid by absolute convergence
of the original sum.

To see that the residue is zero, take $u$ near $-1/2$ and replace
the middle of the $v$ interval by a fixed upper semicircle around
$1/2$. Both poles $-u,1+u$ remain away from this contour. The
modified integral is holomorphic there. The rational endpoint
terms are unchanged. For real $u$ sufficiently close to $-1/2$
but unequal to it, each endpoint logarithm has real part given
by the logarithm of the absolute value of its argument.
Consequently the real part of the modified integral including
the Jacobian is precisely $R(t)+S(t)\log(-t)$ there.
It is bounded, which removes every pole in this meromorphic
germ. This proves the assertion without any independence
assumption about numerical constants.

## Reproduction

The driver requires Python, python-flint, a C++17 compiler and GMP
with its C++ interface. It builds the integer grid evaluator in a
temporary directory.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B extreme.py | cmp - extreme.json
~~~
