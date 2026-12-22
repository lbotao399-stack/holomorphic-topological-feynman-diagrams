# Three exterior triples and three metric currents

Consider point transport for divergence-free fields vanishing at the origin in five coordinates. The coefficient has three exterior triple paths and three closed two-form currents $D$, with arbitrary derivatives on the currents. At derivative weight $40+h$ in vector degree $h$, the degree-three transport cohomology is zero.

In the [six-current reduction](spin-six.md#spinor-terms-and-cuts-on-different-traces) this removes the row $(h,b,c,s)=(3,3,0,3)$ by a boundary even at lower projections. Its coefficient is closed since the four-form variation supplies just one triple, and the error after singleton removal with intact four-form does not enter this row.

## Spatial types

Filter the three current factors by total Taylor order. The nonlinear vector fields lower this order, leaving the linear action on each graded piece. With $E$ the space of first-jet symbols, the three odd triples give
$$
             \Lambda^3(\Lambda^3 E)=
                 S_{(3,2,2,2)}E\oplus S_{(3,3,1,1,1)}E
$$
by [exterior duality](odd.md#fourteen-gauge-letters). The order-$u$ closed two-form contributes the hook $(u+1,1)$ by the exterior derivative relation. We allow ordered current factors, so the symmetrized summand is included.

For a resulting shape $\mu$ padded to five entries, the vector weight is $\lambda=(8-\mu_5,\ldots,8-\mu_1)$. The [relative vector calculation](../compatibility.md#reducing-to-a-point) at three nonlinear arguments needs at most three positive rows and total negative size at most three. Its total weight is at least three. Hence
$$
       \mu_3\ge8,\qquad
       |\mu|\le37,\qquad
       \sum_{i=1}^{5}\max(\mu_i-8,0)\le3.
$$
In particular each hook has $u\le10$. The other possible absolute term, in linear-field degree three and nonlinear degree zero, would require $\mu=(8^5)$. But each hook belongs to the product of one vertical pair and a horizontal strip. Before the three horizontal strips the width is at most six. Thus $\mu_4\le6$ without the relative cuts.

## Relative differential

The [enumeration](spin-three.py) gives 154 candidate weights by repeated hook multiplication. For each one use the [Weyl dimension formula](../compatibility.md#dimension-independent-of-the-differential) on three nonlinear arguments. Test the differentials out of two and three arguments by the following highest polynomials.

Take momentum columns $p_i$ and polarizations $X_i$ with $p_i(X_i)=0$. For the positive part of $\lambda$ use products of leading row minors of the momenta with column labels given by semistandard tableaux. For the reversed negative part with signs changed use the trailing rows in reverse order on the polarization columns. Use distinct labels on the latter tableau, contracting each remaining $X_i$ with any momentum other than $p_i$. Retain only products of momentum degree at least two in each slot. Alternate the slots.

In a bracket of arguments $i,j$, substitute the following momentum and polarization into the merged slot:
$$
         u p_i+v p_j,\qquad
         v p_j(X_i)X_j-u p_i(X_j)X_i .
$$
The bracket output polynomial $F(u,v)$ is homogeneous of degree $m+1$ when the merged momentum degree was $m$. For $m<3$ both arguments cannot have degree at least two. Otherwise the sum of terms with both degrees at least two is
$$
 F(1,1)-F(1,0)-(\partial_v F)(1,0)
        -F(0,1)-(\partial_u F)(0,1).
$$
This implements the Taylor cut on both arguments without restricting any other momentum. The [bracket test](spin-three.cpp) takes integer perpendicular polarizations and computes this expression modulo 1009. It alternates the $n+1$ slots with the bracket pair in increasing order, and uses the sign $(-1)^k$ to move the bracket from the first slot to slot $k$ counting from zero. Each rank is a lower bound over the rationals.

The [replay](spin-three.log) gives equality of the two ranks summed with the middle dimension in each sector. In total,
$$
        \dim C^3=6099=184+5915
             =\operatorname{rank}d_2+\operatorname{rank}d_3 .
$$
Since consecutive differentials compose to zero, every lower bound is attained. The finite filtration on the current orders now gives the assertion.

~~~sh
python3 -IB spin-three.py | cmp - spin-three.log
~~~
