# A third-order equation at six transverse arguments

The [bound of 47](../plane-thirteen-six/#the-remaining-collision) is zero. In the same notation, at plane weight 74 and $0\le s\le3$,
$$
 \ker\big(H^{13}(C_{6,s})\xrightarrow{d_\perp}H^{14}(C_{7,s})\big)
 =
 \operatorname{im}\big(H^{12}(C_{5,s})\xrightarrow{d_\perp}H^{13}(C_{6,s})\big).
$$
Only $s=3$ requires the following argument. The [two-center calculation](../plane-thirteen-six/) reduces this case to the marked map on $T_6$, the collision submodule of the six-label moment ring in moment degree 40. We show that this map is injective on the remaining degree-thirteen classes.

## The closed pair

Use the ordinary Witt complex on the collision with three tails and its marked counterpart with four tails, including the total-degree shifts. Write $J$ for the [marked map](../plane-witt-pair.md#the-leading-map-on-active-cohomology). Its exchange term is zero on the collision by $u_i\prod_{l\ne i}(x_i-x_l)=0$ at the generic collision. A class with exact image gives a pair of degree-thirteen cochains $v,y$ satisfying
$$
                      dv=0,\qquad Jv+dy=0 .
$$
The differential on pairs sends $(v,y)$ to $(dv,Jv+dy)$. In each centered degree at least two, the associated pair complex has zero degree-thirteen cohomology by the [preceding ranks](../plane-thirteen-six/maps.log). Thus it suffices to show that after subtracting boundaries the coefficients in orders zero and one vanish. We retain the equations through order three.

Take the last position as translation center and write $x_i$ for the relative positions, so $x_6=0$. At internal degree $d$ the ordinary and marked positive Witt cochains have parameters
$$
 (q_0,D)=(2,16+d),\qquad (0,11+d)
$$
respectively in degree thirteen. Increase $q_0$ by one for degree fourteen. A basis uses a strictly increasing tuple of positive Witt indices, a strictly increasing tuple of tail exponents and, when marked, an additional nonnegative exponent $a$. All entries sum to $D$. We use the full positive Witt complex before contracting the bracket.

Put $P_j=\sum_i x_i^j$ and
$$
 D_j=\sum_i\left(x_i^{j+1}\partial_{x_i}
                     +(j+1)x_i^ju_i\partial_{u_i}\right).
$$
The moments are stable since $D_j$ sends the moment of order $r$ to $r+j+1$ times the moment of order $r+j$. The collision submodule is stable since simultaneous vector fields preserve the diagonal ideal.

Use the transpose of the [chain boundary](../plane-witt.md#translation-and-the-small-witt-calculation) with its stated signs. For a Witt entry $j$ remove it with the sign $(-1)^i$ of its zero-based index $i$. With $t=3$ or $4$ tails the resulting terms on coefficients are as follows.

* Raise a tail exponent $l$ by $j$ with coefficient $l+j+7$, or by $j-r$ with coefficient $P_r$ for $1\le r<j$. Alternate the tail entries.
* In the marked column raise $a$ by $j$ with coefficient $a-2(j+1)$.
* Keeping all tail and mark exponents, act on the internal coefficient by
$$
           -D_j+\left(6+t-\frac{5(j+1)}2\right)P_j
                  +\frac12\sum_{r=1}^{j-1}P_rP_{j-r}.
$$

Indeed the internal divided differences sum to
$$
 \sum_{i<l}\sum_{r=0}^j x_i^r x_l^{j-r}
   =\left(6-\frac{j+1}2\right)P_j+\frac12\sum_{r=1}^{j-1}P_rP_{j-r}.
$$
Subtract the derivative term $2(j+1)P_j$ and add $tP_j$ from the tail divided differences. The ordinary Witt bracket terms use $[e_i,e_j]=(j-i)e_{i+j}$ with $e_j=w^{j+1}\partial_w$.

For $J$ write $\prod_i(w-x_i)=\sum_{r=0}^6 c_r w^{6-r}$. Delete one marked tail of exponent $l$ and the mark of exponent $a$. Insert the field with index $a+l+5-r$ first with coefficient $c_r$, alternating over the chosen tail. Use
$$
              c_0=1,\qquad c_r=-\frac1r\sum_{j=1}^r P_j c_{r-j}.
$$
Through order three every inserted field is positive, so the simple-pole translation representatives apply on both sides. The [equation builder](jet.py) checks the two-step compositions in each order through three using
$$
 [D_i,D_j]=(j-i)D_{i+j},\qquad [D_i,P_j]=jP_{i+j}.
$$

## Changing the translation center

Write $\bar x=P_1/6$. In order zero the pair coefficients can be taken invariant under all six labels. In order one we allow the sum of an invariant centered coefficient and $P_1$ times any invariant coefficient of order zero.

To justify this allowance, start with the invariant class of the pair, averaging a marked primitive as well. The translation reduction uses a simple pole in the common center, an argument equal to translation and no component without that argument. Under a permutation, the center changes by one internal linear form $\delta=x_i$. Relative tail and mark coordinates all shift by the opposite displacement. In order zero the induced action on the external basis is the identity. In order one a transformed order-zero coefficient therefore gets only terms of the form $\delta$ times that coefficient, with constant changes of the external basis. In detail, expanding a center pole produces a double pole times $\delta$, and shifting any other Laurent power contributes its derivative times $\pm\delta$. Remove the double pole by the translation boundary of a simple pole without a translation argument. The term from translating the remaining Witt arguments preserves pole order, hence changes the simple pole by a constant matrix times the same $\delta$. This works on both columns: in the associated order the inserted field is positive. After eliminating higher poles, closedness forces the component without translation to vanish by injectivity of the translation differential and the simple-pole cokernel description.

First average the order-zero term, and then average again using its invariance. The average of the displacements is $\bar x$. The order-one terms already present are averaged in the centered variables $x_i-\bar x$. This proves the allowance. Subtracting a boundary in order zero with invariant coefficients preserves it: the only new internal operators of order one are $P_1,D_1$, and on an invariant moment polynomial $f$ of degree 40,
$$
                 D_1 f=2\sum_i(x_i-\bar x)u_i\partial_{u_i}f
                              +80\bar x f .
$$
The first term is invariant and the second lies in the allowed extra space. Order-one boundary elimination uses constant matrices there.

## Necessary equation in centered degree three

Let $A$ and $B$ denote the order-preserving matrices out of and into total degree thirteen. Choose coordinate rows independent on the image of $B$ and clear those coordinates using actual boundaries, retaining all higher-order terms of the resulting closed pair. In the remaining columns choose an invertible minor of $A$ and solve the selected equations, accounting for lower orders. The [calculation](check.log) gives
$$
\begin{array}{c|rr|rrr}
 d &\text{rows of }A&\text{columns of }A&
 \text{boundary coordinates}&\text{solved coordinates}&\text{free}\\\hline
 0&100&165&81&82&2\\
 1&154&219&99&119&1\\
 2&229&287&120&167&0\\
 3&330&368&144&224&0 .
\end{array}
$$
The free coefficients in orders zero and one are the only unknowns needed. After substitution, one remaining row in order three gives an operator on these three coefficients. The transcript lists it modulo 251, with a positive entry $j$ in a word denoting $D_j$ and a negative entry $-j$ denoting multiplication by $P_j$, rightmost acting first.

For the moment-degree 40 unknowns use products of $\sum_i u_i^j$ for $2\le j\le6$. In order one also use one factor $\sum_i(x_i-\bar x)u_i^l$ with $2\le l\le5$. These span the invariant coefficients: after averaging, the coefficient at $x_i-\bar x$ is symmetric in the remaining weights. Express it in the symmetric functions of all weights and $u_i$, then reduce powers of $u_i$ by its monic degree-six equation. Exponents zero and one vanish by centering and the linear moment. The numbers of columns, 361 and 1064, equal the cycle-index dimensions. By the [two-block restrictions](../plane-thirteen-six/low.py) retain at most six coefficients in order zero and 35 in order one. With the extra center displacement we allow
$$
                    2\cdot6+35+6=53
$$
unknowns.

The [evaluation](check.py) uses four trace-zero choices of weights. Set $x_6=0$ and eliminate $x_1$ by the linear moment. Evaluate homogeneous cubics in the remaining four variables at $(1,\alpha_1,\alpha_2,\alpha_3)$ for nonnegative integers with $\sum_i\alpha_i\le3$. This is invertible by the falling-factorial basis. The quadratic moment times the four variables and the cubic moment span five independent relations, leaving fifteen coordinates. Apply the operators before specialization using Leibniz and
$$
        D_j\sum_i x_i^r u_i^l=(r+(j+1)l)\sum_i x_i^{r+j}u_i^l.
$$
The successive ranks on 53 columns are $15,30,45,53$.

Each selected pivot submatrix is invertible modulo 251, so its inverse lifts over the rationals with denominators prime to 251. For the split kernels retain just a maximal independent set of sampled rows over that field. The bases of the resulting nullspaces lift by solving the pivot coordinates. All actual collision coefficients satisfy these rows. The sampled weights lift with their trace constraints, and the five cubic relations lift with unchanged rank by the same minors. Thus the $60$ by $53$ test has full column rank over the rationals too. All free coefficients vanish. The order-zero and order-one terms are therefore removed by boundaries, which proves the claim by the finite internal filtration.

Run here with Python, NumPy and python-flint.
~~~sh
python3 -IB check.py | cmp - check.log
~~~
