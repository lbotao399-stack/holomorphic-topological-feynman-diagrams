# Two remaining planar layers at order eighteen

The [final marked calculation](plane-witt-six/) removes the remaining weight-sixty plane cohomology in degree eleven.

Let $L$ be the Lie algebra of formal Hamiltonians on $p,q$, modulo constants, with bracket $\{f,g\}=f_p g_q-f_qg_p$. A degree-$i$ Hamiltonian has weight $i-2$. For the [order-eighteen coefficient](generic-eighteen.md) the plane group is in ordinary degree eleven and weight sixty. Its absolute cohomology is a quotient of the cohomology relative to the quadratics $\mathfrak{sl}_2$, since the other possible row uses [relative degree eight](../planar-chains.md), which vanishes.

Work relative to $E=-pq$ and filter cochains by at least $m$ inputs $p^i q^j$ with $j\ge2$. This is a filtration by subcomplexes since the other inputs form a subalgebra. In degree eleven and weight sixty **only $m=3,4$ can contribute**. The calculation gives
$$
 \begin{array}{c|r|r|r}
 m&\text{distinct systems}&\text{largest middle space}&
 \text{dimension upper bound}\\\hline
 2&8&28&0\\
 3&26&435&366\\
 4&219&2300&12473\\
 5&1221&3276&0\\
 6&4777&528&0\\
 7&11082&36&0\\
 8&1648&1&0\\
 9&29&0&0
 \end{array}
$$
In particular the quadratics-relative group injects into cohomology of the quotient retaining at most four such inputs. This holds for any linear choice of the two symplectic coordinates. The last column bounds the ordered coefficient calculation below. [Alternation in the transverse arguments](plane-witt-blocks.md) improves the two bounds to $61$ and $481$. The result does not decide existence of a class in this degree.

To see the injection into the $E$-relative group, take the linear fields first. Relative to the Cartan line in $\mathfrak{sl}_2$, every nontrivial irreducible has zero cohomology. Odd highest weights have no slots and positive even highest weights give dimensions $1,2,1$ with both ranks one by the raising and lowering formulas. The trivial module gives rows zero and two. Extend the functional dual to $E$ by zero on all other monomials. Its differential is $E$-relative and restricts nontrivially to $p^2,q^2$. Multiplication by this closed cochain lifts the entire second row from quadratics-relative cochains. This proves the injection. The rows with $m\ge5$ have zero degree-eleven cohomology by the calculation below, giving injectivity after projecting to the stated quotient as well.

## The preserving differential

Write $A$ for the abelian ideal of functions of $p$ modulo constants in the subalgebra $A\rtimes W$ of Hamiltonians of $q$-degree at most one. Write $W_f=-f(p)q$ for the vector field $f(p)\partial_p$. Regard $A$ as polynomials $\phi$ by taking the derivative in $p$. The $W_f$ action on $\phi$ is $(f\phi)'$. Polynomial fields suffice for each fixed weight. The differential preserving $m$ computes cohomology of $A\rtimes W$ relative to $E$ with coefficients in the alternating dual of $m$ copies of $L/(A\rtimes W)$, shifted by $m$. The terms with one quotient input use the induced module action. Taking ordered coefficients gives an upper bound since alternation is a direct summand.

In one quotient input use
$$
       p^j q^{d+2}/(d+2)!,\qquad j,d\ge0.
$$
Represent the dual by $x^{-j-1}u^d$ with nonnegative powers of $x$ discarded. On $m$ ordered inputs the action is
$$
 \begin{aligned}
 \phi&\longmapsto-\sum_i u_i\phi(x_i),\\
 W_f&\longmapsto\sum_i\left(f(x_i)\partial_{x_i}
                    +f'(x_i)(3+u_i\partial_{u_i})\right).
 \end{aligned}                                                     \tag{1}
$$
Here the sums are over the ordered inputs. Indeed the action of $A$ lowers the exponent of $q$ by one, with output of $q$-degree one discarded. Integrating $f\partial_p$ by parts gives the additional unit in the second coefficient.

For $P(t)=\prod_i(t-x_i)$, split the polynomial argument $\phi(t)$ into its remainder of degree below $m$ and $P(t)$ times another polynomial. The latter ideal acts trivially, and is stable under $W$ including its action on the $x_i$, by
$$
 \left(f(t)\partial_t+\sum_i f(x_i)\partial_{x_i}\right)P(t)
      =P(t)\sum_i\frac{f(t)-f(x_i)}{t-x_i}.
$$
The basis change is valid on all-negative Laurent classes. Division coefficients at fixed remainder or quotient index from an input of increasing degree have increasing $x$ degree and eventually kill any given class. Filter by the number $s$ of exterior arguments in the ideal, taking the associated pieces of the dual exterior powers. Off-diagonal terms of the $W$ action can only lower that count on cochains. Each of the $s$ arguments is represented by its own all-negative variable $z$, with action
$$
                 f(z)\partial_z-\sum_i\frac{f(z)-f(x_i)}{z-x_i}.
                                                                    \tag{2}
$$
Antisymmetry in these $s$ slots is retained.

The remaining $m$ directions of $A$ give the cochain Koszul complex of the moments
$$
             \sum_i u_i x_i^j,\qquad 0\le j<m ,
$$
on the all-negative Laurent module. Here is a useful replacement in the total complex, including $W$. Use the augmented Čech complex of the $x_i$ on $\mathbb C[x,u]$, shifted down by $m$. Its only cohomology is the all-negative row in degree zero. Differentiation acts by the quotient rule. Taking the Koszul differential first gives the moment quotient ring, with the determinant dual of the remainder directions. The regular sequence is proved below. The top Koszul degree $m$ cancels the shift. Use the resulting Čech complex itself, before taking cohomology in the positions. This order permits the filtrations below even if the separate local cohomology modules have extensions. These comparisons are compatible with $W$ since the moment pairing intertwines its action. For auxiliary localizations one can take homogeneous cochains on polynomial $W$, allowing all input tuples, since taking products of coefficient spaces is exact. The initial and final fixed-degree weight spaces are finite. All comparisons respect the relative condition by the diagonal $E$ grading.

On the remainder of degree below $m$ the trace of the action on the constant basis $1,t,\ldots,t^{m-1}$ is
$$
         \sum_i f'(x_i)+\sum_{i<j}\frac{f(x_i)-f(x_j)}{x_i-x_j}.
$$
Evaluate the diagonal entries of $(f\phi)'$ in the interpolation basis at distinct $x_i$ and use polynomiality. The determinant dual subtracts this expression in (1). The coefficient of $f'(x_i)$ is now $2+u_i\partial_{u_i}$.

The sums of the $p$ and $q$ exponents are equal by $E$ invariance. Thus weight sixty requires the sum of $q$ exponent minus one to be thirty. Each quotient variable contributes $1+d$, a Witt input contributes zero and each $A$ input contributes $-1$. In the **top Koszul row** the number of $A$ inputs is $m+s$. Consequently
$$
                           \deg_u=30+s.                           \tag{3}
$$
There is no $m=0$ term at this weight, and $m=1$ is impossible since the first moment then sets $u_1=0$.

## Separating the positions

Take lexicographic order $u_1>\cdots>u_m$. Replace the moment generators by
$$
 \sum_{k\ge j} u_k\prod_{i<j}(x_k-x_i),\qquad
                     1\le j\le m .
$$
This is a unit triangular change by the degrees of the polynomials evaluated at $x_k$. The leading terms $u_j D_j$, $D_j=\prod_{i<j}(x_j-x_i)$, form a regular sequence. Each next term is monic in its new variables, even over the preceding quotient. Thus the original sequence is regular and the associated quotient is the quotient by those leading terms. Indeed filter the Koszul complex using these leading monomials for the shifts on its generators. The associated complex is exact except at the quotient, and the filtration is finite at fixed total $u$ degree including the Koszul shifts. The $W$ action on the quotient preserves this filtration by (1).

At $u^\alpha$ with $\sum_i\alpha_i=30+s$ this leaves the ring of positions modulo $D_j$ for $\alpha_j>0$. For each such $j$ take the factors $x_j-x_i$ in increasing $i$. The filtration by successive products has one quotient at $x_j=x_i$, with multiplier $\prod_{k<i}(x_j-x_k)$. This follows by cancelling the preceding monic factors. Perform the procedure in decreasing $j$, so each successive variable being eliminated is free of later relations. The factors are $W$-stable and their multipliers add the corresponding divided differences of $f$ to the action.

Thus each piece has a forest of identifications. An index $j$ with $\alpha_j=0$ is a root and all other indices choose one parent $i<j$. Let $b$ be the number of roots. The ring is polynomial in $b$ positions, with $1\le b<m$. Repeated Čech coordinates can be dropped, since they represent the same open. The only row now has degree $b$ and uses all-negative powers of the independent positions. Including (2), write $r=b+s$ for the total number of positions and denote them by $x_0,\ldots,x_{r-1}$, with a root first and the $s$ additional positions last. The action has the form
$$
   \sum_i \big(f(x_i)\partial_{x_i}+a_i f'(x_i)\big)
        -\sum_{i<j}c_{ij}\frac{f(x_i)-f(x_j)}{x_i-x_j}.             \tag{4}
$$
To compute these integers start each original position with $2+\alpha_i$ and each additional one with zero. Start every original pair and every original-additional pair with one divided difference subtracted. Cancel the pairs $(k,j)$ with $k<i$ when $i$ is the chosen parent of $j$. After identification, a remaining internal pair subtracts one from its block's $a$ and every other remaining pair adds one to the corresponding $c$. For a block of size $n>1$ the number of choices distributing $d$ units of $u$ degree over its $n-1$ nonroots is $\binom{d-1}{n-2}$. These multiplicities are included in the last column of the table.

## Translation and the small Witt calculation

Change the first position to the common center $x_0$ and the others to differences $y_i=x_i-x_0$ for $1\le i<r$. This is a linear change of support coordinates on the all-negative row. The translation acts by $\partial_{x_0}$. Take it first in the $E$-relative Witt complex, filtering by the number of positive Witt arguments. Its action also differentiates the other arguments by translation followed by projection onto the positive fields. The differential is injective and its cokernel has unique representatives with center factor $x_0^{-1}$. Indeed the derivative alone removes all poles of order at least two, and the term on the other arguments preserves pole order, so descending elimination works. The remaining differential is the action on the differences at $x_0=0$. Terms differentiating the center by $f(x_0)$ vanish for $f$ of order at least two. The bracket with the translation gives no translation component for those $f$. There is only one translation row.

Thus with
$$
        q_0=10-m-r,\qquad
        D=\sum_i a_i-\sum_{i<j}c_{ij}-(r-1),
$$
it suffices to test positive Witt degree $q_0$. In particular $m\le9$. The dual coefficient ring is polynomial in the $r-1$ differences. On a chain at total positive Witt weight $k$ use polynomial degree $D-k$, by the Euler condition including the translation. From (4) the dual action of $e_j=t^{j+1}\partial_t$, $j\ge1$, on polynomials is
$$
 \rho_j=
 \sum_{i=1}^{r-1}\left(y_i^{j+1}\partial_{y_i}
                 +(j+1)(1-a_i)y_i^j\right)
 +\sum_{0\le i<k<r} c_{ik}\sum_{\ell=0}^j y_i^\ell y_k^{j-\ell},
                  \qquad y_0=0 .                                 \tag{5}
$$
The last sum expands the divided difference. In the last $s$ variables use strictly increasing exponents and sort the result with exterior signs. These are the alternating coinvariants, exact in characteristic zero.

The remaining matrices are small after eliminating the bracket part first. At $251$ the [calculation](plane-witt.py) checks the positive Witt bracket $[e_i,e_j]=(j-i)e_{i+j}$ in every weight $k\le40$ and degree. Its homology in degree $d$ is one-dimensional at each distinct $k=d(3d\pm1)/2$ and zero elsewhere in range. This is a finite elimination, independent of any assertion in larger weights. The enumeration checks $D\le40$ in every case.

For clarity, let $\partial$ be this bracket boundary with sign $(-1)^{i+j+1}$ for a pair of zero-based positions and the fused entry first. On each boundary choose the primitive from elimination, defining $h$. Complete the splitting by cycles representing homology and by those same primitives, with $h$ zero on both. Let $\pi,\iota$ be projection and inclusion of the homology representatives. The additional boundary $A'$ deletes position $i$ with sign $(-1)^i$ and applies its $\rho$ to the polynomial. The induced matrix is
$$
               \pi A' \sum_{j\ge0}(-hA')^j\iota .
$$
Indeed each substitution of the negative primitive cancels the boundary component at the current Witt weight. The remaining action strictly decreases that weight, so this is finite triangular elimination. The [rank evaluator](plane-witt.cpp) applies the resulting operator words in reverse order after reordering products by the Witt commutator. At $r=1$ no positive coefficient degree exists. For $r>1$ the code checks $D<35$ whenever $q_0\ge4$, so no weight from degree five can enter these ranks.

All matrices before elimination use integer entries. Consequently the dimension differences at $251$ are upper bounds over the rationals. The computation reduces after each action and pivot update. There are at most seven polynomial variables, exponents at most forty, and at most 331 operator words in total. The intermediate scalar actions and rank updates fit signed 32-bit integers. The monomial encoding in base 44 uses signed 64-bit integers. The [transcript](plane-witt.log) gives the two rank sums before multiplicities and the resulting upper bounds after multiplicities.

Run `python3 -IB plane-witt.py | cmp - plane-witt.log` with a C++20 compiler.
