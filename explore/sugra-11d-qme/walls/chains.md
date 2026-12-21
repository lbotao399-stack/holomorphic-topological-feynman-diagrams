# Exact interval response and termination

Keep terms of degree four in the gauge field in [the strict slab](slab.md), at $\bar X=0$. Denote by $K$ the map $Y\mapsto (b\wedge\partial Y)^\sharp$ and by $B$ the map $X\mapsto b_{ab}X^b$ with free index $a$. Both multiply by the odd two-form coefficient on the left. Write $T=gBK$ on potentials modulo exact forms. Use the common volume in pairings of vectors and potentials.

Varying the two profiles at fixed $C$ and fixed mean of the vector gives
$$
 \begin{aligned}
   \dot X&=-gKY,\qquad \dot Y=-\rho(j_1+j_2)-BX,\\
   Y(0)&=\rho j_1,\qquad Y(1)=-\rho j_2 .
 \end{aligned}
$$
For the second equation the left derivative in $X^a$ passes through $b_{ab}$. The zero-mean constraint adds a constant to $\dot Y$, determined by the endpoints since $BX$ has mean zero. Thus $\ddot Y=TY$. No inverse differential operator on the fivefold is needed.

## Coefficients

Write $j_P=j_1+j_2$, $j_R=j_1-j_2$. In the formula below $z^2$ acts by $T$. Both ratios are evaluated as **even formal series** in $z$ after cancelling any shared power. The unique solution, obtained coefficient by coefficient with homogeneous Dirichlet data above the initial order, is
$$
 Y(t)=\frac{\rho}{2}
 \left[
   \frac{\cosh((t-1/2)z)}{\cosh(z/2)}j_R
  -\frac{\sinh((t-1/2)z)}{\sinh(z/2)}j_P
 \right].
$$
The vector has endpoint values
$$
 X(0)=g\int_0^1(1-t)KY(t)\,dt,\qquad
 X(1)=-g\int_0^1tKY(t)\,dt .
$$
By homogeneity the stationary action $W$ quadratic in the currents, before division by $\rho$, is half the source term $\rho\int(j_1(X(0))+j_2(X(1)))\Omega$. Indeed, scale both sources together and differentiate their stationary value. Reflection about $1/2$ kills the two off-diagonal integrals. The remaining factors are
$$
\begin{aligned}
 f_R(T)&=\int_0^1\frac{\cosh((t-1/2)z)}{\cosh(z/2)}dt
            =\frac{2\tanh(z/2)}z ,\\
 f_P(T)&=\int_0^1\frac{(2t-1)\sinh((t-1/2)z)}{\sinh(z/2)}dt
            =\frac{2\coth(z/2)}z-\frac4{z^2}.
\end{aligned}
$$
Consequently
$$
 \boxed{\displaystyle W=\frac{g\rho^2}{8}\int
 \left[j_P(K f_P(T)j_P)+j_R(K f_R(T)j_R)\right]\Omega .}
$$
The paired operator $KT^m$ is symmetric on even potentials. For $K$ this follows by parts since $\partial b=0$. Between two such vectors the inserted $B$ gives the same pairing in either order by antisymmetry of $b$ and odd parity of the vectors. Moving each successive factor this way proves the assertion.

Let $B_k$ be the Bernoulli numbers from $z/(e^z-1)$. Expanding the hyperbolic functions, using $\tanh x=2\coth(2x)-\coth x$, gives
$$
 [T^m]\, (f_P,f_R)=\frac{4B_{2m+2}}{(2m+2)!}
                  \left(1,2^{2m+2}-1\right).
$$
At $m=0$ this is $(1/3,1)$. At $m=1$ it is $(-1/180,-1/12)$, with
$$
 \int j(KTj)\Omega=-g\int b(Kj,Kj)\Omega
$$
because the odd vector coefficients interchange. This gives the [positive three-trivector coefficient](slab.md#two-additional-trivectors). The [profile replay](transfer.py) computes the kinetic, two cubic and endpoint terms separately by repeated polynomial integration.

## Why the last nonzero term has seventeen trivectors

For any one-form $j$ consider $K(BK)^m j$. There are $2m+1$ copies of $b$ and at most $m$ derivatives after the first two-form $\partial j$. At least $m+1$ copies of the undifferentiated odd $b$ therefore occur. There are only ten independent entries, so $m\ge10$ is zero even before integration.

At $m=9$ every derivative must hit a different undifferentiated $b$. The vector is linear in $\partial j$ with no derivative on it. Its divergence is zero since its dual form is a wedge of closed forms. In the term with two derivatives of $j$, vanishing of the divergence says that the coefficient of $\partial_k j_l$ in vector component $i$ is skew in $i,k$. It was already skew in $k,l$. Hence it is totally antisymmetric. Equivalently the output four-form is $\alpha\wedge\partial j$ for some two-form $\alpha$ independent of $j$. The remaining divergence identity forces $\partial\alpha=0$ by varying the constant two-form $\partial j$.

Write $\alpha$ as the ordered product of all ten odd entries of $b$ times a two-form $\alpha_0$ of degree nine in their first derivatives. In $\partial\alpha$ collect terms missing exactly one of the ten entries. For every component pair $i<j$,
$$
                      \partial b_{ij}\wedge\alpha_0=0 .
$$
Use the four pairs $(1,j)$ with $j=2,3,4,5$. The four sets of five odd variables $\partial_k b_{1j}$ are jointly independent. For example arbitrary functions $b_{1j}$ can be realized by potentials with first component zero by integrating in coordinate one.

Fix one of these sets. On the exterior algebra of its five variables and the five coordinate one-forms, multiplication by $\partial b_{1j}$ is exterior multiplication by a nondegenerate symplectic form, up to the common sign from separating the two exterior gradings. If $r$ variables from the set occur, the total degree there is $r+2$. Multiplication is injective below degree five. Indeed the commutator of contraction by the inverse pairs with multiplication acts by $5-(r+2)$, as seen on each of the five independent pairs. In the monomial orthonormal basis contraction is the adjoint, so a kernel vector below degree five has norm zero. Thus $r\ge3$ for each of the four disjoint sets, requiring at least twelve variables. There are only nine. This proves
$$
                         K(BK)^9=0 .
$$
The argument is local and uses the closedness constraint on $b$ throughout. It also applies when the gauge current is specialized after the identity.

## Sharp tests and the exceptional Lie superalgebra

[chain.cpp](chain.cpp) evaluates the alternating tensor using the [two elementary operations](operators.hpp). For a mode of momentum $q_i$ and covector $v_i$ take $b_i=q_i\wedge v_i$. The coefficient on a subset of modes is accumulated by placing the new mode on the left, with its exterior sign. Each derivative takes the momentum of the current plus those of the already used modes. Thus the calculation sums all permutations, including the derivatives on earlier insertions. The arithmetic reduces exact integers modulo $1\,000\,003$. With the bounded input rows in the program all momenta have components bounded by $180$, each exterior two-by-two minor of a fixed mode by $162$ and each intermediate differentiated row by $360\cdot1\,000\,003$. Products are accumulated in signed 64-bit integers before reduction.

For $m=8$ on the [seventeen modes](chain.log) the output vector has first component $780374$ modulo this prime. Pair with the first coordinate covector at the opposite total momentum. The transposed evaluation agrees, as it does for every $m=0,\ldots,8$. Any pair consisting of momentum $p$ and current covector $j$ comes from two gauge waves of momenta $p/2-j,p/2+j$ and a repeated unit Cartan colour. Choose a second orthogonal colour for the other pair. The two placements add. Both the same-end and opposite-end combinations are nonzero since $1\pm(2^{2m+2}-1)$ never vanishes. This proves sharpness after integration and on actual gauge inputs.

In [the strict symmetry algebra $E(5|10)$](https://arxiv.org/pdf/2111.03049#page=15) bracket with a two-form maps a closed two-form to the volume dual of their wedge and a divergence-free vector to the negative Lie derivative of that two-form. With ordinary ungraded test inputs, alternating the inserted two-forms gives the same products of $K$ and $\partial B$ up to the common sign from the vector steps. Hence nineteen alternating insertions kill every form input. Eighteen can give a nonzero form, with component $12$ equal up to sign to $462813$ in the replay. On a vector input one more insertion is possible. The test vector has components $(p_2,-p_1,0,0,0)$ in the momentum frame of the program. Nineteen insertions give component $12$ equal up to sign to $656428$. Twenty vanish for every input by the form identity after the first step. This concerns the binary brackets of the strict algebra.
