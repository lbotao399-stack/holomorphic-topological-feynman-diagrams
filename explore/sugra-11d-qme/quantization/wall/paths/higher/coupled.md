# The last one-vector term at determinant order ten

At the point, the orthogonal trace kernel in gauge degree twenty-four has no cohomology of spatial type $(11,11,10,10,10)$. This removes the one-vector entry of the integrated degree-twenty-five problem. By the [cycle bounds](cycles.md#the-degree-twenty-five-tests) and the [rectangular calculation](kostant.md#application-at-determinant-order-ten), the remaining terms before the joining map have seven skew doubletons $D$ and either two or three odd-odd singletons $\Theta$. The latter are exterior variables on the five first-jet directions $E$.

## A necessary second equation

In the [mark filtration](../endpoint.md#filtration-by-the-other-paths) these terms have the largest possible number of odd ends at their costs $b=2,3$. At cost $b$ the only way to get $2b$ such ends is $\Theta^b$. The term with one mixed doubleton and $b-1$ copies of $\Theta$ receives a joining from this term by merging an even-even singleton with a $\Theta$. The only other contribution at this level is the diagonal differential on that mixed term. Indeed a merger with the even-even singleton removes one odd end from the marks. The marked distribution with $2b$ ends is unique.

Let $A$ be the leading coefficient, after extracting the top singleton product. Let $\partial_0$ denote the diagonal differential on the traceless columns in the [exterior quotient](low.md). Write $\chi^{i,\alpha}$ for the exterior variable omitting a singleton in spatial direction $i$ and traceless component $\alpha$. The [mixed joining](../frame.md#the-coupled-equation) has the spatial operation
$$
 E\otimes\Lambda^b E \longrightarrow \Lambda^2 E\otimes\Lambda^{b-1}E,\qquad
             v\otimes\theta\longmapsto (v\wedge e_i)\otimes\iota_{e^i}\theta .
$$
Here $e_i,e^i$ are dual bases and the repeated label contracts the identity. Apply the reverse operation sending $(x\wedge y)\otimes t$ to $x\otimes(y\wedge t)-y\otimes(x\wedge t)$. The composition on $v\otimes\theta$ is
$$
     (b-1)v\otimes\theta+e_i\otimes\iota_{e^i}(v\wedge\theta).
$$
Its eigenvalues are $b-1,2b$. Both are nonzero. The joining therefore has an equivariant left inverse on this spatial tensor product. It acts on the mark slots alone and commutes with $\partial_0$.

Apply the left inverse to the mixed equation and select the highest component $\alpha=1$ of its traceless coefficient, in the [frame basis](../frame.md#the-four-independent-columns). Absorb the nonzero joining factor and the overall sign in a cochain $Z$. We obtain two necessary equations
$$
                   \partial_0 A=0,\qquad
              \partial_0 Z+ e_i\chi^{i,1} A=0 .                    \tag{1}
$$
The extra $E$ slot has no symmetry constraints. The exterior degree of $Z$ equals that of $A$, its $D$ degree is six. Since $A$ has invariant colour, $Z$ may be taken highest of weight one by projection.

## The two spatial tests

The required determinant exponent after removing the singleton product is eight. The extra spectator in the point problem has length three. To test (1) it suffices to use the following exterior factors for the **combined** spectator and $\Theta$ slots:
$$
 \begin{array}{c|c|c|l}
 b&m&\text{lengths in the test}&
               \text{required shapes on these factors}\\\hline
 3&2&(2,4)&(2,1,1,1,1),\ (2,2,1,1,0)\\
 2&3&(1,4)&(1,1,1,1,1),\ (2,1,1,1,0)
 \end{array}
$$
These shapes are complements to the remaining spatial types of the [rectangular test](kostant.md#application-at-determinant-order-ten). They occur by the vertical Pieri rule, once each. After the left inverse the operations in (1) are the identity on these spectator slots. Splitting into irreducibles or realizing the same shape on different exterior factors thus does not change the test.

## Ranks

Use the four-column frame. Count weight-zero coefficients for $A$ and weight-one coefficients for $Z$. Impose the stabilizer equations, colour raising and (1) simultaneously. In all four spaces the [frame slack](../frame.md#the-four-independent-columns) is one. For the incoming differential it is zero. Thus every incoming frame monomial extends to a polynomial. The [integer matrices](coupled.cpp) give injectivity of that differential on the entire indicated weight in each case. Subtraction of the next higher weight therefore gives a lower bound on the dimension of the highest boundaries.

| $m$ | Slot | Incoming weight dimension | Next weight | Highest boundaries | Width of test |
|---:|---|---:|---:|---:|---:|
| 2 | $A$ | 1682 | 1574 | 108 | 57324 |
| 2 | $Z$ | 1138 | 910 | 228 | 62974 |
| 3 | $A$ | 1620 | 1528 | 92 | 47220 |
| 3 | $Z$ | 1100 | 900 | 200 | 46490 |

Each boundary in $Z$ gives a solution with $A=0$. Each boundary $A=\partial_0 B$ gives a solution with $Z=e_i\chi^{i,1}B$ by the exterior sign. These subspaces are independent by projection to $A$. The two joint tests give
$$
 \begin{aligned}
 57324+62974-119962 &=108+228,\\
 47220+46490-93418 &=92+200 .
 \end{aligned}
$$
Thus every possible leading coefficient $A$ is a boundary. Subtract its full boundary and continue through the later mark terms, whose diagonal cohomologies vanish by the rectangular and low-degree tests. This proves the assertion.

## Replay

The [implementation](coupled.cpp) enumerates the exterior holes, symmetric doubletons and labelled exterior words. Its frame replacement, stabilizer, raising and diagonal differential use the [same operations](../frame.py) as at order nine. The new mixed column is exterior multiplication followed by the indicated extra spatial label. The row key stores the twelve independent exterior bits, five five-bit exterior masks, and the ten doubleton multiplicities as ten separators in at most 21 places. The remaining bits distinguish the stabilizer equations.

Sparse elimination can postpone a row once an intermediate length bound is exceeded. Back substitution expresses the pivots in terms of the remaining coordinates, and the postponed equations are then tested on these coordinates. Each pivot is counted once. The modular products in the accumulation loop are reduced after at most 500 additions of at most $1008^2$ to a reduced entry. The [receipt](coupled.log) uses both 1009 and 997. Each modular rank is a lower bound over the rationals. The boundary counts give the opposite bound over characteristic zero.
~~~sh
bash coupled.sh | cmp - coupled.log
~~~
