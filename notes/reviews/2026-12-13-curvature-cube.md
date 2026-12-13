# Third curvature pairing by dual interpolation

I obtain **$+3\,483\,648$** on the balanced 60-term cycle, and its prescribed multiple on the 77-term cycle. I used no coefficients of the second-order primitive. In fact all four separate insertion sums are determined by evaluations of its current differential alone. The full equation and the divergence condition are needed to realize the test on a genuine admissible primitive, as in [the construction](../../explore/sugra-11d-qme/curvature-coupling/third-order/README.md).

## Current and master-equation signs

The [ordered action](../../explore/sugra-11d-qme/code/flows.py) uses the interaction
$$
 (1-\nu)^{-1}\mu^a\mu^b\partial_a\gamma_b
 +\frac g6\epsilon^{abcde}\gamma_a\partial_b\gamma_c\partial_d\gamma_e .
$$
The positive cubic sign agrees with [Raghavendran, Saberi and Williams, §1.3](https://arxiv.org/pdf/2111.03049#page=11). With the action on the left, varying the first term in $\gamma_b$ gives $-\partial_a((1-\nu)^{-1}\mu^a\mu^b)$. On strict fields this is $Q_0 X^b=-X^a\partial_a X^b$. Each of the three variations of the cubic gives the same sign, supplying $g/2$. This fixes the vector convention by the classical action itself.

Vary the unit fourth Chern vertex on the one-potential input. For the four momentum covectors $p_i$ and transverse polarizations $u_i$, its vector $j$ paired with a covector $c$ is
$$
 c(j)=\det(c,p_1,p_2,p_3,p_4)\det(p_i(u_j)).
$$
Putting $c$ first moves it by four places. This coefficient is obtained by polarizing four distinct rank-one endomorphisms in the fourth elementary symmetric polynomial. There is no further factorial. In particular the output momentum $\sum p_i$ kills $j$.

For a six-vector alternating current $P$, the anticommutator of the tree derivation and the derivation with vector value $P$ gives
$$
 Q_0P+X\cdot\partial P-P\cdot\partial X .
$$
For the second summand the odd derivation crosses the odd $X$ in $-X\cdot\partial X$, reversing the minus sign. In polarizing $Q_0P$ on a pair at positions $i<j$ starting at zero, move the pair to the front, with sign $(-1)^{i+j-1}$. Inserting the negative vector bracket from $Q_0$ gives $(-1)^{i+j}$. Moving one vector to the front in the other two terms gives $(-1)^i$. Thus the entire expression is exactly the current differential $dP$ of the construction.

Write $\circ$ for the signed sum over all subsets moved to the front, with the inner output placed first in the outer current. The square of the odd derivation of the leading curvature vertex has vector value $j\circ j$, including every possible insertion. This square represents the **half** self-bracket. Therefore the second-order vector correction is $-P$ with $dP=j\circ j$. The mixed bracket at the next order gives
$$
 -(P\circ j+j\circ P).
$$
In the square of a sum of derivations both ordered terms occur once. The mixed term in the action equation has the same multiplicity by the graded Jacobi identity. Reversing both Hamiltonian sign conventions changes the conversion from action to vector and the sign in the second-order primitive together, leaving this mixed action unchanged.

On strict restriction the scalar derivative vanishes for the two chosen one-potential representatives, and the vector derivatives of the divergence corrections are gradients. Pairing these gradients with the opposite potential derivative vanishes by divergence freedom. The [second-order audit](2026-12-13-curvature-square.md) confirms existence in the completed theory. The [degree-seven vanishing](../../explore/sugra-11d-qme/curvature-coupling/weight-two/README.md) lets one use the chosen current and zero scalar at this weight by adding a tree boundary. Bracketing that change with the closed curvature vertex again gives a tree boundary. This comparison is only needed in weight one.

## Determining a functional without solving for a primitive

The [independent evaluator](2026-12-13-curvature-cube.cpp) uses the [original invariant candidates](../../explore/sugra-11d-qme/curvature-coupling/weight-two/orbits.py). It alternates each column over all $6!$ assignments, retaining stabilizer multiplicities. The input determinants are computed by summing all permutations. The six vector contractions and determinant factors are accumulated using signed 128-bit products, with bounds and a check before conversion to 64-bit output. The [Python calculation](2026-12-13-curvature-cube.py) uses arbitrary-precision integer or rational arithmetic and separate determinant formulas for $j$. It neither imports the third-order solver nor reads its result.

The 368 candidate columns have rank 164 on 185 new six-vector probes modulo 65537. This attains the independent character bound in [the original table](../../explore/sugra-11d-qme/curvature-coupling/weight-two/ranks.json). Construct a matrix $M$ by taking 164 seven-vector probes of the differential of these same columns. For each probe make a separate entry of $b$ by evaluating $j\circ j$ on its seven waves. No divergence equation enters this matrix. A 140 by 140 submatrix on rows $I$ and columns $T$ has determinant $18013$ modulo 65537.

On the two physical fixtures independently assemble four rows $L$, one per cycle and per insertion order. The six-current is a variable column in these rows. For a six-current inserted into $j$, use the unrestricted determinant polynomial in its inserted vector. This specifies a linear extension to the full test space, agreeing with the geometric current on transverse inputs. Compute
$$
 B=L_{:,T}(M_{I,T})^{-1},\qquad B M_{I,:}=L.
$$
The second identity is verified over the rationals in **all $4\cdot368=1472$ entries**. The character bound and the probe rank make this an identity of functionals on the full relative current space. Thus each pairing on a solution is $B b_I$, even when the solution is unspecified.

The script rebuilds both wave lists from the integer weights. The degree in the two planar $dx$ momenta adds to three by the determinant exponent, after counting one $dx$ test and one upper $x$ index. The $dy$ momentum has degree five because of the two upper $y$ indices. The first vector has at least two derivatives, so the marked planar scale $a$ has degree at most one. Its coefficient is obtained by evaluating at $a=1,-1$ and dividing the difference by two. Removing the constant of the marked transverse function makes no change because a linear third field is killed. The reported functionals include this division. On the balanced fixture they give
$$
 -128,\qquad \frac{928}{5}.
$$
The original planar cycle times its Taylor factors is $-7\cdot3!\,6!\,2!=-60480$. Combining it with the minus sign of the mixed bracket gives
$$
 (-60480)\left(128-\frac{928}{5}\right)=3\,483\,648.
$$
The two other raw entries are given in the [receipt](2026-12-13-curvature-cube.json). Their normalized sum divided by this value agrees with the existing [integer change of cycle](../../explore/sugra-11d-qme/collaboration/current_complex/mixed_six_conserving.py).


## Conditional physical normalization

I checked [Haupt, Lukas and Stelle (2.2), (2.9)–(2.11)](https://arxiv.org/pdf/0810.2685#page=7) with the same orientation for both terms. Moving the three-form across two four-forms has positive sign. With the common factor $1/(2\kappa_{11}^2)$ stripped off, the coefficient of $C\wedge dC\wedge dC$ is $-1/6$ and the coefficient of $C\wedge X_8$ is $-(2\pi)^4\beta$.

In the [Walker calculation](../../explore/sugra-11d-qme/curvature-coupling/walker/README.md), the two nonzero diagonal curvature blocks contribute equal even traces. Write $B$ here for the mixed curvature matrix there. It is trace free. Substitution into the two Pontryagin forms gives
$$
 C\wedge X_8
 =C\wedge\frac{2\operatorname{tr}B^4-(\operatorname{tr}B^2)^2}{192(2\pi)^4}
 =-\frac{C\wedge e_4(B)}{24(2\pi)^4}.
$$
The four signs from $X^i=-h^{ij}dy_j$ cancel, and separating the holomorphic factors in the five mixed blocks gives $(-1)^{10}=1$. Thus the physical coefficient of the unit curvature symbol is $+\beta/24$. For the cubic the three two-leg blocks each move past holomorphic legs with positive sign. The agreement uses the complementary two-leg assignments of the [cubic test](../../explore/sugra-11d-qme/curvature-coupling/walker/calibration.md), since three copies of the real-leg component alone give zero.

Let the common three-form conversion be $C=a\gamma$ on the two tests and the physical exponential $\exp(\sigma S_{11})$. With the [source convention](../../explore/sugra-11d-qme/collaboration/current_complex/mixed_integration/README.md) $\exp(I/\hbar)$ and assuming no other transferred terms affect these two coefficients, the matching gives
$$
 g=-\frac{\sigma\hbar a^3}{2\kappa_{11}^2},\qquad
 \lambda=\frac{\sigma\hbar a\beta}{48\kappa_{11}^2},\qquad
 \frac{\lambda^3}{g\hbar^2}=
 -\frac{\sigma^2\beta^3}{4\kappa_{11}^4\,24^3}
 =-\frac{\sigma^2}{1024\pi^{10}\,24^3}.
$$
The five rational graph coefficients in the [unrooted cycle](../../explore/sugra-11d-qme/collaboration/current_complex/README.md#nonzero-integrated-order-g-obstruction-on-the-three-plus-six-cycle) sum to 1008. Therefore, stripping $g\hbar^2/\pi^{10}$ from the combined value gives
$$
 -\frac{1008}{4096}-\frac{\sigma^2\,3\,483\,648}{1024\cdot24^3}
 =-\frac{63}{256}(1+\sigma^2).
$$
The oscillatory phase cancels exactly. The real exponential with the same action signs gives $-63/128$. This check is conditional on the [transfer and antifield assumptions](2026-12-13-walker.md), and tests a specific cohomological pairing. It leaves the full interacting transfer and the other possible obstruction classes open.

## Replay

Use Python with python-flint and a C++17 compiler with signed 128-bit integers from the repository root. The final two commands also replay the two independent Walker controls in their own directory.

~~~sh
g++ -std=c++17 -O3 -ftrapv notes/reviews/2026-12-13-curvature-cube.cpp -o /tmp/curvature-cube-check
python3 -B notes/reviews/2026-12-13-curvature-cube.py /tmp/curvature-cube-check | cmp - notes/reviews/2026-12-13-curvature-cube.json
cd explore/sugra-11d-qme/curvature-coupling/walker
python3 -B curvature.py | cmp - curvature.json
python3 -B calibration.py | cmp - calibration.json
~~~
