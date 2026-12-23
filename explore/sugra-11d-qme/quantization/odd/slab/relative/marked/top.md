# The highest poles of the marked vector

Work with the [last relative symbol](README.md) at $p=13$, $m=1$, $W=10$. A pure-vector change and transport boundaries give a representative with the following properties in the supported calculation at $Y_0=0$.

* No additional Laurent degree above five occurs.
* At additional degree five there is no term with only three positive jets.

This leaves the two longer lengths at degree five and all lower Laurent degrees. Reduction of the physical quadratic coefficient to relative degree one is still required.

## The translation quotient

First replace the ordinary relative cocycle $K$ by
$$
                       K-\tfrac1{10}D(IK).
$$
The [insertion identities](README.md#the-residual-test-after-pure-vector-changes) give $d(IK)=0$ and $IDI=10 I$. Thus the new $K$ has $IK=0$. This is a change by a closed pure-vector generator. As in the [power-fourteen flow](../../../retained.md#the-first-physical-equation), its induced change of the first physical primitive must be included. Do this before passing to support.

The [punctured calculation](README.md#support-of-the-marked-vector-test) also works for $m=0$, since the base de Rham weight is then $10+5k>0$ for every vertical count $k$. The derivation $I$ extends to the localized cochains by the quotient rule and commutes with the support comparison with the graded sign. Thus after passing to support $IK$ still represents zero. This property is preserved when subtracting boundaries.

Resolve the five components of $Y_0$ by Laurent fractions. The support shift is five. The only Laurent cohomology is the product of five simple poles and their derivatives, with the one-dimensional determinant factor trivial under $SL_5$. Write $r$ for the covector recording derivatives of this product. In one component $r_i^j$ corresponds to $(-1)^j j!/(Y_0^i)^{1+j}$. Multiplication by $Y_0^i$ acts by $-\partial_{r_i}$, differentiation by $r_i$. Let $b$ be total degree in $r$. The comparison is equivariant since linear coordinate changes act on the supported distribution and its derivatives. One can first take absolute Laurent cohomology, then use the relative comparison in the [support calculation](README.md#support-of-the-marked-vector-test). Equivalently the Laurent module retains the linear connection $X_1$, which is omitted on passing to basic cochains.

Count as positive the jets $X_j,Y_j$ of Taylor order $j\ge2$. Filter by the number of positive $X$ slots. The preserving differential adds a translation ghost $X_0$ and the other differential adds a positive ghost. In the translation differential filter further by total positive cost, counting $j-1$ at order $j$. Its cost-preserving part is exterior multiplication by the five components of $-B^{\mathsf T}r$ against the translation ghosts, with $B=Y_1$ traceless. Every other term raises positive cost, since it differentiates a jet of order at least one. The filtrations are finite at these fixed weights. Indeed with $i$ translations the positive cost is $5+i-b$.

The components of $B^{\mathsf T}r$ form a regular sequence in the polynomial ring on $B,r$. For $r\ne0$ the map $B\mapsto B^{\mathsf T}r$ is onto. The locus $r=0$ already has codimension five. Thus the common zero set has codimension five, equal to the number of equations. The Koszul complex has cohomology only at all five translations. The same holds for the translation differential by the cost filtration, also on invariants by exactness of $SL_5$ invariants. Projection to the quotient of the top translation row by translation boundaries is a quasi-isomorphism for the full complex, by the positive-ghost filtration. Indeed the kernel of projection has zero cohomology in the translation differential. A closed cochain need not be concentrated on this row.

On the quotient filter by increasing $b$. At five translations the positive cost is $10-b$. The associated graded coefficients in $B,r$ are
$$
                      \mathbf C[B,r]/(B^{\mathsf T}r).
$$
Here and below $B$ ranges over traceless matrices. Reduction of a factor $B^{\mathsf T}r$ uses a translation boundary whose other terms have lower $b$. The leading differential therefore has inert $B,r$ and is
$$
                   dX=-[X,X]/2,\qquad dY=[Bx,X]-[X,Y] .           \tag{1}
$$
In (1) $X,Y$ consist just of positive jets. All terms involving multiplication by $Y_0$ lower $b$. The four-translation part of a closed lift can contribute to the top row of $IK$ by $IY_0=-X_0$. We include its contribution explicitly.

## The degree bound

Let $n$ count positive $Y$ jets and $l$ all positive jets. There are $m+5+b-n$ copies of $B$. The excess of covectors over vectors is $10$, so the invariant contractions can be written with two five-fold determinants and ordinary pairings. This follows from the invariant tensor theorem for $SL_5$, cancelling pairs of opposite determinants. A chain ending at $r$ and containing $B$ vanishes. Each determinant can receive $r$ at most once. Consequently
$$
                  b\le 2+l,\qquad l\le10-b,\qquad b\le6.
$$
At $b=6$ there are four quadratic jets. At $b=5$ the shortest length is three, with orders $224$ or $233$. In all three cases every positive output pairs with $r$ and each determinant contains $r$.

## Horizontal restriction

At the three indicated profiles take $r=e^5$ in a dual basis and $B=\operatorname{diag}(A,0)$, with $A$ traceless of size four. This detects all the invariant symbols. Indeed the ideal above is reduced. It is a complete intersection smooth at $r\ne0$ and also at $r=0$ with $B$ invertible, hence generically reduced on every component and unmixed. Positive $r$-degree vanishes on the second component. After fixing $r$ the last row of $B$ is zero. A shear removes the last column where $A$ is invertible, a dense open. Every remaining input covector reaches a determinant containing $r$. Thus it suffices to evaluate on fields $f(x_1,x_2,x_3,x_4)\partial_z$, with $z$ the fifth coordinate.

There are three positive ghosts in $K$, and $11$ matrix factors in each target profile. The dimension bound is the multiplicity of the square of the four-dimensional determinant in the product of $\operatorname{Sym}^{11}\mathfrak{sl}_4$ and the four-variable symmetric powers of the indicated orders. Alternate equal-order ghost slots and symmetrize equal-order $Y$ slots. In the [calculation](top.py) the matrix factor uses twelve roots and three zero weights. The Weyl denominator extracts the alternating sum at exponents $(2+i-\pi(i))_{i=1}^4$ over permutations $\pi$. The three upper bounds and certified lower ranks are
$$
\begin{array}{c|r|r|r}
\text{orders}&\text{dimension bound}&\text{incoming linear rank}&
                    \text{independent tests}\\ \hline
2222&80&58&21+1\\
224 &53&53&0\\
233 &72&70&1+1
\end{array}
$$

Each [trial](top.in) specifies the number of positive ghosts, slot orders with ghosts first, eight powers of $A$ on the covector legs, their order in two determinants of four, and powers inside traces (a dash gives the empty product). Restore $r$ in each determinant, $B$ on the indicated legs and $r$ on each positive output. These are actual invariant polynomials with total matrix degree $8$ plus ghost count. Evaluation on diagonal matrices uses the sum of distinct permutations of the coordinate labels inside a monomial, a common nonzero choice of scale on each input. Alternate the ghosts and symmetrize the commuting inputs. The linear part of (1) replaces a commuting input by a ghost with eigenvalue the sum on its horizontal legs. The [two rank replays](top.log) give lower bounds over the rationals. The derivative below uses exact interpolation in matrix degree eleven.

## Four quadratic jets at degree six

Use a closed supported lift of $K$. Subtract boundaries so that its five-translation part has $b\le6$ already before reduction by $B^{\mathsf T}r$. This is possible by the degree bound and lifting the Koszul boundaries of higher $b$ in descending order. At $b=6$ remove the length-three part with orders $223$ in the same way. It is zero modulo the ideal by $b\le2+l$. In the four-translation part there must be four positive ghosts, so its cost $9-b$ forces $b\le5$ even before reduction.

Write $\theta=X_0$, let $T$ be the ordered product of its five components and $T_i$ its exterior derivative in component $i$, so $\theta^j T_i=\delta^j_i T$. At the two top degrees write the terms as $T K_3$ and $T_i J^i$ with the component contraction understood. Here $K_3$ has three positive ghosts and one positive marked jet. The four-translation coefficient $J$ has four positive ghosts. All positive jets are quadratic. Let $d_+$ and $I_+$ be (1) and the insertion on positive jets. Since $dY_0=-B\theta$ and $IY_0=-\theta$, closure and the leading five-translation coefficient of $IK$ give, respectively,
$$
       d_+ K_3+(B^{\mathsf T}r)_i J^i=0,\qquad
              -I_+K_3-r_iJ^i.                                    \tag{2}
$$
The identities precede passage to the ideal. Both minus signs in the second expression follow from the odd degree of $T$ and the sign of $IY_0$.

At $r=e^5$ take $A=\operatorname{diag}(1,1,-1,-1)$ and the four vertical fields with polynomials
$$
                         x_1x_3,\quad x_1x_4,\quad x_2x_3,\quad x_2x_4.
$$
They commute with each other and with $Bx$. Vary the traceless matrix before imposing the ideal,
$$
           B(\epsilon)=\operatorname{diag}(A-\epsilon I_4/4,\epsilon).
$$
Each of these four eigenvalues for the vector bracket is $-3\epsilon/2$. Since $I_+Y_2=X_2$, the first equation of (2) gives $J^5=3I_+K_3/2$ at zero on the four fields. Thus the second expression of (2) is $-5I_+K_3/2$. The supported class of $IK$ is zero. Its leading coefficient at this point vanishes, since in the quotient a primitive has $b\le6$ and (1) evaluates to zero on these commuting resonant inputs. Hence the extra test is $I_+K_3=0$ there.

The $58$ incoming columns satisfy the linear closure and insertion tests, as the eigenvalues vanish at this point. The linear test has rank at least $21$, and adjoining the insertion gives $22$. Thus $58+22=80$ removes degree six by a primitive. Subtract the full boundary of its lift.

## Three positive jets at degree five

The linear term preserves length and the bracket term increases it. At the shortest length, $53$ incoming columns remove $224$. Keep all resulting longer terms. For $233$ the two tests on a closed coefficient are as follows.

First take $A=\operatorname{diag}(-2,-1,1,2)$. Evaluate the four-ghost part of (1) on $x_1x_3\partial_{x_2}$ and the three vertical fields with polynomials $x_1x_4,x_2x_3,x_2^2x_4$. All four fields are resonant, so the length-four coefficient has zero linear contribution. The two nonzero brackets are vertical, with polynomials $x_1x_3^2$ and $2x_1x_2x_3x_4$. The second gives a $224$ term. Thus the $233$ value on $x_1x_4,x_1x_3^2,x_2^2x_4$ is zero.

For the second test let $A(t)=\operatorname{diag}(-1,t,-t,1)$ and write $u=x_2$, $v=x_3$, $w=x_1x_4$. In field arguments below a polynomial denotes that polynomial times $\partial_z$. The derivative at zero on $uv^2,w,wu$ kills incoming linear expressions. Indeed their three eigenvalues are $-t,0,t$. At zero the two possibly contributing marked placements would pair the defining $SL_2$ module in $u,v$ with its symmetric cube, since $w$ is fixed. Such a pairing vanishes.

We now show that this derivative vanishes on every closed lift as well. Put
$$
       E=u\partial_v,\qquad F=v^2\partial_u,\qquad
       H=[E,F]=2uv\partial_u-v^2\partial_v,\qquad P=w\partial_v .
$$
Here $E$ denotes only this linear field in the repeated eigenspace. All inputs below commute with $B(0)x$ for $B(t)=\operatorname{diag}(A(t),0)$. Let $R$ be the derivative at zero of the four-ghost equation in (1). It contains the three-jet bracket derivative and the four-jet value with one input multiplied by its eigenvalue derivative. Let $S$ be the equation with four ghosts and one commuting slot at zero. Only the brackets on the four-jet value survive. Let $L$ be invariance of this value under $E$, evaluated by bracketing $E$ with each argument and adding. A vertical bar precedes a commuting input.

Write $K_3(t)$ now for the length-three coefficient at $b=5$ on this curve. The polynomial bracket gives
$$
\begin{aligned}
 6 K_3'(0)(uv^2,w,wu)={}&-R(H,uv,w,wu)-5R(uv,uv^2,P,w)\\
 &-S(F,uv,u^2,w\mid P)-S(uv,u^2,P,w\mid F)\\
 &-L(F,uv,w\mid wu)+L(uv,P,w\mid v^3)\\
 &-L(v^3,uv,w\mid P)-L(uv,w,wu\mid F)=0 .
\end{aligned}                                                       \tag{3}
$$
For the [integer expansion](derivative.py), number the four ghosts from zero. A pair $i<j$ enters with $(-1)^{i+j}$ and its bracket in first position. Bracketing ghost $i$ with a commuting input enters with $(-1)^{i+1}$, and the eigenvalue derivative in $R$ with $(-1)^i$. Expand (3) before any matrix specialization other than this curve and set the $224$ derivative to zero. Every four-jet value cancels. For the monomial expansion of $H$, extend multilinear coefficients from divergence-free fields to all fields, taking the $224$ extension identically zero. The combined equations only evaluate the original divergence-free inputs.

The two tests vanish on the $70$ incoming columns and have joint rank two on the indicated trial space. Thus $70+2=72$ removes the final length-three profile. Lifting the primitive can change length four and lower Laurent degrees. The support comparison carries these cohomological reductions back to ordinary cochains with the original weight and marked count. It does not assert that the remaining class vanishes.

## Replay

With NumPy and python-flint, from this directory run

~~~sh
(python3 -IB top.py 1009 && python3 -IB top.py 1013 && python3 -IB derivative.py) | cmp - top.log
~~~
