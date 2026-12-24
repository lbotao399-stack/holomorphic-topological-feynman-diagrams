# Detection in degree eleven

Use the [one-position map](../plane-witt-mark.md) and [two-position exchange](../plane-witt-pair.md) on the [remaining systems](README.md#remaining-finite-terms). They restrict one additional transverse argument to second-coordinate degree two. In the dual chain calculation the marked source has one more tail, one mark, positive Witt degree $q_0-1$ and parameter $D-m+1$. A surjection on homology detects the unmarked cochain term under the first differential increasing the transverse count.

The [rank calculation](check.log) first takes the rational minimal positive Witt resolution, clears denominators column by column and reduces modulo 251. The two ranks give lower bounds in characteristic zero. The transcript lists only the unmarked terms with a positive dimension bound. They have three treatments below.

## Euler contraction at one block

Use the [Euler insertion identity](../plane-ten/cap.md), writing $\mathfrak w$ for the positive Witt algebra, $V$ for a tail with slope one and shift $m$, and $M$ for the mark with slope $-2$ and shift zero. For $N=\bigwedge^sV$, realize $e_i$ by $x^{i-1}$ in $\mathfrak w_{\rm ad}$, with grading $i$. Let $I\subseteq\mathfrak w_{\rm ad}\otimes N$ consist of multiples of $\prod_{j=1}^s(x-y_j)$ in the polynomials alternating in the tail variables $y_j$. At $s=0$ take $I=\mathfrak w_{\rm ad}$.

The contraction there gives the required class in degree $q_0-1$ with coefficients in $I$. For $s>1$ it uses the vanishing of the pole quotient in degree $q_0$, with $s-1$ alternating tails of shift $m+1$ at $D-s+1$. This is the pole test in the transcript. At $s=1$ the correction on the tail of exponent $a$ has coefficient $a/(a+m+1)$, so there is no pole. After insertion the multiple of the original class is $D$ at $s=0,1$ and $D+s(m+1)$ otherwise. These formulas use only the tail shift $m$ and apply equally at $m=3$.

The marked coefficient map on a mark of exponent $a$ and selected tail of exponent $j$ supplies $e_{a+j+m-1}$. Alternating over the tails, its image is $x^{m-2}I$ by the determinant argument in the Euler calculation. Thus $m=3$ requires one further lift. Divide by $\prod_j(x-y_j)$ and set $x=0$ in $I/xI$. Each factor contributes a divided difference to the action, giving $s$ alternating tails with shift $m+1$ at $D-s-1$. The subtraction of one accounts for the grading of $e_1$. The origin test gives zero homology in degree $q_0-1$ of this quotient, also at $s=0$. The long exact sequence lifts the class to $xI$.

For both $m=2,3$ the kernel of the marked coefficient map is the multiple of $\prod_{j=1}^{s+1}(x-y_j)$ with $x$ now the mark. After division its slopes are $-2,1,\ldots,1$, its shifts $s+1,m+1,\ldots,m+1$, its mark-to-tail cross coefficients one, and its parameter $D-m-s$. The kernel test gives zero in degree $q_0-2$. This lifts through the coefficient map and proves detection for every one-block row labeled insertion.

## A pair and a singleton without tails

Here $m=3$, $q_0=5$ and $D=42,44,46,48$. The singleton of slope $-1$ and shift 2 identifies with $\mathfrak w_{\rm ad}$ by $x^h\mapsto e_{h+1}$. Its chain weight is therefore $D+1$ after including the Witt wedge.

For a coefficient module $N$ write $C_i(N)$ for its Witt chains. Use the Euler cap $c$ which deletes a wedge letter $e_j$ in zero-based position $r$ and supplies it as the first adjoint coefficient with sign and multiplier $(-1)^r j$. Let $h$ insert the first adjoint coefficient at the front of the wedge. Write $\tau$ for exchange of the two adjoint coefficients, and $\kappa:C_i(\mathfrak w_{\rm ad})\to C_{i+1}(\mathbb C)$ for inserting the sole coefficient at the front. The cap and $\kappa$ anticommute with the chain differential. For $h$ the anticommutator is the adjoint action, zero on the symmetric square. On chains of weight $D+1$,
$$
 h(1+\tau)c=(D+1)\,\mathrm{id}-c\kappa .
$$
Indeed for wedge weight $k$ and coefficient $e_i$, $hc$ contributes $k$ and $c\kappa$ contributes $i\,\mathrm{id}-h\tau c$, with $k+i=D+1$. The degree-six trivial group occurs only at weights 51 and 57. Thus $\kappa$ induces zero here and insertion from the symmetric square is onto in homology.

Represent the two coefficients by $z^{j-1}x^{i-1}$ for $e_j\otimes e_i$. The diagonal quotient of their symmetric square by the kernel of evaluation $z=x$ has slope $-2$, shift 4 and parameter $D-1$. Its degree-four homology vanishes by the diagonal test. Thus it suffices to lift from the symmetric polynomials vanishing on the diagonal, exactly $(z-x)$ times the alternating polynomials.

In the marked source let $x$ be the singleton, $z$ the mark and $y$ the sole tail. Their slopes are $(-1,-2,1)$ and their shifts $(3,0,3)$, with only $c_{xy}=1$ away from the center. The [exchange formula](../plane-witt-pair.md#the-two-independent-positions), after removing the factor $z^2$ of the inserted vector field, sends
$$
 x^h z^l y^j\longmapsto
 (z-x)\big(z^{l+j}x^h-z^h x^{l+j}\big).
$$
First evaluate $y=z$. The resulting two variables have equal slope $-1$, equal shift 3 and cross coefficient one. Projection onto their alternating part splits equivariantly by exchange. Multiplication by $z-x$ identifies this alternating part with the symmetric kernel above, since differentiation of the factor supplies the divided difference. The evaluation kernel is divisible by $z-y$. After division its shifts are $(3,1,4)$, cross coefficients $c_{xy}=c_{zy}=1$ and parameter $D-3$. Its degree-three homology vanishes by the pair-kernel test. This proves the needed lift through evaluation, hence through the full exchange map.

## Six direct tests

At the following six one-block terms the pole quotient need not vanish. The [direct replay](direct.py) verifies the positive Witt bracket contraction at 251 through weight 50 and degrees zero through five. This range suffices because the unmarked bracket weight is at most $D-\binom s2$ and the marked weight at most $D-1-\binom{s+1}2$.
$$
\begin{array}{cc|cc|rrrr}
 T&s&q_0&D&\dim&\text{in}&\text{out}&\text{marked gain}\\ \hline
40&4&3&35&119&14&101&4\\
42&4&3&37&158&24&129&5\\
44&4&3&39&204&38&161&5\\
48&2&5&47&10&0&9&1\\
50&2&5&49&12&0&10&2\\
52&2&5&51&14&0&11&3
\end{array}
$$
The [cycle selector](../plane-witt-pair.cpp) uses transferred columns only through degree four. The Python calculation lifts each candidate and verifies its entire Chevalley–Eilenberg boundary before and after insertion. Projection modulo incoming boundaries gives the [displayed gains](direct.log). For $q_0=5$ no incoming rank is needed. The contributions at degree five use the checked degree-five bracket homology.

In these six cases the same modular transfer gives zero preceding marked homology in degree $q_0-2$ by the two adjacent ranks. The marked cochain map with target shifted to the same degree therefore has zero preceding cone cohomology. The original cone has integer matrices, so characteristic zero gives the same vanishing and hence the claimed injection.

## Detection through the filtrations

A primitive of the marked image would have ordinary degree eleven. For each detection above the [preceding tests](finite.py) give vanishing at all larger marked tail counts and all active degrees there. At exactly $s+1$ tails they give vanishing at the same or larger active degree, including all internal orders. The active degree one piece there is unnecessary for a two-position term. This excludes hidden primitives by the [marked filtration argument](../plane-witt-pair.md#detection-and-ranks). For the one-position block the map acts on every copy by the same scalar calculation because it is the identity on the moment multiplicity space.

The finite tests with at least four variables can use the [same clipping](common.py) as the uniform minors. Increasing the cross coefficient to the center by $D-K$ shifts only the first variable, exactly implementing multiplication by its $(D-K)$th power on the subcomplex. The quotient tests leave the other shifts unchanged. The rational calculation uses the fixed bounds for pure tails in these quotients. The six modular tests check every such quotient directly. In the [rank driver](ranks.cpp) the radix is 88, the exponents are below 88 and there are at most seven variables. The scalar multiplying a residue is bounded in absolute value by $87+58\cdot150+7\cdot87$. Reduction after each accumulation, fewer than 5000 transferred terms per column and the pivot updates all fit signed 32-bit integers. The monomial code fits signed 64-bit integers.

## The remaining incoming ranks

Let $C_m$ denote the associated cochain layer with $m$ transverse arguments, including its degree shift. Only $m=3$ has a remaining upper bound on the kernel of the first transverse differential. The [degree-ten sources](../plane-ten/) in $C_2$ have the following dimensions after bracket contraction. At the first three weights the two adjacent ranks give zero homology in every degree except four. At the last two weights only one slot occurs.
$$
\begin{array}{c|cc|l|rr}
 T&s&D&(N_0,\ldots,N_5)\ \text{or}\ (N_0,\ldots,N_6)&
 \dim H^{10}(C_2)\ \ge &\dim\ker|_{H^{11}(C_3)}\ \le \\ \hline
40&2&39&(20,38,33,26,16,2)&3&3\\
42&2&41&(21,40,35,28,18,4)&2&2\\
44&2&43&(22,42,37,30,20,6)&1&1\\
48&0&51&(0,0,0,0,0,0,1)&1&1\\
54&0&57&(0,0,0,0,0,0,1)&1&1
\end{array}
$$
Thus Euler characteristic gives the indicated rational dimensions of the source pieces. Degree nine in $C_2$ vanishes by the [degree-nine bounds](../plane-nine/). No degree-eleven term in $C_2$ with at most the indicated number of tails occurs at these weights, by the ordinary tests and the scalar weights. Hence these classes lift independently. The [degree-ten marked maps](../plane-ten/cap.md) detect their images, giving the same lower bounds on the incoming ranks. Since the composite of consecutive first differentials is zero, the degree-eleven row is exact.
