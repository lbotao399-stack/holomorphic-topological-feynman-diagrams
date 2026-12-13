# Splitting the innermost marked pair on either end

Use the [nested chain](arms.md). At any end of positive depth,
the two inputs may lie on different parallel paths instead of the
same path. Let $\sigma_L,\sigma_R$ be one for a split and zero
otherwise. At a split, replace the final direct edge and the final
three-edge path by
$$
 a\longrightarrow X_i\longrightarrow b,\qquad
 a\longrightarrow X_{i+1}\longrightarrow b
$$
with lengths $x_1,x_2$ and $y_1,y_2$ respectively. Here $a,b$ are
the final new pair and $i=0$ or $2$. Keep the vertex order.
The six edges at this layer are the incoming lead, both $x$ edges,
the outgoing lead, then both $y$ edges.

Set $X=x_1+x_2$, $Y=y_1+y_2$, $S=X+Y$ and
$L=x_1y_2-x_2y_1$. In the length products $T_L,T_R$ replace
the final direct length times the marked middle length by $L$
at every split. Then the full geometric density is
$$
 \boxed{\displaystyle
 (-1)^{h(s+1)+(h+1)(\sigma_L+\sigma_R)}
 \frac{(2h+1)!!\,(\delta\epsilon)^{h+1}}{2^{h+1}}
 \frac{(T_L T_R\prod_i L_i)^h}{U^{h+7/2}} .}
$$
Here $L_i$ still denotes the determinant of square $i$.
Both the source brackets and denominator use the actual split graph.

The first nonzero order in the currents is
$$
 \begin{cases}
 0 & h\ \text{even},\\
 1 & h\ \text{odd and at most one split},\\
 2 & h\ \text{odd and both ends split}.
 \end{cases}
$$
For even $h$ each split multiplies the bare coefficient by $-2/3$.
For every split choice the span over all lengths of current words
has the same $s+1$ independent powers of $\pi$ as the unsplit chain
at generic rational sources. The statements concern the geometric
integrals before colour and permutations.

## Local metric calculation

Write $p,p'$ for the two sources on this side, $P=p+p'$,
$\delta=[p,p']$ locally. Denote by $W$ the entering lead current
and $R$ the current on the first $y$ edge. These replace the final
two current variables of [the nested proof](arms.md). Let
$\alpha=[W,P]$, $\beta=[R,P]$. The second voltage equation is
$$
 X(W-R)+x_2p=YR+y_2p'.
$$
When taking the local contribution, set earlier direct and external
square lengths to zero, as in the kernel decomposition. If $u$ is
the sum of the two leads, taking the first voltage equation against
$P$ gives $u\alpha+X(\alpha-\beta)+\delta x_2=0$.
Thus
$$
 \begin{aligned}
 M_{\rm local}
  &=\begin{pmatrix}X+u&-X\\-X&S\end{pmatrix},\\
 \alpha(X+u)&=X(\beta+[W,p'])-S[R,p'],\qquad
 \det M_{\rm local}=\delta L/\alpha .
 \end{aligned}
$$
For the determinant use $S\beta-X\alpha=\delta(x_2+y_2)$.
Let $z_1,z_2$ be the roots of
$\alpha z^2-(\beta+[W,p'])z+[R,p']=0$ and $\Delta=z_2-z_1$.
The two columns are $E_R-z_jE_W$, with coefficients $\xi_j$
specified by $\sum_j\xi_j=S$, $\sum_j z_j\xi_j=X$. Their product
is $\delta L/(\alpha\Delta^2)$.

The block determinant of the four voltage rows followed by
$dS,dX$ on the six listed edges is $-\alpha\delta$.
Indeed the leads give $\alpha$ and the two differences of successive
path columns in the $R$ rows give $-p,p'$. Replacing $dS,dX$ by
$d\xi_1,d\xi_2$ divides by $\Delta$. The unsplit block determinant
is $-\beta\delta$. In the cofactor list every entry outside this
pair acquires $\Delta$ because the two-column minor changes from
one to $\Delta$. The old pair $c/\alpha,c/\beta$ becomes
$c/\alpha,-c/\alpha$ by the null equation. Thus the change in
$J_*\prod\eta$ is
$$
 \frac{\alpha}{\beta\Delta}
 \left(-\frac{\beta}{\alpha}\right)\Delta^{n-1}=-\Delta^{2h}.
$$
The old pair of metric coefficients had product
$-\delta a_{d-1}t_*/\alpha$. The change in its $h$-th power
cancels the discriminant and gives the claimed determinant replacement
and sign. The incidence orientation is unchanged. The second chord
shifts one slot later, while in the rooted tree the first marked
vertex changes places with the child of the outgoing lead and the
number of reversed edges stays fixed. The two permutation signs cancel.

These changes can be made on both ends in succession. For genericity
in the rational frame of the nested proof, use $R=(2,0)$ at each
new split while retaining $W=(1,0)$. The local roots are $1,2$,
the local block determinant is nonzero, and the nonzero maximal
minors again allow a nonsingular metric. The rational identity
extends to all positive lengths.

## Currents crossing the chain

At a split define $D$ to be the product of all earlier direct
lengths times $S$. At an unsplit end take $D$ to be the product
of all direct lengths. Add side subscripts $L,R$.
Use as receiver the central current entering the last split layer,
or entering the final three-edge path at an unsplit end.
Let $C_L,C_R$ be the coefficients of the opposite antisymmetric
source in these currents. The antisymmetric inputs are
$(p_0-p_1)/2,(p_2-p_3)/2$ at fixed pair totals.
Let $J_L,J_R$ be the coefficients of the same-side antisymmetric
source. On each end denote by $t$ the receiver's own incoming length.
Then
$$
 \begin{aligned}
 C_L&=(-1)^{s+\sigma_R} D_L T_R\prod_i L_i/U,&
 C_R&=(-1)^{s+\sigma_L} D_R T_L\prod_i L_i/U,\\
 J_L&=(-1)^{1+\sigma_L}(T_L/D_L)\partial_{t_L}\log U,&
 J_R&=(-1)^{1+\sigma_R}(T_R/D_R)\partial_{t_R}\log U .
 \end{aligned}
$$
In fact eliminating the split $R$ row divides the determinant by
$S$, contributes effective length $r=XY/S$, and gives forcing
$L/S$ on the entering current for unit antisymmetric input.
The unsplit forcing is $-t_*$. The remaining tridiagonal corner
minor gives the first line as in the [unsplit calculation](arms.md).
A diagonal entry of the inverse is the derivative in the second
line since the receiver segment carries just that variable.

With both ends split and $h$ odd, every single current integrates
to zero. Exchanging the paths on one end changes the weight's sign,
so any edge fixed by both exchanges would have to be antisymmetric
in each of the two source pairs. This is impossible for a linear
current. For an edge on one split path only the *opposite*
antisymmetric response can survive the other exchange. That
response depends on its own split only through $X,Y$, since its
own pair of sources is then zero. Integration in the two own tail
fractions kills the odd determinant power. The bare coefficient
already vanishes by either exchange.

## Recovering every opposite-power witness

Remove the common bracket power as before. Take nonnegative
integers $A,B$ with $e=h+A+B$ even, and $Q=e+7/2$.
Start with $C_L^A C_R^B$. On a split receiver of odd exponent,
also multiply by its $J$. If both receivers need that factor,
use instead
$$
 C_L^A C_R^B\big(J_LJ_R+C_L C_R/Q\big).
$$
Call the resulting integrand multiplier the corrected word.
The extra term has the same total length as the first term.
The **integral** of this combination equals the corresponding
[unsplit opposite-power integral](sharp.md#opposite-terminal-powers)
times the nonzero rational number
$$
 (-1)^{(h+1)(\sigma_L+\sigma_R)+\sigma_R A+\sigma_L B}
 \prod_{\text{split sides}}
 \frac{\pi}{4\,\mathrm B(5/2,a+1/2)}
 \begin{cases}
 1 & a\ \text{even},\\
 \dfrac{(w+1)(w+1/2)}{(w+3)Q} & a\ \text{odd}.
 \end{cases}
$$
In the product use $a=A$ on the left and $a=B$ on the right,
$w=e-a$, and $\mathrm B$ is the Euler beta function. The case factor
belongs to each side in the product.

For the proof put $c=a\bmod2$. At this end the numerator contributes
$L^{w+c} S^{a-c}$ times $(\partial_t\log U)^c$, apart from
the earlier direct lengths raised to $e$. The two middle fractions
$u=x_2/X,v=y_2/Y$ supply
$$
 \int_0^1\int_0^1(v-u)^{w+c}du\,dv
 =\frac2{(w+c+1)(w+c+2)} .
$$
The four-edge Jacobian contributes $XY$. Removing the factor $S^Q$
from the denominator and integrating the share of the two branches
leaves
$$
 \mathrm B(3/2,3/2)\, r^{w+c-1/2}\,dr,\qquad
 \mathrm B(3/2,3/2)=\pi/8.
$$
The remaining polynomial $G$ is $U$ divided by the factors $S$
on all split sides. It depends on each $r$ and its corresponding
$t$ only through their sum. One self response therefore inserts
$-Q^{-1}\partial_r$ acting on $G^{-Q}$.
With two self responses the corrected expression inserts
$Q^{-2}\partial_{r_L}\partial_{r_R}$ instead. Indeed
$\partial_{r_L}\partial_{r_R}\log G$ is minus the square of the
off-diagonal inverse metric entry. Multiplying that square by the
two forcing factors gives $C_L C_R$ exactly.

Each differentiation can be moved to the weight by one integration
by parts, contributing $(w+1/2)/Q$ and returning the power
$r^{w-1/2}$. At zero the differentiated weight before transfer
has exponent $w+1/2>0$. At infinity $G$ grows linearly and
$w+1/2<Q$. For a derivative still present on the other side its
logarithmic factor is bounded by the reciprocal of that other
length. The undifferentiated and corrected terms converge absolutely
by the tree bound below. Equivalently all the transferred weights
are positive scalar multiples of the convergent unsplit ones.
The unsplit local coefficient is
$\mathrm B(5/2,a+1/2)/((w+1)(w+2))$ at exactly the same power
of $r$. Their quotient proves the formula.

For the bare integral at even $h$ take $A=B=0$. At odd $h$ and
one split take a single receiver on the unsplit side.
At odd $h$ and two splits take $A=1,B=0$ so the witness is
$C_L J_L$. Its value is nonzero since the unsplit integral is
nonzero. This proves the order statement.

## Span and checks

The absolute monomial test for a split terminal is elementary.
Each term of $L^h$ gives index $h+2$ on each merged branch,
hence beta arguments $3/2,3/2$ and the same effective index as
at the unsplit end. Thus absolute convergence and the gamma parities
survive. The [tree argument](transfer.md#integer-shifts-from-currents)
gives the same upper bound for every product.

For the lower bound specialize the common-bracket-removed polynomial
to $P=0$ and two linearly independent antisymmetric inputs.
Then the two scalar components at each receiver can be chosen
to be precisely its self and its opposite responses. Every corrected
word is a rational combination of ordinary words at this common
specialization. Their nonzero determinant persists at generic
rational inputs, including points with nonzero brackets. The
[unsplit rank witnesses](sharp.md) therefore give all $s+1$
channels for split ends as well. If a common longer word length
is wanted, the incidence equation at a marked source expresses any
fixed nonzero component of that source as a difference of two
currents. Multiplying by this constant preserves rank and increases
the length by one.

[split.py](split.py) checks fourteen cases by the independent
[original Pfaffian evaluator](../../../../../notes/reviews/2026-12-13-towers.py),
reconstructs the two receiver responses by the grounded Laplacian,
and integrates the first nonzero witnesses by the local beta
calculation. It separately verifies the ratio against the unsplit
moments, including one two-self correction. The [receipt](split.json)
lists split flags in left-right order. Each coefficient list
multiplies $\pi^{h+1+2j}$ with $j$ starting at zero, after removing
the bracket power.

~~~sh
python3 -B split.py > /tmp/chain-split.json
cmp /tmp/chain-split.json split.json
~~~
