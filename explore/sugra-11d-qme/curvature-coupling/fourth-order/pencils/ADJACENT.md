# A lower bound on the open set of map rank at least three

Work in principal weight twenty-five on the [first page](README.md#the-filtration). Let $U$ be the open set of linear pencils of map rank at least three. Inside $U$ the common-factor locus with transverse rank two is a closed orbit $Y$. Indeed the set $Z_2$ of the first-jet calculation is closed, and on a common-factor pencil the map rank can exceed the transverse rank by at most one. Write $\mathcal C_0$ for the complex at $h=b+j=0$. All cohomology below includes the special-linear invariants. Then
$$
 39\le\dim H^{17}_Y(U,\mathcal C_0)\le68,
 \qquad
 24\le\dim H^{17}(U,\mathcal C_0)\le68.
$$

## Adjacent degrees on the mixed orbit

Use the [nonlinear scalar calculation](SLICE.md) and its [Koszul filtration](TRANSPORT.md#remaining-arrows). In the action algebroid cohomology at $h=0$ the bottom scalar, primitive pair and top scalar have ideal degrees $g=0$, $g=2,3$ and $g=5$. The scalar weight $M$ is odd on the two scalar lines and even on the primitive pair, by the reflection condition. In ordinary degree $d$ the scalar exterior count is $K=2M-(33-d)-g$.

The previous degree-seventeen upper bounds are concentrated at $M=10$ on the primitive pair and $M=11$ on the top scalar. On the next pages every arrow strictly increases $M$. Hence a source in degree sixteen requires $M\le10$. The condition $K\ge0$ leaves only the bottom scalar at $M=9$ and the primitive pair at $M=10$. A target in degree eighteen requires $M\ge11$. Here the positive excess is at most $22$, giving at most ten positive vector letters because only five have excess one and the rest cost at least three. Thus $2M\le32$.

For degree eighteen, separate the top scalar at $M=11$. On the remaining possibilities use the [initial bracket test](BRACKETS.md), first fixing pole order. The middle dimensions, with the two primitive degrees displayed separately, are
$$
\begin{array}{c|rrrrr}
 (g,M)&(0,11)&(2,12)&(3,12)&(5,13)&(5,15)\\\hline
 \text{dimension}&45&4798&44345&132783&5 .
\end{array}
$$
Of $547$ positive bracket blocks only two joint blocks require the two shears. Both are exhausted. These are therefore zero on the action algebroid cohomology page.

For the other terms take the complete scalar matrices with all three poles. The replay enumerates the three neighboring characters in each test independently. The ranges of the positive form count minus the extra pole order still lie within $[4,8]$. The new computations give
$$
\begin{array}{c|c|r|r|r|r}
 M & \text{sector}&d-1&d&d+1&\text{rank bound}\\\hline
 9 &\text{bottom},\ d=16&2340&5793&4766&2340\ \text{incoming}\\
 10&\text{primitive},\ d=16&34988&128769&176618&34988\ \text{incoming}\\
 10&\text{primitive},\ d=18&176618&111373&31975&28576\ \text{outgoing}\\
 11&\text{top},\ d=18&98282&121911&68301&52872\ \text{outgoing}
\end{array}
$$
These are rank lower bounds over the rationals by reduction modulo $1009$. Combining them with the previous middle maps gives the following inequalities on the action algebroid page. The degree-sixteen bottom source has dimension at most
$$
 5793-2340-3433=20 .
$$
At $M=10$ the equalities
$$
 34988+93781=128769,\qquad 82797+28576=111373
$$
force all four indicated ranks over the rationals, since consecutive maps compose to zero. In particular degree sixteen there is zero and the degree-seventeen dimension is exactly
$$
 176618-93781-82797=40 .
$$
At $M=11$ write $b_{17},b_{18}$ for the top scalar dimensions in these degrees. The common map between the two degrees cancels in the difference. Thus
$$
 b_{17}-b_{18}\ge98282-121911-29224+52872=19 .
$$
The sum of all incoming ranks on later pages is at most $20$, and the sum of all outgoing ranks is at most $b_{18}$. Each such rank consumes that many dimensions at its adjacent endpoint. Consequently
$$
 \dim H^{17}_Y(U,\mathcal C_0)\ge40+b_{17}-20-b_{18}\ge39.
$$

## The first restriction map

The support in $U$ splits into disjoint closed parts, the common-factor component and the three-space component. A three-dimensional image with a common covector needs a space of at least four covectors. Thus the three-space component does not contribute to the connecting map to $Y$, by excision. On the common-factor part of $U\setminus Y$, the nondegenerate locus contributes zero in degree sixteen by the [nondegenerate calculation](README.md#the-nondegenerate-common-factor). It suffices to bound degree sixteen supported on the [rank-three restriction](RANK3.md).

Use its zero-coefficient comparison, keeping the normal coefficient $t$ as well as the mixed coefficient $l$. At fixed number $u$ of vector shears only $u=0,3$ survive the rotation invariants on the scalar slice. The top exterior line is fixed by the remaining scalar fields. Indeed only $C=z\partial_y$ has a linear part, and for the linear fields
$$
 T_i=x^i\partial_y-(lz+ty)\partial_{x^i},\qquad
 [C,T_i]=-tz\partial_{x^i},\qquad \delta_C l=-t
$$
the parameter derivative cancels the bracket. Thus the scalar substitution applies with all powers of $t$. Equivalently, the map with the $t$ terms restored is filtered by pole order and is a comparison on each fixed-pole piece. The positive-jet equations in the scalar slice are closed by the same Hamiltonian recursion, now with
$$
 H(z,y)=lzy+t y^2/2+
  \sum_{\substack{v+w\ge3,\ w\ge1\\\mathrm{positive\ potential\ letters}}}
  h_{v,w}z^v y^w .
$$
In the nonlinear coefficients allow $Y_{0,2}$ with weight $t/2$. For $l^r t^{-k}$ the action of $C$ adds $-r l^{r-1}t^{1-k}$. The linear terms on the positive potential coordinates with $y$ exponent one and two add, respectively,
$$
 -t D_{v,0}^*,\qquad -(v+1)t A_{v+1,0}^* .
$$
Here the stars denote the corresponding vector cochains. These terms follow from $D_{v,0}(ty^2/2)$ and the action of $A_{v+1,0}$ on that potential including the $z$ derivative of its first component. Positive powers and exponent zero of $t$ are discarded in the Laurent quotient.

In degrees fifteen through seventeen the positive excess is at most $20$. The bound on the second weight in [the rank-three calculation](RANK3.md#weights) gives $d-6+2k\le31$, hence $k\le11$. The same enumeration and consecutive product tests with these normal terms give
$$
\begin{array}{c|rrr|rr|r}
 u&d=15&d=16&d=17&\text{first rank}&\text{second rank}&\text{remainder at most}\\\hline
 0&76&33&4&29&4&0\\
 3&1157&452&237&238&199&15
\end{array}
$$
It follows that the first arrow in
$$
 H^{16}(U\setminus Y,\mathcal C_0)\longrightarrow
 H^{17}_Y(U,\mathcal C_0)\longrightarrow
 H^{17}(U,\mathcal C_0)\longrightarrow
 H^{17}(U\setminus Y,\mathcal C_0)=0
$$
has rank at most $15$. This proves $39-15=24$ as a lower bound on $U$.

The [unmixed calculation](CROSSING.md) shows that at least thirteen independent classes fail the next extension test. For the whole pencil space $B$ one still needs the kernel of
$$
 H^{17}(U,\mathcal C_0)\longrightarrow
 H^{18}_{B\setminus U}(B,\mathcal C_0).
$$
The lower bound on $U$ alone supplies no lower bound on that kernel or on the cohomology after restoring terms which lower $h$.

Run `python3 -IB adjacent.py | cmp - adjacent.log` with a C++20 compiler.
