# First family of the two-spinor equation at determinant ten

Use the [Clifford symbol](../clifford.md) at odd $f=m-l\le5$, where the exterior degree is $2m$ and $l$ is the order on the second spinor. The gauge degree after the two spinors at $h$ vectors is $23-h$, with $50+h$ spatial derivatives. We compute the first resolution family and the quotient with $m>8$ in this degree for $0\le h\le5$. The second family is a separate calculation.

## A simultaneous calculation of insertion and joining

Use the [first-family comparison](../spin-kernel.md#separating-the-first-family). At each fixed cycle count take positive gauge splitting first. Its open paths are exterior first-jet words and the cyclic factors are closed two- and four-form currents. The first-family shape after endpoint transposition is $(17+t,17-2m,1^t)$ with resolution degree $t$. At this page the differential is the sum of joining and insertion. Indeed one can filter by $t+l$, preserved by splitting and lowered by one by each of the other two operations. We use only an upper bound at this page.

Work in the [reflected order](../spin-nine/#the-joining-calculation) $1,\tau,2$, with $\tau$ odd. The weights are
$$
                          (17+t,t+1,16-2m).
$$
Use coinvariants for the lowerings $A:1\to2$, $B:1\to\tau$, $C:\tau\to2$. Here $A$ is even, $B,C$ odd and their odd bracket is $A$. The cap deleting $1,\tau$ with opposite signs in the two orders commutes in the graded sense with all three lowerings. The insertion multiplies by the $22$ singleton $X_{22}$ and differentiates the second momentum. Both are the true arrows up to nonzero scalar before path specialization. For the cap, its adjoint inserts $1\otimes\tau-\tau\otimes1$, a nonzero highest tensor. For insertion, the adjoint removes two labels $2$ from a highest tensor of the target weight. This commutes with the raisings, and for some choice of two positions the result is nonzero. The Pieri and nonzero-cover arguments are those of the [first-family maps](../spin-kernel.md#separating-the-first-family). The relative scalars are compatible on squares. On the raw endpoint quotient the cap commutes with adjoining the $22$ pair since it cannot delete either new label. The composite is nonzero on free tensors: start with a tensor on which the cap is nonzero, then append the fresh pair, which is injective on the irreducible quotient by permutation equivariance. Compare the corresponding square of the lifted maps by retaining the indicated old cap positions, with the new two labels on the generator. Hence one may rescale the generator lines consistently on the grid of $t,m$ before restricting to paths.

Resolve the lowering quotient by its Lie superalgebra chains. At $0\le m\le8$ this introduces no higher homology at the indicated weights. Dually use the [three-raising calculation](../spin-kernel.md#positive-symbol-orders). Each odd raising separately has zero cohomology since the sum of the two linked weights is positive. After the cancellation of the even variable against the product of the odd-root cochain variables, higher degrees vanish except possibly degree one, where the quotient by the two kernels vanishes by $2m+1+t>0$. Apply this comparison separately at each $t,m$.

Temporarily allow $m=f+l<0$ down to $l=0$. This is an added subcomplex, since insertion lowers $m$. Its contribution to the actual gauge degree $23-h$ is bounded by the added subcomplex in degree $24-h$ by the exact sequence. The [edge tests](#the-end-tests) below handle this term.

Take insertion first in the extended chains. The polynomial Koszul contraction of $X_{22}$ against the second momentum removes both and leaves $l=0,m=f$. The contraction exchanging one $X_{22}$ for a second momentum remains within the indicated weight pattern. In particular at $m=8$ even the available second-label count is zero before the chains removing such labels. Use
$$
                   x=X_{11},\quad\theta=X_{12},\quad b=B_1,\quad c=B_2
$$
for the remaining singletons, of which $x,\theta$ are exterior and $b,c$ commuting. The quotient by $X_{22}$ is stable under all lowerings.

## Replacing the last odd chain

First view $A,B$ as an abelian ideal and $C$ as its odd quotient. On the chains of the ideal the $C$ action includes $B\mapsto A$. On singletons it sends $b$ to $\theta$ and is zero on $x,\theta,c$. On longer paths it is ordinary replacement on their labels. Use the map from the $C$ chain complex to the $C$ cochain complex given by $C$ from chain degree zero to cochain degree zero, with the latter shifted to the image weight. This is a chain map since $C^2=0$ and the ideal differential includes its natural action. At cochain degree $j\ge0$ the physical weights with $p=0,1$ copies of the even generator $A$ and $r\ge0$ copies of the odd generator $B$ in the chains are
$$
                 (17+t+p+r,\ t-j-r,\ 17-2f+j-p).
$$

The comparison cone is bounded by the separate $C$ cohomologies by taking this differential first. Its terms needed to bound degree $23-h$ are on the chain side in that degree or on the cochain side one degree earlier. The $B\mapsto A$ contraction leaves no ideal chains. The singleton contraction and the opposite matrix unit on longer paths leave only $x,c$ and odd longer $11$ paths. On the chain side at chain degree $i\ge0$ the two last weights agree only for $t=15-2(f+i)$. Writing $m'=f+i$, the path excess plus current degrees is $6+m'-h$. At most five $x$ occur and hence the excess is at least $7+t$. This forces $m'=6,7$. On the cochain side $t=17-2f+2j$ and the available excess is at most $5+f-j$, insufficient for $f\le5$. This justifies using the cochain calculation together with the odd end test below.

## The seven-dimensional skew matrix

Hold $j$ fixed first. Write $s,R$ for the numbers of two- and four-form currents. The open $12$ doubleton is a commuting skew matrix $D$. Mark every path other than $x,\theta,b,c,D$. Filter by the number of letters in marks, retaining first the terms preserving that number. Joining that uses a mark increases its length or combines it with another mark. Joining two marks can also preserve the total marked length, so at fixed length further retain the terms preserving the number of marks before the ones decreasing it. Lowering a label of $D$ can only vanish or make a mark. At fixed mark content filter next by the number of chain generators acting on marks, or equivalently by decreasing number of first labels on the marks. To see this last step explicitly, first keep $p$ fixed, so only $B$ can act on a mark. That operation decreases its first-label count and adds one $\tau$ label. The $A$ action preserves the marked $\tau$ count. Thus one may first preserve the marked $\tau$ count and then compute $B$ before $A$.

Divide by the exterior top of $x,\theta$ and use the corresponding ten omissions. The operations preserving these filtrations from joining and the $B$ chains have the following form after rescaling the omission columns:
$$
                d b_j=\chi^{i1}D_{ij},\qquad
                d c_j=\chi^{i2}D_{ij},\qquad
                d z=\chi^{i1}c_i-\chi^{i2} b_i .
$$
Here $z$ is the commuting chain variable for $B$. Indeed $\theta,b$ join in one orientation, $x,c$ in two. The action of $B$ replaces $x$ by $2b$ and $\theta$ by $c$. Their relative signs in the displayed equations are fixed by square zero. Both other candidate joins to $D$ have equal residual labels, hence vanish. Joins producing a mixed doubleton enter a later filtration. The coefficient is precisely
$$
                      \operatorname{Sym}(\Lambda^2(E\oplus\mathbb C^2))
$$
with blocks $D,(b,c),z$. The differential is the rectangular action of $\operatorname{Hom}(\mathbb C^2,E)$. The remaining $A$ acts as the ordinary replacement $b\to c$ on the two columns, on the omission columns by the same replacement, and on the marks by $1\to2$. Indeed $x\to2\theta$ induces the dual action on omissions. All these actions commute with the rectangular differential.

Write $W$ for the list of marked paths, $k$ for their individual lengths, $i_1,i_2$ for their total numbers of the two even labels, and $e_W$ for the sum of their lengths minus one per mark. Let $d_0$ be the degree of $D$ minus $r$, $M$ the omission count and $L$ the weight of the $c$ column including its omissions and the $z$ factors. The endpoint weights give
$$
 \begin{aligned}
  e_0&=6+f-h-2s-4R-j+p, & d_0&=e_0-e_W,\\
  M&=e_0+f-j-7-e_W-|W|+i_1+i_2, &
  L&=5-f-p-|W|+i_1 .
 \end{aligned}
$$
For example the number of $x$ factors equals $f+p+r+\deg c+|W|-i_1$. The degree $t$ is the actual tail count plus $j+r$ and creates no new truncation. Every mark costs $k-2$ plus its number of tail labels in the formula for $M$. Thus the cost is positive and $e_W$ is at most twice the total cost. In particular $f\le-1$ is impossible here.

Use [Kostant's formula](../higher/kostant.md#the-finite-test) on paired rows $\lambda=(z_1,z_1,z_2,z_2,z_3,z_3,0)$. Choose five positions $I_1<\cdots<I_5$ with complementary positions $J_1<J_2$. The conditions are
$$
 \begin{aligned}
 M&=\sum_{\substack{1\le i\le5\\\mathrm{spatial\ rows}}}(I_i-i),
 &
 d_0&=\sum_{\substack{1\le i\le5\\\mathrm{spatial\ rows}}}\lambda_{I_i}
                           -z_1-z_2-z_3,\\
 \alpha_i&=\lambda_{I_i}+i-I_i+2,
 &
 \beta_i&=\lambda_{J_i}+5+i-J_i,\qquad \beta_2\le L\le\beta_1 .
 \end{aligned}
$$
Indeed the first sum of selected lengths is the spatial weight before omissions, and the sum of the three paired lengths counts all three blocks together. The restored determinant square gives $\alpha$. The cost bound gives $M\le10$, and if both first rows are omitted then $M=10$ and $L\ge z_1+5$. At $M=10$ the only possible parameters have $f=5,p=1$ with no marks, giving $L=-1$. Otherwise $z_1\le10+h$ from the selected first pair.

For $A$ chains the difference of second and first weights on the two columns including the marks is
$$
                     2L-\beta_1-\beta_2+i_2-i_1 .
$$
This must be nonpositive at $p=0$ for cokernel and nonnegative at $p=1$ for kernel by the ordinary two-row string. These are upper bounds even with labelled marks. At fixed spatial representation one may impose the actual mark permutation symmetries afterwards.

## The end tests

For artificial $m<0$ the full lowering homology has at most chain degrees $i=0,1$. The latter requires $2m+1+t\le0$. In degree $24-h$ the excess plus current degrees is $7+m-h+i$. For $i=1$ count the weight before the odd root shifts, since the dual degree-one group is a quotient of that weight space. If the longer paths supply counts $i_1,i_2,i_\tau$ and the exponents on $X_{11},X_{12},X_{22},B_1,B_2$ are $a,b,c,u,v$, impose
$$
         2a+b+u+i_1=17+t,\quad b+2c+v+i_2=16-2m,\quad
                           u+v+i_\tau=t+1 .
$$
Each of $a,b,c$ lies between zero and five. The three possible free horizontal strips besides the currents and vectors have lengths $u,v$ and the spinor momentum degree. The [edge enumeration](edges.py) tests necessary row bounds after deleting any selection of strips. A mixed singleton column can also be treated as a tensor with width its full degree. The tests numbered $0,1,2$ in the [log](replay.log) refer to the width, five-row and six-row arguments of the [transport calculation](transport.md). At $h=2$ all these profiles vanish with two quadratic insertions.

For the remaining odd homology at $m'=6,7$ use the same strip inequalities on $x,c$ and the odd longer $11$ words. The only configurations have $m'=7$, five $x$, four triples, and either three vectors and one two-form or five vectors. The $c$ power is $t+1+i$. This gives the width test at three vectors and the six-row argument at five. For $m>8$ use the [ordinary path count](../spin-nine/#the-high-clifford-degrees) with $23-h$ in place of $21-h$. Only $m=9$ survives the preliminary tests. Two quadratics are again excluded at $h=2$. All the surviving types pass the width or six-row test.

## Transport and the one-vector case

The [program](first.py) adds the marked exterior columns by Pieri. For the determinant test represent each closed current by a potential and a horizontal strip. The potentials contribute one box and one three-box column for two- and four-forms respectively. The same rule applies to vector slots as closed four-forms with the target exponent increased by one per slot. Removing all horizontal strips gives the row test in the program. The resulting support is empty at zero vectors. In degrees two through five all terms satisfy [the passive transport tests](transport.md). These are tests on linear representations, hence apply to subquotients on the gauge page after filtering by the derivative degree of the entire gauge and spinor coefficient.

At one vector there is a single exceptional type before adjoining four currents, namely $(4,4,2,2,2)$ at $f=5$. This position requires the current actions. Restrict to nonlinear fields and retain coefficient derivative degrees at least $48$. At one vector this includes quadratic and cubic arguments, at two vectors just two quadratics, and at higher vector counts nothing. This is a quotient complex since nonlinear actions lower coefficient degree. The gauge page at two quadratics in degree $23-2$ is empty, including before passing back from the cycle filtration. Indeed after removing the current momentum strips the sum of the first $5-s-R$ rows would have to reach $10(5-s-R)$. Adding $4+s+3R$ to these rows of the open coefficient is still insufficient by the [test](first.py). The end tests also excluded this position. Thus a two-vector residual cannot supply a new outgoing term in the next filtered layer.

Within the separated current term retain the action on the currents by first filtering by open-coefficient derivative degree alone. With the determinant twist removed the exponent is six. On four independent current momenta place the rows at the first four coordinate covectors. The only quadratic restriction $F(Y)$ to check has $Y=(z^5)^2e_j$ with $j\le4$, all auxiliary vectors horizontal and all four one-form potentials equal to $e^5$. Here $z^i$ are coordinate functions and $e_i,e^i$ the coordinate bases. Choose distinct horizontal $i,k$ avoiding $j$. Then
$$
                X=z^i z^k e_k-\tfrac12(z^i)^2e_i,\qquad
                [X,Y]=0,\qquad \mathcal L_X F(Y)=\mathcal L_Y F(X).
$$
The right side vanishes. The Hessian shearing row $j$ by $e^5$ cannot change either horizontal lower index of $X$, and the potential corrections pair $e^5$ with $e_j$. On the left all potential corrections vanish as well. The [triangular Hessian](../eleven-six/#a-quadratic-with-triangular-action) has diagonal $-\mu_i(\mu_i-1)/2$, where $\mu_i$ is six plus the number of auxiliary labels $i$. The other entries decrease that number. Thus $F(Y)=0$. Closure on two quadratics gives zero on cubics by bracket surjectivity. This removes the position in the high-derivative quotient. Lower orders at one vector are excluded by generation, and linear degree one contributes nothing by the reductive calculation.

Run the [script](replay.sh) for this calculation and the two additional transport ranks. These estimates do not by themselves remove the quotient by the first resolution family.
