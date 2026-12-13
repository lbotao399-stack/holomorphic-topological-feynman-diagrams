# Original Wilson crossings of two arbitrary symmetric or exterior powers

Use the [trace form, orientation and ordered Wilson integrals](../README.md) for $\mathfrak{sl}_N$ on $\mathbb R^2\times\mathbb C$, $N\ge 2$. Let $V=\mathbb C^N$. Take the first line in $\operatorname{Sym}^m V$ for $\varepsilon=1$ or $\bigwedge^m V$ for $\varepsilon=-1$. The second uses $n,\delta$ with the same convention. The degrees are positive, at most $N$ for an exterior power. We realize each space as tensors on which every adjacent transposition has the specified sign. Write $\rho(a)$ for the sum of the actions of the matrix $a$ on the tensor slots of one line. Use the linear quantum jet coupling with first derivative translation zero.

**Theorem.** These quantum lines exist to every order. On the first line the coefficient of $\hbar^2 \rho(\partial_z^2 A)$ in the Wilson connection is
$$
 \boxed{\frac{N^2}{144}+\frac{N^2}{48\pi^2}
       +\frac{m^2+\varepsilon(m-1)N}{24}} .
$$
The same formula uses $n,\delta$ on the second. A determinant line has zero Lie algebra action and its connection is zero.

Let $z=z_A-z_B\ne 0$ and $0<\theta<\pi$ be the relative angle in the horizontal plane. Put
$$
 u=z-\frac{N\hbar}{2\pi}\theta,\qquad
 d=\frac{\varepsilon(m-1)+\delta(n-1)}{2}.
$$
Write $S_r$ for the sum of all permutations consisting of $r$ disjoint exchanges between the first $m$ and the last $n$ slots. Each matching occurs once and $S_0=I$. This sum commutes with permutations inside either block. Use the [defining scalar](../bending/README.md#6-exact-coefficients) $A(u)$ determined by
$$
 A(\infty)=1,\qquad \prod_{j=0}^{N-1} A(u+j\hbar)
   =\frac{u+(N-1)\hbar}{u+N\hbar}.
$$
The complete crossing of the two powers, coefficientwise in $\hbar$, is
$$
\boxed{
 \left[\prod_{i=1}^{m}\prod_{j=1}^{n}
 A\left(u+\hbar\left(i+j-\frac{m+n+2}{2}\right)\right)\right]
 \sum_{r=0}^{\min(m,n)}
 \frac{\hbar^r S_r}{\displaystyle\prod_{a=0}^{r-1}(u-d\hbar+\varepsilon a\hbar)} .
}
$$
For opposite signs all $S_r$ with $r\ge 2$ vanish on the indicated space. For example, with two symmetric squares the matrix after removing the scalar is
$$
 I+\frac{\hbar S_1}{u-\hbar}+\frac{\hbar^2 S_2}{(u-\hbar)u}.
$$
The $\hbar/z$ coefficient in general is $S_1-(mn/N)I$. The theorem includes every graph in the quantum crossing. Higher coefficients of the individual connection are specified by a recursion in local link integrals. This result requires no fusing of coincident Wilson lines and no input from a determinant vertex. The product in the answer will be verified as a solution to equations with a unique rank-dependent solution.

## 1. The two-input contact on one power

We use the [all-order contact calculation](../fourth/variation/higher.md). Its bulk cancellation and [integrability estimates](../fourth/variation/limits.md) concern the differential forms, independently of the finite-dimensional color operators. In [sewing ordered slots](../fourth/variation/signs.md) consecutive matrices multiply in their line representation. A tree bracket acts by the commutator of those matrices. Thus the same three-input Stokes identity applies with the degree-zero slot now $\rho$.

Take an even order $h\ge2$, after all lower orders of the two-input operation $B$ have been killed. The trial coefficient $B_h$ uses just the already fixed terms of
$$
 E(X)=\sum_{j\ge 0}e_j\hbar^j\rho(X^{(j)}(0)),\qquad e_0=1,\quad e_1=0
$$
for traceless holomorphic tests $X$ in a local coordinate centered at the line. The odd orders of the trial operation vanish by the same reflection as for the defining line. The alternating $B_h$ has total Taylor degree $h$, with
$$
 \sum_{\mathrm{cyclic}}
 \big\{[\rho(Z(0)),B_h(X,Y)]-B_h([X,Y],Z)\big\}=0 .
$$
Equivariance and the substitution $a,b,z^h c$ reduce this to $B_h([a,b],z^h c)=0$, so a constant argument kills the operation.

We give the positive-degree argument since new symmetric matrix tensors occur on these lines. For $1\le i<h$ write $F_i(a,b)=B_h(z^{h-i}a,z^i b)$. Thus $F_{h-i}(a,b)=-F_i(b,a)$, and when $i,j,k>0$ add to $h$,
$$
 F_k([a,b],c)+F_i([b,c],a)+F_j([c,a],b)=0 .
$$
Setting $a=b$ gives $(F_i-F_j)([a,c],a)=0$.

**Linear fact.** Any bilinear map $G$ on pairs of traceless matrices with $G([a,c],a)=0$ has the form $\operatorname{Tr}(ab)W$ for a fixed output $W$. Indeed take a scalar entry and write it as $\operatorname{Tr}(a g(b))$ by the nondegenerate trace pairing on traceless matrices. Then $[g(a),a]=0$. Regular traceless diagonal matrices have diagonal centralizer, so by linearity $g$ preserves all traceless diagonal matrices. Polarization gives $[g(T),E_{pq}]=[T,g(E_{pq})]$ for diagonal $T$ and off-diagonal matrix units. Thus $g(E_{pq})=\lambda_{pq} E_{pq}+$ a diagonal matrix, and
$$
 g(T)_{pp}-g(T)_{qq}=\lambda_{pq}(T_{pp}-T_{qq}).
$$
Reversal identifies the coefficients for $pq$ and $qp$. Adding differences along any triple gives a common $\lambda$ since the two differences can be varied independently. For $N=2$ reversal already suffices. Subtract $\lambda$ times the identity map. The remaining map vanishes on diagonal matrices. Its diagonal value on $E_{pq}$ commutes with $E_{pq}$ and with every other off-diagonal unit by polarization, since distinct units are independent. Tracelessness makes this value zero. Applying the scalar argument entry by entry proves the fact.

For $h\ge4$ take $j=1$ to compare all $i\le h-2$ with $1$. The middle $F_{h/2}$ is alternating, so including $i=h-1$ by reversal we have
$$
 F_i(a,b)=F_{h/2}(a,b)+\operatorname{Tr}(ab)W_i .
$$
At $h=2$ only the alternating map occurs. Expand the color of that map using the trace-dual matrix units and the scalar subtraction in each inverse trace pairing. Expand each $\rho$ as a sum over slots. The remaining free strands are a permutation of the tensor positions with $a,b$ inserted, possibly in a closed trace. A closed trace with just one input is zero. Move the permutation to act first, where it gives its prescribed sign. Relabeling the slots simultaneously at both ends leaves the original color unchanged, so we can average their names. Two distinct occupied positions now give a symmetric tensor in $a,b$. A closed trace is symmetric as well. The only alternating possibility on the same position is a multiple of $\rho([a,b])$.

Consequently $F_{h/2}(a,b)=p_h\rho([a,b])$. In the cyclic identity this part cancels by Jacobi. Since $\operatorname{Tr}([a,b]c)$ is cyclic and can be nonzero, $W_i+W_j+W_k=0$. Reversal gives $W_{h-i}=-W_i$, hence $W_i=iW_1$ and $hW_1=0$. All the $W_i$ vanish. The new term in the coupling contributes precisely $-h!e_h\rho([a,b])$ on every positive split by the two tree contacts. Therefore $e_h=p_h/h!$ cancels the entire operation. This is unique for a nontrivial line in the given convention. For a determinant line simply take the zero map.

A single-input color is always a multiple of $\rho(a)$ by the same strand argument. The first angular insertion has the defining coefficient $N/(2\pi)$ times $\rho(X'(0))$ because antisymmetry of its bulk triple makes the two ordered matrices a commutator divided by two. Thus its color is the represented Lie bracket of the [same two generators](../fourth/variation/signs.md#rotating-the-one-input-graph). The angular two-input identity $B'(E)D=0$ and common translation now give
$$
 D=\frac{N\hbar}{2\pi}E\circ\partial_z .
$$
Indeed a first discrepancy at $j\ge2$ applied to $za,z^{j-1}b$ contributes its coefficient times $-j!\rho([a,b])$ to the linearized tree contacts. The other terms are lower order and agree. This also proves the constant-shift identity by the [same fixed-span translation](../fourth/variation/higher.md#3-all-order-angular-transport). The argument is identical for either choice of line.

## 2. Explicit second-derivative connection

The [original six Ward integrals](../quantum-line/README.md#3-complete-ordered-colors) give, at the two linear test jets, $Q_{ab}/12+N^2\rho([a,b])/(24\pi^2)$. Here $Q_{ab}$ is the average of all six ordered products of $\rho(t^c),\rho(t^d),\rho(t^e)$ weighted by
$$
 \operatorname{Tr}([[a,t_c],t_d][b,t_e]).
$$
The inverse pairing can use all matrix units, since a scalar in any of these slots gives zero. Expand the three actions over tensor positions. Group by the fixed subset of $s$ occupied positions. On that subset the average is alternating by exchanging $c,e$ and the two tests. It is permutation invariant on the subset, hence proportional to its $s$-position action of $[a,b]$ by Section 1.

For clarity the six-word arithmetic is displayed in the [exact table](ward.json). Take $a=E_{12}$, $b=E_{21}$. For a symmetric subset read the coefficient on $e_1^{\otimes s}$. For an exterior subset read the coefficient of the increasing word in the signed permutation sum on labels $(1,3,4)$ truncated to length $s$. The unit bracket has these coefficients $s$ and $1$ respectively. For example at $s=2$ the six entries in order $cde,ced,dce,dec,ecd,edc$ are
$$
 (4N+6,2N+6,2N+6,2N+6,2N+6,6),
 \quad (6-2N,6-N,6-N,-N,-N,0).
$$
At $s=1$ the sum is $N^2+6$, and at $s=3$ the entries are all $6$ or all $2$ respectively. [The contraction](ward.py) follows the eight trace products and joins indices at every matrix multiplication. Each free index contributes $N$. Dividing by the number of words and by the corresponding unit bracket gives $1+N^2/6$, $3+\varepsilon N$ and $2$ on the three subset sizes. A given tensor position occurs in $\binom{m-1}{s-1}$ subsets. Thus
$$
 Q_{ab}=\left[1+\frac{N^2}{6}+(m-1)(3+\varepsilon N)
                 +2\binom{m-1}{2}\right]\rho([a,b])
 =\left[\frac{N^2}{6}+m^2+\varepsilon(m-1)N\right]\rho([a,b]).
$$
The tree change is $-2e_2\rho([a,b])$, yielding the stated connection. This calculation precedes all return equations.

## 3. Why the two bend identities suffice

Use the [two translated bends](../bending/README.md#1-spectral-shifts-along-an-embedded-curve). The first line stays horizontal, and the second has the two possible orientations. The proof there through Section 3 uses the identities $B(E)=0$ and $D=(N\hbar/2\pi)E\circ\partial_z$, evenness of the two couplings, and ordered concatenation on each line. The decay estimates and placement signs are unchanged by using different finite tensor spaces. In particular reflection of a crossing still multiplies the coefficient at degree $j$ by $(-1)^j$. Thus the original integrals depend on $u$ as above. Denote this formal matrix by $R(u)$. For two matrices on a tensor product define the bilinear operation
$$
 (a\otimes b)\star(c\otimes d')=ac\otimes d'b
$$
and extend by linearity. This reverses multiplication on the second line and equals transposing there before and after the ordinary product. The two orientations give
$$
 R(u)R(-u)=I,\qquad R(u)\star R(-u-N\hbar)=I .
$$
The second shift comes from the tangent lift $5\pi/4$ on the return leg. No duality convention for a reversed Wilson line has been inserted.

Both the integrated answer and the proposed product below have a Laurent-polynomial dependence on $N$ at each fixed order, for fixed $m,n$. For the integrated answer, an undeformed color expands into permutations by joining trace strands, with closed loops contributing $N$ and central corrections $-1/N$. All analytic moments are independent of rank. At each jet step one can read $p_h$ on $E_{12},E_{21}$ by the same unit tests as in Section 2, using labels $1,3,\ldots,m+1$ for the exterior case. This divides only by $m$ or $1$ and yields Laurent polynomials valid at every nontrivial rank. In the determinant case the continued jet coefficients give the same zero action. The defining scalar also has this dependence by the [logarithmic recursion](../bending/README.md#6-exact-coefficients), since sums of fixed powers up to $N-1$ are polynomials.

Any permutation on $m+n$ letters exchanging $r$ letters across the blocks differs from a fixed $r$-matching by left and right permutations inside the blocks. In an operator commuting with block permutations we may average such a term under simultaneous relabeling. On the signed spaces right permutations give their character and left permutations give the same character after this average. Indeed relabeling the average by the inverse of a fixed left factor transfers it to the right. The average of an $r$-matching is $S_r/(\binom mr\binom nr r!)$. When $\varepsilon\ne\delta$ and $r\ge2$, exchanging two matched pairs simultaneously has character $-1$. In detail, conjugating a swap of two matched positions of the first block by the matching gives a swap in the second. The averaged term therefore equals both $\varepsilon\delta$ times itself and itself. It vanishes. The integrated matrix thus lies in the span of the remaining $S_r$. The proposed product preserves the required tensor spaces and on these spaces may likewise be averaged, since both its input and output have the prescribed characters. The coefficients obtained by this averaging involve only fixed combinatorial denominators and the Laurent polynomials just described.

For uniqueness let $C=S_1-(mn/N)I$ be the first coefficient, fixed by the single exchange. Write $x=\hbar/u$. Suppose two solutions first differ at degree $p\ge2$, by $X x^p$. For $p$ even the ordinary equation gives $2X=0$. For $p$ odd compare the second equation minus the first at degree $p+1$. The degree-$p+1$ discrepancy cancels. Since the second argument has parameter $-x/(1+Nx)$, the equation for $X$ is
$$
 pN X+H(X)=0,\qquad
 H(X)=CX+XC-C\star X-X\star C.
$$

Here is the action of $H$ on the full span. Write $L_{ab},M_{ab}$ for the sums of actions of $E_{ab}$ in the first and second blocks. Since $S_1=\sum_{a,b}L_{ab}M_{ba}$, the difference of products gives
$$
 H(X)=\sum_{a,b}[L_{ab},[M_{ba},X]]
     =-\sum_{a,b}[L_{ab},[L_{ba},X]].
$$
The last equality uses joint invariance. In particular $H(I)=0$. For $r\ge1$ in our span,
$$
 H(S_r)=-2r\big(N+\varepsilon(r-1)\big)S_r
       +2r(m-r+1)(n-r+1)S_{r-1}.
$$
To verify it take one matching $g$. Only the $r$ occupied first slots enter either commutator. The two unmixed quadratic terms are $rN$ plus the sum over ordered distinct transpositions on those slots, acting before or after $g$. After averaging on the signed spaces each gives $rN+\varepsilon r(r-1)$. Each mixed quadratic term summed over $a,b$ is $P_{i,\bar j}g$, where $P$ swaps two positions, $i$ is an occupied first slot and $\bar j$ the second partner of any occupied first slot $j$. This has $r-1$ crossings. Its sign relative to an $(r-1)$-matching is positive for equal characters since their permutation parities agree. At $r=1$ this is simply the identity for any signs. There are $r^2$ choices, and the ratio of the two matching counts is $(m-r+1)(n-r+1)/r$. These terms have positive sign in $H$ and occur twice.

The triangular diagonal of $pN+H$ is
$$
 (p-2r)N-2\varepsilon r(r-1)
$$
including $r=0$. For odd $p$ none vanish identically. Thus the equation forces $X=0$ at all sufficiently large ranks, order by order. This works on the spanning list even if redundant, by triangular elimination. To see why small ranks follow, evaluate a matrix element on fixed symmetric or signed sums of tensor basis words, regarded in every larger rank by keeping the labels fixed. It is a Laurent polynomial in $N$, zero at all sufficiently large integers. It vanishes at the given rank too. This step matters, for instance at $p=3$, $N=4$ and two exterior squares the $r=2$ diagonal vanishes. The proof does not divide by that zero.

## 4. Constructing the solution on tensor slots

We now verify a solution using only the already integrated defining scalar and elementary matrix identities. On the full $V^{\otimes(m+n)}$ put
$$
 u_{ij}=u+\hbar\left[\varepsilon\left(i-\frac{m+1}{2}\right)
                 -\delta\left(j-\frac{n+1}{2}\right)\right],
 \qquad
 F(u)=\prod_{i=1}^{m}\ \prod_{j=n}^{1}
      A(u_{ij})\left(I+\frac{\hbar P_{i,m+j}}{u_{ij}}\right).
$$
The factors are written left to right in increasing $i$, decreasing $j$. The scalar product is the one in the theorem by reordering its shifts. The first coefficient is $C$ since $[\hbar]A(u)=-1/(Nu)$.

**Separate preservation.** Ignore scalar factors and write $Y_{ij}(w)=I+\hbar P_{ij}/w$. The elementary three-slot identity is
$$
 Y_{12}(v)Y_{13}(v+w)Y_{23}(w)
   =Y_{23}(w)Y_{13}(v+w)Y_{12}(v).
$$
It follows by multiplying permutations, using $1/(vw)=1/[v(v+w)]+1/[(v+w)w]$. For adjacent rows $i,i+1$ of the product commute disjoint factors to group equal columns. The corresponding $Y_{i,i+1}(-\varepsilon\hbar)=I-\varepsilon P_{i,i+1}$ passes from the left through every such pair by the identity, because $u_{ij}-u_{i+1,j}=-\varepsilon\hbar$. It kills any first-block input of sign $\varepsilon$. Thus that block keeps its sign, with the second block unrestricted. For adjacent columns $j,j+1$, use the identity from right to left, with the two columns occurring in decreasing order in each row. The factor $I-\delta P_{m+j,m+j+1}$ moves from the left to the right using $u_{i,j+1}-u_{ij}=-\delta\hbar$. This proves preservation of the second power separately as well. Only the rational $Y$ factors are used at adjacent differences. No scalar power series is evaluated at a multiple of $\hbar$.

**The two products.** Let $J$ reverse the order of positions inside each block. On the full tensor product
$$
 F(u)\big(J F(-u)J\big)=I,\qquad
 F(u)\star\big(J F(-u-N\hbar)J\big)=I.
$$
For the first identity, reversing indices negates the shifts and gives the inverse word by the defining return formula. For the second take the transpose on the entire second block of each word. It reverses the row order and keeps the factors of each row in their displayed column order. Indeed second-block generators belonging to different columns commute and different rows act on disjoint first slots. After the two index reversals the transposed words are therefore in opposite orders, with paired arguments $u_{ij}$ and $-u_{ij}-N\hbar$. The defining transposed return identity cancels every pair.

Restriction of the ordinary identity is immediate since $J$ acts by a sign squared away in $J F J$. For the reversed-second identity take a matrix entry of $F\star G$, with first-block external vectors $a,b$ and second-block external vectors $c,d'$ in their respective powers. In real orthonormal tensor bases adapted to the signed spaces, it is
$$
 \sum_{k,l}\langle a,l|F|k,d'\rangle
             \langle k,c|G|b,l\rangle .
$$
The second factor forces $k$ into the first power by separate preservation. The first factor forces $l$ into the second power. Hence the contraction uses precisely the two restricted words. We need no assertion that the transposed operators preserve both powers. Since $J$ acts by a scalar sign on the two powers, we get exactly the required return equations there. Section 3 identifies the restricted $F$ with the original Wilson sum.

## 5. Reduction to disjoint exchanges

Temporarily remove the scalar and use the dimensionless $w=u/\hbar-d$. In row $i$ the denominators divided by $\hbar$ are $w+\varepsilon(i-1)+\delta b$ for $b=0,\ldots,n-1$ in that order. On the second power this row is
$$
 I+\frac{X_i}{w+\varepsilon(i-1)},\qquad X_i=\sum_{j=1}^n P_{i,m+j}.
$$
Indeed peel off the leftmost factor and induct on the remaining columns. For distinct columns $a,b$ one has $P_{i,m+a}P_{i,m+b}=P_{i,m+b}P_{m+a,m+b}$. Its last transposition supplies $\delta$, so $1+\delta/w'$ changes the remaining reciprocal $1/(w'+\delta)$ to $1/w'$ with $w'=w+\varepsilon(i-1)$.

Next peel off the first row. Let $S_r^{\rm rest}$ count matchings avoiding that row and $S_{r+1}^{\rm first}$ count matchings using it. On the first power,
$$
 X_1 S_r^{\rm rest}=S_{r+1}^{\rm first}+\varepsilon r S_r^{\rm rest}.
$$
A fresh column gives a unique extended matching. Reusing a column occupied by row $i$ gives its old matching times $P_{1,i}$ on the right, hence $\varepsilon$. There are $r$ such columns. Induct over the remaining rows starting at $w+\varepsilon$. The old $r$-matching coefficient gains a factor $1+\varepsilon r/w$. The new $r$-matchings gain $1/w$ times the old $(r-1)$-matching coefficient. Both give $1/\prod_{a=0}^{r-1}(w+\varepsilon a)$, proving the announced formula.

The [straight-line factorization](../bending/README.md#5-several-straight-lines-and-the-triple-crossing) now applies for any number of these powers under the same transverse and common-orientation hypotheses. Its translation estimates depend only on spectral separation and directions. On each line Section 1 supplies the required local identities, and the two-line products above include their scalars. In particular the three-line equation holds for any mixture of symmetric and exterior powers.

[Independent spectral and Ward calculation](../../../../notes/reviews/2026-12-13-crossing-powers.md) · [Individual link coefficients](../chambers/links.md)

## Exact checks

Run from this directory with Python and SymPy.

~~~sh
python3 -B ward.py | cmp - ward.json
python3 -B powers.py | cmp - powers.json
~~~

[The matrix replay](powers.py) uses all ordered signed tensor sums in a basis. It multiplies the full word before restriction and checks every output coefficient, including tensor words outside the ordered basis. It verifies the two quadratic actions in Section 3 and both return products, using ordinary multiplication and the reversed-second contraction separately. With $t=2u/\hbar$ each stripped factor has integer numerator $(t+a)I+2P$ for an integer shift $a$. The two return polynomials have degree at most $2mn$ after clearing the scalar and denominators. The compact matching formula has degree at most $mn+\min(m,n)$ after clearing. The checks use $2mn+\min(m,n)+1$ distinct integers including singular points of the original rational factors, always testing polynomial identities. The [receipt](powers.json) includes both determinant lines and the exceptional exterior-square rank above.
