# The two-position term in the marked differential

In degree eleven at weight sixty the [bound of 61](plane-witt-mark.md) decreases to **30**. With $m$ transverse inputs of $q$-degree at least two, the remaining bounds are
$$
 \begin{array}{c|rrr|r}
 m&\text{one position}&\text{two positions}&\text{three positions}&\text{total}\\ \hline
 3&6&3&0&9\\
 4&0&20&1&21 .
 \end{array}
$$
The two-position calculation requires an exchange term when one position belongs to a singleton.

## The leading map on active cohomology

Use the [marked map](plane-witt-mark.md#marking-one-transverse-argument) at $s$ tails in the source and $s+1$ tails in the target. At these tail counts take the active Koszul differential first, filtering by Witt degree. The term with two transverse arguments lowers active degree by one and does not enter the leading map. The bracket of one horizontal and one transverse input preserves active degree and removes one Witt input of the cochain. It induces the map on active cohomology, and then on Witt cohomology, by the cochain identity. The higher terms of that identity allow the leading map to commute with the Witt differential up to sign after taking active cohomology.

Here are the two contributions. Write $v$ for a polynomial argument and
$$
 P(v)=\prod_{i=1}^m(v-x_i),\qquad G_i(v)=P(v)/(v-x_i).
$$
Use $y$ for the marked position. Select one of the new tails $P\psi$, with the alternating sign of moving this tail first. A common overall sign may be dropped. Temporarily distinguish the source Witt input that will be removed and represent its dual by a negative Laurent variable. Extend a Cartan-relative cochain by zero on the Euler field.

* If the mark is bracketed with the chosen tail, the old Witt variable becomes $y$. Multiply by $P(y)\psi(y)$. The remaining tail polynomials are unchanged.
* If unmarked position $i$ is bracketed with an active input, the old Witt variable becomes $x_i$ and the old $i$th variable becomes $y$, with its old $u_i$ set to zero. The old polynomial defining tails is $G_i(v)(v-y)$. Thus
$$
 P(v)\psi(v)=(y-x_i)G_i(v)\psi(y)
     +G_i(v)(v-y)
       \left(\psi(v)+(y-x_i)\frac{\psi(v)-\psi(y)}{v-y}\right).
$$
Use the first summand for the selected tail. Its remainder supplies the lost active argument. For every other tail use the divided quotient in parentheses. Two remainder factors give zero by alternation. A tail bracketed directly against an unmarked position gives zero by its own factor.

On an active alternating form the second contribution, apart from the variable change and quotient substitutions, is
$$
 (y-x_i)\psi(y)\, L_{x_i}\wedge\iota_{G_i},
 \qquad L_x(\phi)=\phi(x).
$$
Indeed, with $k$ active inputs first, then tails, unmarked inputs and the mark, using active input $j$ instead of the first tail and unmarked input $i$ instead of the mark gives the sign $(-1)^{j-(k+1)+i-(m+1)}$. Moving the mark to the old slot $i$ and the replacement active argument to slot $j$ gives $(-1)^{m-i+k-j}$, cancelling it. The displayed exterior operator sums these choices. The old moment covector after substitution is $\lambda-u_i L_{x_i}$ with $\lambda=\sum_i u_i L_{x_i}$. It vanishes on $G_i$. Hence exterior multiplication by the old covector intertwines the operator with exterior multiplication by $\lambda$. This checks compatibility with the active differential directly.

Represent all $m$ positions and the distinguished Witt variable by augmented Čech complexes, as in the [moment replacement](plane-witt.md#the-preserving-differential). Both terms above lift to that resolution by polynomial multiplication, variable permutation and the indicated substitution in $u$. Tail inputs may be fixed to particular polynomials for this comparison. A transposition of two Laurent variables acts on the Čech resolution by the signed permutation of its tensor factors times $-1$, to give the ordinary variable interchange on the all-negative row. The active sequence is regular with the extra variable adjoined, so taking the Koszul cohomology first leaves its top degree $m$. On the determinant line $L_{x_i}\wedge\iota_{G_i}$ is multiplication by $G_i(x_i)$. Consequently the exchange uses the factor
$$
                  (y-x_i)G_i(x_i)\psi(y).                       \tag{1}
$$
It descends to the moment quotient also by the relation $u_iG_i(x_i)=0$ there.

## The two independent positions

The partition pieces of the [moment quotient](plane-witt-blocks.md) with $b$ independent positions have local cohomology concentrated in degree $b$. The extra independent variable adds one degree on both sides, cancelled by representing its negative Laurent module with a shift. The filtration from fewer to more positions therefore gives the active cohomology in degree $b$ with its filtration by the pieces at that $b$. Indeed adjoining a piece of larger dimension cannot change the lower cohomology groups, by the long exact sequence.

At a generic partition with $i$ in a nonsingleton block, $u_i$ is invertible and (1) vanishes, including on the nonreduced triple. At a singleton the substitution replaces its free position by another independent variable and leaves the other blocks unchanged. This proves that the maps preserve the restriction filtration, since each successive piece is defined by the generic restrictions. It also explains the sign on that piece. Interchanging the free singleton variable and the independent Laurent variable gives the same Čech transposition sign as on the original all-negative row. The two signs cancel again. The orders in the triple's centered ideal are preserved, and the leading map there uses three equal positions. Every multiplicity space in the surviving block is acted on by the identity on its $u$-polynomial factor.

Place the first block at the translation center and write $x$ for the difference to the second block, of size $n$ and coefficient $a$ in the [Witt action](plane-witt.md#separating-the-positions). The blocks used here have sizes $(2,1),(3,1),(2,2)$. After translation the first block is at zero. With $d$ the internal centered degree of the triple, zero for the other profiles, put
$$
 q_0=8-m-s,\qquad
 D=29+2m-\binom m2-ms+d .
$$
These follow from the two-block formula with $u$-degree $30+s$. The positive Witt chain degrees and polynomial parameters for the unmarked and marked problems are $(q_0,D)$ and $(q_0-1,D-m+1)$. Both terms insert a positive Witt field because the first block has size at least two. Thus translation representatives with a simple center pole can be used before and after the map.

On marked chains take a monomial $x^h y^l$, where $y$ now denotes the mark relative to the first block. Select tail $v^j$ and delete that tail and the mark. Write $z$ for the argument of the inserted Witt field and $x$ on the right for the old second position. The direct term has coefficient and inserted field
$$
               x^h\, z^{m-n+l+j}(z-x)^n\partial_z .
$$
When $n=1$ add the exchange
$$
              -x^{l+j}\, z^{m-1+h}(z-x)\partial_z ,
 \qquad
 \phi(v)\ \longmapsto\
       \phi(v)+(x-z)\frac{\phi(v)-\phi(x)}{v-x}
$$
on every remaining tail $\phi$. This is (1) with the old Witt variable $z$ and the old singleton $x$. Expand the polynomials, placing the new field first, and alternate over the chosen tail. For equal exponents on two pairs one can use the full ordered module, since the direct term respects their interchange before translating and the required summand splits by averaging.

## Detection and ranks

To detect a leading image at total degree twelve it suffices that a putative primitive in degree eleven have no higher filtration piece obstructing its reduction. For the tail filtration the [preceding calculation](plane-witt-mark.log) gives vanishing at every larger marked tail count used here. At fixed tail count the active-first spectral sequence would need an incoming class from larger active degree to kill the image after Witt cohomology. Again the preceding calculation gives zero in every such degree. At active degree two the same vanishing on individual marked partition pieces and internal orders detects the image after passing to the filtration there. For $m=3$, $s=2$ we need one additional test at three marked tails and active degree two, giving
$$
                        4186=1508+2678 .
$$
At this tail count there is no larger active degree. Vanishing at active degree one here is neither used nor asserted. These arguments bound each associated piece of the kernel from above, even if an unmarked class fails to lift to a higher page.

The [replay](plane-witt-pair.py) uses the [positive Witt contraction](plane-witt.md#translation-and-the-small-witt-calculation) at $251$. The [auxiliary elimination](plane-witt-pair.cpp) chooses candidate marked cycles by back substitution with fixed free coordinates. The Python code lifts every candidate, checks its full boundary before and after the map and projects the result modulo incoming boundaries. Only the verified independent images are used. If the unmarked chain dimension after contraction is $N$, its outgoing and incoming ranks are $r_o,r_i$, and the additional image rank is $r$, the kernel bound is $N-r_o-r_i-r$. This remains an upper bound in characteristic zero. The marked preceding cohomology vanishes in each indicated calculation, so over the test field the kernel is the corresponding cohomology of the mapping cone with the target shifted. The original cone uses integer matrices, and passing to characteristic zero can only decrease its cohomology dimension.

The [individual ranks](plane-witt-pair.log) give
$$
 \begin{array}{c|c|r|r}
 m&\text{blocks}&s&\text{removed}\\\hline
 3&(2,1)&2&8\\
 3&(2,1)&4&1\\
 4&(3,1)&0&5+4\\
 4&(3,1)&1&5\\
 4&(2,2)&0&7\\
 4&(2,2)&2&1
 \end{array}
$$
Thus the bound decreases by $9+22=31$. In particular both two-position profiles at $m=4$ with no tails are excluded. This only bounds the plane factor of the [order-eighteen calculation](generic-eighteen.md).

Run `python3 -IB plane-witt-pair.py | cmp - plane-witt-pair.log` with the preceding replay files and a C++20 compiler.
