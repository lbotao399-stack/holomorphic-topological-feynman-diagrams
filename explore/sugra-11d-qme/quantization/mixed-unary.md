# The two primitive inputs at scalar count five

Suppose the calibrated strict bulk equation holds through order $k-1$, with the common relative choices through four as in [the global frame calculation](mixed-uniform.md#1-normalization-of-the-frame-family). At every $k\ge7$ the restriction of the physical order-$k$ defect to the regular mixed frame has **zero scalar exterior count five in frame degrees five and nine**. The two tests use the same interactions. Frame degree twenty-one is a separate product of primitives.

## Supported inputs with the torus retained

Use the [unary lift](mixed-uniform.md#2-a-supported-unary-lift-and-the-second-frame) for a primitive of degree $a=5,9$. Its first possible order is $i=5,7$ respectively. At $T=2i-3$ its ordinary degree is $T+11-a$ and its principal weight is $5T$. Use the [three-square complex](mixed-three-square.md#an-absolute-scalar-complex-with-one-supported-coefficient) with torus letter $A_{1,0}$ retained, both first parameters regular, and last support in $f=Y_{0,1}$. Write $C$ for the ordinary scalar complex and $L=C[f^{-1}]/C$. On $L$ the required input at order $i$ has
$$
                 S=5T,\qquad P=0,\qquad e=4T-4+a .
$$
The excess $e$ here precedes the last support shift. Since $2S-e$ is the scalar exterior count $n$ modulo four, the possible counts are $1,5,9,\ldots$. We show
$$
                    H^1(L)=H^5(L)=0                         \tag{1}
$$
at the indicated input weights. In testing a single group keep $e+n$ fixed, so the incoming excess is one larger.

By [inverting the last constant](mixed-three-square.md#inverting-the-last-constant) the localized ordinary complex in these two degrees uses absolute planar degrees $0,1$ and $4,5$ at positive weight $2T$. They vanish by the [planar theorem](planar-six.md) and the linear-field filtration. Thus for the two tests it suffices respectively to prove
$$
  H^2(C)=0\quad(e+n=4T+a-3),\qquad
  H^6(C)=0\quad(e+n=4T+a+1).                                 \tag{2}
$$

## Removing both translations on ordinary cochains

At $e+n=4T+2c$ the [weights](quadratic/regular/pairs.md#weight-bounds-and-filtrations) give
$$
 V=n+c-b,\qquad W=T-c+b,\qquad m-L_Y=(T+c)/2.                \tag{3}
$$
Here $V$ is the sum of all first indices, $W$ the sum of second indices of the $L_Y$ commuting letters, $m$ the sum of second indices of the exterior letters, and $b$ counts exterior letters of type $D$. Thus $c=1,3$ for the first test and $3,5$ for the second. In every case $W>0$ and $L_Y\ge1$.

Filter by at least $L_Y$ commuting letters. The filtration is finite by the scalar weights. At the preserving step the vector bracket is the semidirect product in [(3) of the three-square calculation](mixed-three-square.md#ordinary-scalar-cochains). We retain the action of **all** $B_0$ fields on the commuting slots. Write $E_i(g)$ for the field with $a=(i+1)g(z)R^i$, $B_i(g)$ for the field with $D=g(z)q^i$, and $e_j=E_0(z^j)$. On the potential $H(z,y)$ the actions before the cochain minus sign are
$$
 \begin{aligned}
 E_0(g)&:\quad gH_z+g'H+\tfrac12 g'yH_y,\\
 B_0(g)&:\quad g(H_y-H_y(z,0)).
 \end{aligned}
$$
All fields in the ideal $I^+$ consisting of $E_i,B_i$ for $i\ge1$ act trivially on these slots. The formulas follow by keeping the terms linear in $H$ in the [scalar differential](odd/regular.md#the-scalar-differential).

Label the commuting arguments and recover symmetries by averaging after the calculation. Use independent frequency variables $p_j,u_j$ for $z,y$ on argument $j$. Represent $Y_{v,w}$ there by $p_j^v u_j^{w-1}/(v!w!)$. This strips the common factor $u_j$, since $w\ge1$. For a vector slot of $z$ power $v$ use its own frequency to power $v$ divided by $v!$. On the two species of vector tests use increasing first indices to denote ordinary coefficients, with alternation in repeated species understood.

Take the translation $A_{0,0}$ first. On the subspace without its exterior letter the component of the differential producing that letter is multiplication by the sum of all $z$ frequencies, up to sign. It is injective, including with the positive powers required on other line fields. Quotient by this subspace together with its differentials. This is a contractible subcomplex, since projection onto the column with the translation is injective on its differentials. The quotient keeps that column with the last commuting $z$ frequency eliminated by the sum.

Next take $D_{0,0}$. On words omitting this second exterior letter the part producing it, after the first quotient, is up to sign
$$
                      \sum_{\substack{1\le j\le L_Y\\\text{labelled slots}}} u_j+N .
$$
Here the sum is over labelled commuting slots. The operator $N$ comes from bracketing with $B_0(1)$. On exterior letters it replaces a $B$ coordinate by an $E$ coordinate with first index increased by one, with the bracket coefficient, and kills $E$ coordinates. This follows from $[E_i(g),B_0(1)]=-B_i(g')/2$. Terms along the extracted translations are omitted. No derivative in a commuting frequency occurs in $N$. In particular it preserves the representatives independent of the last commuting $z$ frequency. The first translation letter contributes only the line-field connection $e_1$ to its own differential after extraction, giving no new term in this second translation map.

This second map is injective by the highest power of $u_{L_Y}$. The same quotient thus retains both translations and representatives independent of $p_{L_Y},u_{L_Y}$. In replacing $u_{L_Y}$ use the negative of the other sum **and** $-N$. Polynomial division terminates by decreasing the power of $u_{L_Y}$. The chosen representatives have the last slot of second index one. In particular if $L_Y=1$, the surviving monomials require $W=1$, impossible by (3). Both eliminations are homogeneous in the indicated weights. They can be made on all labelled words before projecting to the specified component.

In exterior degree two the two translations would already use every exterior slot, contradicting $m>0$. This proves the first test in (2).

## The remaining four slots

For the second test take $T\ge11$. By (3) and $L_Y\ge2$ one has $m\ge9$. Filter the four remaining slots by the number outside $I^+$. These other fields are $e_j$ and $B_0(z^j)$ for $j\ge1$. The preserving differential is just the bracket of $I^+$, since it acts trivially on the commuting slots. Indeed the bracket on two arguments of $I^+$ stays there and cannot insert an eliminated commuting frequency. The differentiation of either translation letter within the retained column contributes only an $e_1$ slot. Thus the first groups use $H^q(I^+)$, $0\le q\le4$, tensored with the remaining polynomial frequencies. If $b_+$ counts $B$ slots in $I^+$, the frequency degree $d$ there satisfies
$$
              d\le 5+c-b_+\le 10-b_+                        \tag{4}
$$
since $D_{0,0}$ is already present.

For $q\le3$ all these groups vanish, and the same holds for $q=4$ at $m\ge12$. To verify the change from the earlier ideal $I$, which also contains all $B_0$, first use the [low ideal proof](mixed-three-square.md#one-and-two-ideal-arguments) and [degree-four proof](mixed-fourth-count.md#translation-and-the-top-frequency-degree) on $I$. The low-degree proof uses $m\ge8$ and $d-m-4+b_+/2<0$, and degree four there holds through $13-b_+$. Degree zero is empty at positive $m$.

Induct on $b_+$ to obtain the same vanishings on $I^+$ through $10-b_+$. Extend an $I^+$ cocycle on $q$ arguments by zero on $B_0$ arguments. The differential of the extension has at least one $B_0$ slot. Filter this kernel of restriction by at least $r$ such slots. Its leading piece in degree $q+1$ uses $H^{q+1-r}(I^+)$ with $b_+-r$ remaining $B$ slots and frequency degree at most $d+1\le10-(b_+-r)$. Here $r\ge1$ and the index sum $m$ is unchanged. By induction the error can be removed successively without changing the restriction. This extends the cocycle to a closed one on $I$, where it is exact. When $b_+=0$ the extension is already closed. This proves the claim.

## Small index sums

At $m=9,10,11$ the [finite calculation](mixed-unary.cpp) takes the ideal with **both** indices starting at one. For degree four and $d=10-b_+$ the dimensions of cohomology modulo $251$, in order $b_+=0,1,2,3,4$, are
$$
\begin{array}{c|ccccc}
 m&0&1&2&3&4\\\hline
 9 &1&2&0&0&0\\
10 &2&1&0&0&0\\
11 &0&0&0&0&0 .
\end{array}
$$
The columns of the matrix are alternating bracket boundaries on ordinary Taylor monomials. A fusion of powers $v,w$ of indices $i,j$ contributes $2(i+1)w-2(j+\gamma)v$ and power $v+w-1$, where $\gamma=1,1/2$ for a second argument of species $E,B$ respectively. This doubles the boundary. The code checks consecutive compositions over the integers. On the incoming matrix it omits the coordinates of independent outgoing columns, a projection injective on cycles. All ranks are obtained by elimination over the prime field.

Translation $e_0$ is injective on ideal cohomology through these degrees by [the line-field commutator](mixed-fourth-count.md#translation-and-the-top-frequency-degree). Explicitly in degree $q$ the eigenvalue of $e_1$ is $\lambda=m+q-b_+/2-d$. If $e_0v=0$, then
$$
              e_0(-e_2)^r v=-r(2\lambda+r-1)(-e_2)^{r-1}v .
$$
Use the first vanishing power, at most $d+1$. Both factors are nonzero in characteristic zero and modulo $251$ in degrees four and five, also through $d=11-b_+$ in degree five. This proves all the zero entries throughout (4).

For the four nonzero entries the [ranks](mixed-unary.log) give the same modular dimensions at $d=3$ as at $d=10-b_+$. Thus translation from $3$ to $10-b_+$ is surjective also over the rationals. Indeed use the map of complexes given by this power of translation, fixing frequency degree minus exterior degree in each complex. In degree four the map on cohomology is onto modulo $251$ and in degree five it is injective there. Degree four of its cone is therefore exact modulo $251$, hence over the rationals by the rank bounds on the two adjacent cone maps. No modular representative needs to lift.

It follows that $e_2$ is injective on these degree-four groups for $3<d\le10-b_+$. In fact every class $v$ there comes from a translation by injectivity and the preceding surjectivity. If $v=e_0^r w$ and $e_2 v=0$, then
$$
       e_0^{r-1}\big(e_0 e_2 w-r(2\lambda_w-r+1)w\big)=0
$$
where $\lambda_w=m+4-b_+/2-d+r$. Thus $w$ is itself a translate, by injectivity and the nonzero coefficient. Iteration past degree zero gives $v=0$.

## The two positive shears

Only the $q=4$ term with no outside slots can remain. Its next equation must hold in ideal cohomology, since any correction with one outside slot contributes just an ideal boundary there. Take the largest $b_+$ having a nonzero coefficient $F$. Testing $B_0(z^j)$ for $j=1,2$ yields
$$
         \sum_{\substack{1\le i<L_Y\\\text{remaining slots}}}u_i\partial_{p_i}^j F=0             \tag{5}
$$
with the sum over the remaining labelled slots. Indeed its action on the commuting coefficients is precisely this derivative up to a common sign. Its action on ideal cochains converts a $B$ to an $E$, lowering $b_+$. The last slot contributes zero since its $z$ frequency was eliminated. Neither term needs a subsequent frequency substitution. This proves (5) on $F$ without discarding a term at the same $b_+$.

Here $m=9,10$ and $2\le L_Y\le3$ by (3). For two slots $F$ is independent of $p_1$. For three slots work over the fraction field of $u_1,u_2$. The first shear leaves only dependence on $u_2p_1-u_1p_2$. The second gives its second derivative times $u_1u_2(u_1+u_2)$. Thus in either case the degree in the commuting $z$ frequencies is at most one. This remains true over the polynomial ring.

Test next $e_2$. On the commuting slots it lowers the $z$ degree by one, by the displayed action of $E_0(g)$. Consequently the term of highest such degree in $F$ must be killed by $e_2$ on the ideal cohomology alone. Its ideal degree in frequency is at least $5+c-b_+-1\ge6$ since $b_+\le1$. This contradicts injectivity. This proves the second test in (2) for every $T\ge11$ and hence (1) there.

## The two lower weights

At $a=5$, $T=7,9$ use the [torus-horizontal complex](quadratic/regular/pairs.md) with scalar support in $f$. Adjoining the torus connection $A_{1,0}$ on $P=0$ gives the absolute complex. Filtering by that letter leaves the two horizontal counts five and four, with excess parameter $h=6,7$ in the normalized matrices. Indeed the connection has excess $-1$, zero $S,P$, and its differential is horizontal. For clarity, the ranks of the two adjacent maps at each count are
$$
\begin{array}{c|c|r|r|r}
 T&n&\dim&\text{incoming}&\text{outgoing}\\\hline
 7&5&142229&36327&105902\\
 7&4&42496&6169&36327\\
 9&5&582179&131632&450547\\
 9&4&151309&19677&131632 .
\end{array}
$$
The count-five rows and both ranks of the last row follow from the [existing adjacent matrices](quadratic/regular/test_lower.log), using the outgoing rank at $T=9,n=3,h=8$ as the incoming rank at four. The [additional run](mixed-unary.log) at $T=7,n=4,h=7$ uses the same [bounds](quadratic/regular/lower.md#finite-ranks) and [two reductions](quadratic/regular/seventh-transfer.md). Thus both horizontal counts vanish, completing (1).

## The physical defect

Use the [vector-count transfer](mixed-vector-order.md) for the full grounded differential. In increasing order $i<k$ the count-one part of the input is closed after the earlier ones have been removed. Subtract its primitive by the full transferred differential. The count-five part is likewise closed when all earlier terms begin at count nine. Remove it by (1) in exactly the same manner. Keep every induced higher coefficient. The square on each such positive-order primitive vanishes through $k$ because the prefix is solved through $k-1$. Dropping an induced input at $k$ changes the first omitted defect only by a classical boundary.

All remaining inputs through $k-1$ now start at count nine. The order-$k$ defect therefore has zero class at count six on $L$. By the [last translation residue](mixed-three-square.md#returning-to-the-mixed-representative) this is precisely count five after restriction to the mixed representative. These are operations on the supported linearized equation of the given prefix. They require no change to the physical interactions.

Run `bash mixed-unary.sh | cmp - mixed-unary.log` for the ideal matrices and the additional lower-weight test.
