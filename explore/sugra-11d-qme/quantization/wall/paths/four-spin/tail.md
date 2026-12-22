# The higher four-spinor terms at determinant nine

Take four ordered Dirac factors, no vectors, eighteen positive skew arguments and forty-five spatial derivatives. Use the resolution of the **actual** orthogonal coefficient, with the free presentation in homological degree zero. We compute the part with only first jets on the open paths, and either no cycles or any fixed collection of undifferentiated two- and four-form currents. The result is vanishing in the quotient by homological degrees zero and one on the page retaining linear joining and the leading momentum insertion. Thus in this range no higher resolution summand is required. Positive extra derivatives on currents are a separate question.

## The three families

Write $i$ for homological degree, $\nu$ for the transposed generator shape, $l$ for momentum order on three spinors after eliminating the fourth momentum, and $q$ for the number of gauge letters minus $i$. On the stated page $q=18$ requires $l=27-i$. For the traceless orthogonal type with columns $u\ge v\ge0$, use $p=(u+v)/2\le8$ and $b=(u-v)/2$. We include $u>8$.

Use the [generator filtration](../spin-ten/comparison.md#the-generator-filtration) with index $l+|\nu|/2-i$. Its lift works for four slots. Take the strict diagonal action and three complementary actions, and use the same projective homotopy on alternating lists of fresh inputs, zero with a diagonal input. The diagonal parameter in the generator quotient is zero because simultaneous substitution on the old labels uses a Gram entry. Only the three action differences on relative momenta remain. Gauge splitting, linear Gram extraction and one fresh first jet with no Gram entry are the preserving operations. Take gauge splitting first by filtering by $i+l$, then pass to the associated terms for the number of cycles. Joining to a closed current is omitted on this page. In the no-cycle resolution this is also the complex after eliminating the [exterior copy of the cycles](cap.md#the-higher-terms).

The [shifted sequence](finite.md#the-first-relation) gives the following higher terms, with $t\ge0$, $a\ge d\ge0$.
$$
\begin{array}{c|c|c|c}
 &\nu&i&|\nu|/2-i\\ \hline
 A &(18+t,17-u,v+1,1^t)&2+t&16-b\\
 B &(18+t,18-v,u+2,1^t)&3+t&16+b\\
 C &(19+a,19+d,u+2,v+2,2^d,1^{a-d})&5+a+d&16+p
\end{array}
$$
These change respectively one position after the second, the second and one later position, and two positions after the second. With three or more changes after the first entry the offset is at least twenty-four. The excess $e$ counts the number of letters beyond one per open path. If the current degree is $q_c$ then $q=|\nu|/2-i+e+q_c$.

The terms of degrees zero and one form a subcomplex. In the quotient take $A$, then $B$, then $C$ as successive subquotients. Indeed a linear extraction must delete two boxes, and an insertion must add two. At fixed $i$ the first row would decrease going from $A$ to either later family or from $B$ to $C$. For an extraction the same obstruction applies, or the second row would increase. Within $B$ it suffices to filter by $l$ and use joining alone. The calculation for [family C](double.md) uses both operations.

## The one-tail maps

Work in the [mixed highest calculation](cap.md#a-mixed-calculation-of-the-highest-coefficients) with first head $1$, two middle heads $2,3$ spanning $R$, and odd tail $\tau$. First quotient by all replacements of $1$ by the other labels, then take the simultaneous kernel of the two replacements $\tau\to R$. The cap $\Delta$ pairs $1,\tau$ with opposite signs in the two orders. At $t=0$ omit its outgoing map. This computes the Pieri test for the preceding member at $t>0$. The intermediate middle type is $(17-u,v+1)$ on $A$ and $(18-v,u+2)$ on $B$.

The linear cover of $A$ is nonzero by minimality and exactness. Indeed only the preceding member can occur, since the other candidate shapes would increase the second row or the minimum size. For $B$ at $t>0$ there is also a possible extraction into $A$ at the same $t$. If the linear cover of $B$ were zero this latter arrow would be nonzero by minimality and exactness. Its composite with the linear cover of $A$ would have to vanish. In that composite the two removed boxes of the linear cover are $(1,18+t)$ and $(3+t,1)$, incomparable to all boxes removed by the first extraction, which lie in rows two and three and columns from $v+2$ to $18-v$. Thus the composite is nonzero even after symmetrizing all Gram factors. To see this in the [seminormal argument](../spin-ten/second.md#compatibility-around-a-diamond), retain the assignment of the two isolated boxes to the first pair block before symmetrization. The other blocks are already symmetric. In the sum over positions of this block project it to the last position. Only moving the first block all the way to the end contributes. Every adjacent exchange with the isolated boxes has nonzero off-diagonal coefficient and every exchange is necessary to reach that projection. Distinct tableau assignments give distinct outputs. This contradiction proves the claim. On $B$ the individual tests give lower bounds on the ranks since there is just one internal outgoing edge per shape.

On $A$ the rotation of spin $8-p$ is identified with the middle labels. At fixed $b$ the middle types are **all** two-row types of degree $18-2b$ with last row positive, each with its full representation, since their differences are $2(8-p)$. The other rotation gives the binary representation of degree $2b$. By the [singleton calculation](radical.md) one can simultaneously normalize the insertions as appending a symmetric pair on $R$ and contracting a binary quadratic on the second rotation. In detail, on endpoint multiplicities a symmetric pair appended to $R$ induces the ordinary two-box Pieri map on each of these middle representations. It is nonzero before path specialization, by projecting the highest target to the highest source and its two fresh positions. Equivalently in the order $1,\tau,R$ remove two specified radical positions on the dual highest tensor, then project on $R$. The two orders are identified by the product of the replacements $\tau\to R$, with its common determinant shift, since each lower diagram contains the two-by-one rectangle. This product commutes with the cap and with adjoining a pair. The same scalar normalization argument using two successive insertions applies directly to the endpoint multiplicities: after keeping the maximal first-head and minimal tail counts there is one intermediate spin on each branching line, and the commutation of two fresh-pair operations fixes their relative products.

The normalizations may be made compatible with $\Delta$ at all $t$. Compare the square of an insertion and a linear cover, specifying the two **old** positions on which the Gram entry is taken. The two tests commute there because neither fresh label can be contracted. The true square commutes by the lift at linear Gram degree. The true composite is nonzero, since taking all fresh labels is injective on the irreducible generator after the old cover. Thus each cap ratio is independent of the insertion edge. At consecutive $t$ the insertion graph is connected, as in the last step of the singleton calculation. One common rescaling suffices at each level. The tested cap itself is nonzero on the raw quotient: in the reflected order its adjoint appends $1\otimes\tau-\tau\otimes1$ to a highest tensor. This is again a nonzero highest tensor. This fixes the comparison before restricting to paths.

## Three independent momentum directions

Here and in family $C$ the diagonal traceless actions of the four Clifford axes have a useful form. On the two copies of the spin-one representation use the three orthogonal axes in the self-dual and anti-self-dual two-forms. Products of corresponding left and right quaternionic units on $1,\mathrm i,\mathrm j,\mathrm k$ give the diagonal matrices with signs
$$
    (-,-,+,+),\qquad(-,+,-,+),\qquad(-,+,+,-).
$$
They span the diagonal traceless part. Thus after an invertible linear change of the three momenta, the insertion is
$$
              \sum_{\substack{1\le r\le3\\\text{axes}}} X_r\cdot\partial_{p_r}\,F_r(\partial_z).
                                                        \tag{1}
$$
The sum is over the three axes. Here the $p_r$ are the new momenta, $z$ is a binary variable for the spin $b$, $X_r$ are the three orthogonal singleton columns on $\operatorname{Sym}^2 R$, and the dot pairs the spatial direction against its dual derivative. In homogeneous coordinates $s,t$ on the dual binary space the corresponding quadratics can be taken as
$$
             F_1=s^2-t^2,\qquad F_2=\mathrm i(s^2+t^2),\qquad F_3=2st .
$$
Any two have no common projective zero. Choose the basis of $R$ so that after discarding $X_{23}$ the projections of any two $X_r$ onto $X_{22},X_{33}$ are independent. Indeed it suffices that the discarded line have three nonzero coordinates. It can also be chosen nonisotropic and hence is an allowed mixed pair in a basis of $R$.

## Resolving the coefficients

Use the [first-head chains and odd cochains](cap.md#a-mixed-calculation-of-the-highest-coefficients). Denote the chain counts of $1\to2,3,\tau$ by $k_2,k_3,r$, with $k_2,k_3\in\{0,1\}$ and $r\ge0$. Put $k=k_2+k_3$. For the two odd cochains use counts $j_2,j_3$ and $j=j_2+j_3$. Include the induced action on chains. The physical weights are
$$
     (18+t+k+r,\ A_0-k_2,\ C_0-k_3,\ t-j-r).
$$
For $B$ use $(A_0,C_0)=(18-v+j_2,u+2+j_3)$ and $e+q_c=2-b-j+k+r$. Positive first-head homology cannot enter: the remaining ordinary Schur diagram would have first row at least $18+t+2$ by the parabolic homology formula, whereas after evaluation with one odd label it is at most $18-v+j+1\le19+t$. The cochain projection here uses the required middle type, so this bound follows by Pieri with the symmetric $j$-th power. The atypical one-row diagram in the odd cohomology cannot give positive last weight. Thus we may bound by the displayed weights before the last ordinary projection.

For $A$ use the **entire** weight space
$$
          A_0+C_0=18-2b+j,\qquad e+q_c=2+b-j+k+r
$$
and extend the binary degrees to all $b\ge0$. Positive first-head homology is absent since the total remaining weight $18-2b+t$ is at most the first weight. After the first chains, the odd cohomology on every remaining diagram with positive second row gives exactly the desired kernel in degree zero. This follows from freeness over the two odd replacements. The remaining diagrams have just one row. In cochain degree $j$ their cohomology has no physical $\tau$ since the map from the $\tau$-linear part is multiplication by the nonzero pairing of the middle variables with the cochain variables. Thus $t=j$ and the endpoint shape is $(18+j,18-2b+j)$. The true degree-zero kernel with positive last row embeds as a subcomplex of the odd cochains after the first quotient. The cap and (1) preserve it. To bound its degree eighteen it suffices to exclude the extra quotient in degree seventeen, taking the odd cochains first there.

At that degree the extra shape just found uses nineteen first jets, with spatial shape $(9,9,1)$ by the three momentum strips. In two endpoint labels let $x,y$ be the counts of $11,12$ singletons. Twice the first-head count is at most $19+3x+y$ plus the number of triples. Doubletons have at most one first label. Each column $x,y$ uses at most two boxes in the first two spatial rows, and only one box is available below them, shared with triples. Currents can only reduce the bound. Hence twice the first-head count is at most $19+8+3=30$, a contradiction. This also excludes the artificial end $b>8$ in the comparison. All extensions are finite at fixed spatial weight, since $t\ge j+r$, the jet count bounds the first weight and $18-2b+j\ge k$.

It is therefore enough to compute the total complex at fixed odd cochain counts, retaining the cap, the first-head chains and, for $A$, (1). The comparison in this order follows by filtering first by the odd cochain degree. The first-head resolution and the induced cochain action commute with both operations.

## The seven-dimensional skew block

Write $U$ for the two labels $1,2$. Set aside the pure singleton columns $X_{22},X_{33}$, of counts $c,w$. Keep $X_{11},X_{12}$ as the active exterior columns, $B_1,B_2$ with ends $1,\tau$ and $2,\tau$ as commuting columns and $D$ as the $12$ doubleton. Mark all other paths. First filter by $k_3$ and omit the entire $1\to3$ lowering. No other retained operator uses that chain. Count it as a passive length-zero factor with ends $\tau,3$. This order matters since applying the lowering to $X_{13}$ could otherwise produce a pure $X_{33}$ before the cost comparison.

For a path of length $m$ use cost $m-n_U+2n_3$, where $n_U,n_3$ count the indicated ends. Use cost zero on the two active exterior columns, cost one on either pure column and one per momentum entry. The zero-length mark has cost two. The other chain variables have cost zero. The total cost never decreases. A preserving joining must remove an active singleton since the cap removes one $U$ and one $\tau$. The $1\to\tau$ lowering must likewise use an active singleton. The $1\to2$ lowering acts on every block except for the discarded term $X_{12}\to X_{22}$. In (1) the $X_{23}$ component has strictly greater cost and drops out.

After dividing by the two exterior tops use ten omissions $\chi^{i1},\chi^{i2}$, in order from $X_{12},X_{11}$ with the orientation and double multiplicity absorbed. For the $1\to\tau$ commuting chain variable $z_0$ the unmarked differential is
$$
        d B_{1,j}=\chi^{i1}D_{ij},\qquad
        d B_{2,j}=\chi^{i2}D_{ij},\qquad
        d z_0=\chi^{i1}B_{2,i}-\chi^{i2}B_{1,i}.
$$
These are exactly the [seven-dimensional rectangular equations](../spin-ten/first.md#the-seven-dimensional-skew-matrix). The $1\to2$ chain acts by the ordinary lowering on the two columns, their omissions and the labels $U$ of marks. The other operation wedges direction $i$ onto a mark after changing its tail to $2$ for $\chi^{i1}$ and to $-1$ for $\chi^{i2}$, where the minus denotes the negative of the first basis vector. This is the invariant alternating tensor on the two columns. It follows by joining to $X_{12}$ or $X_{11}$ with the same relative multiplicities as for $B_1,B_2$. The zero-length factor has no differential. On the second slot the extra sign is $-(-1)^{|\mathrm{first\ slot}|}$ as in the [marked action](../eleven-scalar/#the-complex-at-fixed-cost). Rescaling each successive length along the mark changes absorbs the common factors.

The pure columns and momenta are now separate. Compute the remaining operators first. The $1\to2$ chain may be taken on the rectangular and marked cohomology by ordinary two-label complete reducibility, since both differentials are equivariant. Filter the marks by their tail count. This gives the rectangular cohomology and then its first one-box differential. The selected pieces are still tensor products with the pure columns and momentum variables, with their indicated total degrees. Thus upper bounds on the spatial types of the cohomology of the marked calculation suffice before (1).

## Counts and ranks

Let $H$ count omissions. Among marks of length at least two let $M$ be their number, $E$ the sum of length minus one, $W,Z$ the tail and third-label counts. Let $y$ count $X_{13},X_{23}$ together and $V$ count the commuting $3,\tau$ column. Write $\beta=b,\ q'=18$ on $A$ and $\beta=-1-b,\ q'=19$ on $B$. Then $A_0+C_0=18-2\beta+j$. The open doubleton degree minus $r$ and the weight equations are
$$
\begin{aligned}
 d_0&=q'-16+\beta-j+k-E-q_c,\\
 H&=c+w+y+d_0+M-W-8+\beta-j,\\
 G&=A_0-k_2+H-5-2c-d_0\\
  &=5-\beta-k-c-w-V-Z+M-W .
\end{aligned}
$$
Here $G$ is the second-column weight including the marked labels $2$. For example, the second column in the unmarked representation counts the omissions of $X_{11}$, the $B_2$ entries and the $z_0$ factors. These equations follow by counting the $2$ labels and subtracting the total $U$ count from the letter count. The actual $t$ is the tail count plus $j+r$, imposing no further cutoff.

Use the [paired-row formula](../spin-ten/first.md#the-seven-dimensional-skew-matrix), with positions starting at zero. For $\lambda=(z_1,z_1,z_2,z_2,z_3,z_3,0)$ choose five positions $I$ and let $J$ be the two others. Then
$$
\begin{aligned}
 H&=\sum_{\substack{0\le s\le4\\\text{selected rows}}} (I_s-s),\qquad
 d_0=\sum_{\substack{0\le s\le4\\\text{selected rows}}}\lambda_{I_s}-z_1-z_2-z_3,\\
 \alpha_s&=\lambda_{I_s}+s-I_s+2,\qquad
 \gamma_s=\lambda_{J_s}+s-J_s+5 .
\end{aligned}
$$
The sums are over the selected spatial rows. In particular $G$ minus the marked second weight lies between $\gamma_1$ and $\gamma_0$. If the marks have $L$ ends in $U$, the difference $2G-|\gamma|-L$ is nonpositive at $k_2=0$ and nonnegative at $k_2=1$, with absolute value at least $\gamma_0-\gamma_1-L$.

For finiteness use $M-W-Z\le E/2$, since each marked doubleton has at least one tail or third label. If both first rows of $\lambda$ are omitted, $H=10$ and $\gamma_1=5+z_1$. Thus
$$
        -d_0\le z_1\le-\beta-k+E/2,\qquad
                E/2+q_c\le q'-16-j .
$$
Otherwise $d_0\ge0$ and $z_1\le9$ by the first spatial row. These bounds justify the finite ranges in the [test](tail.py), including negative $d_0$. On $A$, $j\le4+b$ and $18-2b+j\ge k$ give $b\le22$ in the physical chain calculation.

For the low binary degrees and for $B$, use horizontal Pieri for the three momenta and the $3,\tau$ strip, vertical Pieri for exterior columns. Allow separate columns also for each current. Let $\sigma$ be the spectator type of the momenta, pure columns and currents. The total mark and spectator type must be $\mu=(9-\alpha_4,\ldots,9-\alpha_0)$. In the highest spectator coefficient impose the four simple raising powers $\sigma_i-\sigma_{i+1}+1$ on the marks and the appropriate two-label highest or lowest equation on the marks with $\gamma$. These give the [highest coefficient equations](../eleven-scalar/#rank-verification).

The [first one-box differential](../eleven-scalar/#the-first-differential) exchanges adjacent equal paired lengths across a selected and unselected position. Use its spatial recursion and wedge sign unchanged. On the two-column factor put $a=\gamma_0-\gamma_1$ and write the symmetric part as $x_0^{a-h}x_1^h$. For a new basis vector $x_i$, projection to the first row is multiplication. Projection to the second row is contraction by the alternating form with factors $-h/a,(a-h)/a$ for $i=0,1$. This fixes the coefficients in the test. All outputs in a common shuffle and mark monomial are added. The nullity of the highest equations together with this outgoing map over a test field bounds the characteristic-zero nullity from above. The replay also checks the square of the outgoing operation on every input. No lifting of a modular primitive is needed.

The [ranks](tail.log) at both primes are
$$
\begin{array}{c|c|r|r|r}
 &b&\mathrm{blocks}&\mathrm{inputs}&\mathrm{outgoing\ rank}\\\hline
 A&0&0&0&0\\
 A&1&168&237&145\\
 B&0&2&2&2\\
 B&1,2&0&0&0
\end{array}
$$
The ninety-two possible residuals on $A$ all have $j=k_2=q_c=0,\ c=w=1$, and
$$
                 \sigma=(\sigma_1,\sigma_2,\sigma_3,2,0),
                             \qquad \sigma_3\ge3
$$
using one-based rows here. This finishes $B$.

## The two projected columns and all three momenta

In the dual of (1) use multiplication by the three quadratics. At fixed other factors the differential in the two pure columns is
$$
               \sum_{\substack{1\le r\le3\\\text{axes}}} F_r(z)\,
                      p_r\cdot\partial_{\overline X_r},
$$
where $\overline X_r$ specifies the projected direction in the two-column plane. It reduces total pure-column count $n=c+w$ by one and raises $b$ by one. In particular $b+n$ is fixed. Both exterior columns, with every distribution of their total degree, occur since the calculation uses the entire middle weight space and they have the same cost. All other operators are independent of these two columns.

For $b=1$ the residual highest space just found has a direct primitive. A highest polynomial on the momenta and the two odd columns $x,y$ of type $\sigma$ is a linear combination of products of flag minors with column lengths $\sigma^\top$. This follows by applying column alternation and row symmetrization to labelled tensors, then imposing exterior symmetry in the two odd species. Each of the two height-four minors needs an odd column because there are just three momenta. Thus each uses the three momenta and one odd column. The additional height-three minor is a determinant of the three momenta. For a chosen $r$, replace $p_r$ in that height-three minor by an odd column evaluating to one under $\partial_{\overline X_r}$. The differential on either height-four minor vanishes by repetition. In the replaced minor the other two directions also give repetitions. Hence the image is the original product times $F_r$ up to the common exterior ordering sign. The three quadratics span the binary forms of degree two. This eliminates every possible residual.

For $b\ge2$ replace the binary powers by line bundles $\mathcal O(2b)$ on the projective line, at cochain position $b$, temporarily extending to $b<0$ with the same fixed $b+n$ and fixed combined spatial size. At every projective point the matrix of the two odd derivatives into the three momentum columns has rank two. Indeed at most one quadratic vanishes and any two projected directions are independent. Locally the polynomial Koszul homotopy therefore leaves only $n=0$ and a single free momentum strip. Taking sections first recovers the actual dual complex on the degree-zero row, with no terms from $b<0$. The only possible higher incoming arrow to this row is from $H^1(\mathcal O(2b-4))$, zero at $b\ge2$. There is no higher outgoing arrow. Thus a class at the tested $b$ must survive to hypercohomology. Taking the local Koszul differential first, the sole possible position is $b+n$. Since cohomological sheaf degrees are nonnegative this requires $n=0$ at the tested position itself.

It remains to rule out this one-strip term at $q=18$. Four spatial rows must already be full without the free momentum. Set $c=w=0$ and put $E'=E+q_c$. Then
$$
\begin{aligned}
 Z&\ge\max(0,2M-W-E'),\\
 V&\le \min\big(9,\ 18-2b+j-k-y,\
       5-b-k+M-W-Z-\max(0,y-5)-\gamma_1\big).
\end{aligned}
$$
Indeed at least $y-5$ mixed singletons have second label $2$. The sum on those four rows is bounded by
$$
               \alpha_0+\alpha_1+\alpha_2+\alpha_3+
                            E'+M+V+\min(8,y).
$$
The [enumeration](tail.log) gives a strict upper bound below $36$ in all $73\,626$ profiles, including the extension through $b=22$. Hence $A$ vanishes as well.

Run
~~~sh
python3 -IB tail.py | cmp - tail.log
python3 -IB tail.py 1013 | cmp - tail.log
~~~

## A single degree-sixteen coefficient

In particular, keep one undifferentiated closed two-form in the second copy of the [current resolution](plane.md#separating-the-active-factors). The no-cycle factor then has effective gauge degree sixteen. Pairing it with this form at determinant nine is precisely $q_c=2$ in the argument above. Taking the current as a separate tensor factor is valid throughout because the caps only join open paths. Hence the higher resolution quotient vanishes on all these linear types. In the degree-zero transport bound for a single two-form the same assertion applies after volume-preserving straightening. The degrees zero and one of the resolution still require their own calculation.
