# Four strict fields, two free adjoints and two frozen waves

Use the [two-wave frame](../one.md#two-frozen-adjoint-fields) with determinant exponent ten, linear first row $t$ and frozen rows $P,Q$. The two free adjoints are ordered. Use $s$ for the sum of Taylor orders minus one on each of the six unfrozen arguments. The frozen orders $p,q$ and the unfrozen weight $w$ at polarizations $U=e_i,V=e_j$ obey
$$
  p+q=31-s,\qquad
  w=(10,10,10)-(1,p,q)+e_i+e_j,\qquad
  i\in\{1,3\},\quad j\in\{1,2\}.
$$
Here $e_i$ in a weight is a unit triple. The [strict bounds](../strict/) allow a leading class only for $s=4,5,6,7$. We exclude all of these in the polynomial complex.

## Outgoing equations

For the part $d_j$ of the differential raising $s$ by $j$, $d_0$ acts on unfrozen fields alone. Each $d_j$ for $j>0$ acts on a frozen wave by a strict field of order $j+1$. As in the [frame argument](../../ten/two-waves.md#evaluation-in-a-frame), a full polynomial cocycle gives a solution in the enlarged frame. There is freedom to remove a preserving boundary in any weight by subtracting a full boundary, which changes only this and higher weights. In the frame first eliminate independent incoming coordinates in each weight by such changes.

For successive pieces $F_s$ impose
$$
 \begin{aligned}
 d_0 F_4&=0,\\
 d_0 F_5+d_1F_4&=0,\\
 d_0 F_6+d_1F_5+d_2 F_4&=0,\\
 d_0 F_7+d_1F_6+d_2 F_5+d_3 F_4&=0 .
 \end{aligned}
$$
Use only $w_1\ge10$ in the last equation. Eliminate the preserving pivots at each step. Include both frozen actions on the same target before solving. The [worker](frame.cpp) uses the ordinary Taylor monomial bracket, including merges into either free labelled field. The [ranks](check.log) at both $1009$ and $1013$ give $32,182,202$ free coordinates at $s=4,5,6$, respectively, before imposing the residual rows. The nullities on these coordinates for three choices of initial weight are
$$
\begin{array}{c|rrr}
 \text{equations imposed}&4&5&6\\\hline
 s\le5&409&384&202\\
 s\le6&206&206&202\\
 s\le7,\ w_1=11\ \text{at seven}&58&58&54\\
 s\le7,\ w_1\ge10\ \text{at seven}&4&4&0
\end{array}
$$
In particular the full projected rank is $416-4=412$. Separately, with first weight seven, retain all its $56$ free directions and impose $d_0 F_8+d_1 F_7=0$ only at $w_1=11$. The projected rank is $56$.

## Rank bounds over the rationals

For the ordinary coordinates the selected incoming and outgoing minors remain nonzero over the rationals. Keep the incoming coordinate conditions and the selected pivot equations. Every independent residual row after elimination increases the joint rank. In the last weight of each run the correction is an auxiliary variable. Projecting a kernel off auxiliary columns subtracts the joint rank and adds the rank on those columns alone. The latter rank must therefore be exact.

Use [integer brackets](rational.py) on the entire indicated weight spaces. The two ranks adjacent to strict degree four give
$$
\begin{array}{c|r|r|r|r}
 w&\text{dimension}&\text{incoming}&\text{outgoing}&\text{cohomology}\\\hline
 (13,-3,-3)&78&0&76&2\\
 (13,-2,-4)&50&0&50&0\\
 (12,-2,-3)&1065&254&808&3\\
 (12,-1,-4)&558&108&450&0
\end{array}
$$
At $s=7$ the first part cannot exceed $7+6=13$. The second row excludes any higher transverse type at first part thirteen, since every such type has weight $(13,-2,-4)$. The two copies of $(13,-3,-3)$ therefore contribute two copies to the third row by simple lowering. At first part twelve the fourth row excludes all higher transverse types there. This leaves one copy of $(12,-2,-3)$. For the auxiliary rank one must include first part thirteen in this frame calculation even though a polynomial leading class has first part at most twelve.

The [check](certify.py) compares the weight multiplicities of these three copies with the remainder after the two modular ranks at every weight-seven correction. They agree separately in all cases. At every used weight-eight correction the two modular ranks already sum to the dimension. Thus the auxiliary ranks are exact in both tests. This establishes the nullity upper bounds without lifting a modular solution.

## The four polynomial boundaries

The two genuine degree-three classes at $(9,-2,-3)$ from [the preceding calculation](../one.md#strict-ranks-at-first-part-nine) give two directions at each of $q=13,14$ with $U=e_3,V=e_2$. In the ordinary weight spaces the rational checks give
$$
 \begin{aligned}
 (9,-2,-3)&:\quad 34-0-32=2,\\
 (9,-1,-4)&:\quad 13-0-13=0 .
 \end{aligned}
$$
Interchanging the two transverse directions gives the other weight $(9,-3,-2)$. All nine derivatives on the five unfrozen inputs are in direction one. All their components are transverse. For the matrix $M$ of the three rows $t,P,Q$, the frame extension multiplies the two frozen polarizations by $Q(U)P(V)$. Each derivative direction becomes $M^{-1}e_1$. The vector $\det(M) M^{-1}e_1$ is polynomial in $P,Q$ alone by the cofactor formula, and each transverse output is evaluated by $P$ or $Q$. Of the ten determinant powers exactly one remains, linear in $t$. Hence all four extensions are polynomial cocycles of $d_0$ before taking their full differential.

The [quadratic action](../one.md#two-frozen-adjoint-fields) on these classes has projected ranks $2,4,4$ in order of output $q=12,13,14$. Their four full differentials therefore give independent solutions already leading at weight five. They lift to the equations through seven by the square-zero identity. This lower bound saturates both four-dimensional kernels in the last line of the table. It excludes a leading weight-four class and accounts for all leading weight-five classes by polynomial boundaries. At weight six the upper bound is zero. The separate weight-seven test finishes the proof. At every stage a zero leading frame class is a polynomial preserving boundary by injectivity on the preserving page.

## Replay

Use Python with python-flint and a C++20 compiler.

~~~sh
python3 -IBu certify.py | diff - check.log
~~~
