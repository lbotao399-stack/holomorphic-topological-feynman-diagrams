# The lower restrictions at fifth row five

Use the [point transport notation](../seven-transport/#relative-representatives-and-the-contraction-equations) with
$$
                       \lambda_5=5,\qquad \lambda_1\le8 .
$$
If an invariant relative closed eight-cochain vanishes on four quadratic insertions, it is exact. This statement starts **after** removal of the fourfold restriction. It applies to $(8,6,6,6,5)$ and $(7,7,7,5,5)$. Use exponent five and ordinary auxiliary vectors with Young symmetry $\lambda-(5^5)$.

## Triple restriction and an extra low argument

The [ordered triple calculation](README.md#three-quadratic-arguments-on-five-ordinary-slots) still applies. At $d=5$ the [additional rank](five.log) has
$$
             21548+148637=13923+5488+150774 .
$$
The larger $d$ are already covered. In (1) of that calculation the five ordinary slots of $U$ have order at least one and those of $V$ at least zero. All calculations take place on full jets, so the decomposition is valid before restricting to positive fields.

For one additional linear slot $L$ in $U(Y,Z)$, the four-momentum frame needs five lower fifth indices. This forces two pure squares $Y_j=(z^5)^2 e_j,Y_k=(z^5)^2 e_k$ and $L=z^5 e_l$ with horizontal outputs. Take $i$ outside $\{j,k,l\}$. The four commuting fields used in the [diagonal argument](README.md#extending-the-two-quadratic-slots) still commute with this linear slot in place of the third square. The double correction bound is four, while the diagonal has magnitude at least five. Therefore $U$ vanishes on this slot.

The extra quadratic slot requires a separate test. At four ordinary momenta put
$$
                        P(Y,Z,W)=U(Y,Z)(W,-).
$$
Only $Y,Z$ are initially skew. Equation (1) on $W$ has zero left side since the fourfold restriction vanishes. Hence the cyclic sum on $X,Y,Z$ of $\mathcal L_X P(Y,Z,W)$ annihilates the common kernel of
$$
 \begin{split}
 X\wedge Y\wedge Z\otimes W
         &\longmapsto \Psi_3(X\wedge Y\wedge Z)\otimes W,\\
 X\wedge Y\wedge Z\otimes W
         &\longmapsto [X,W]\otimes Y\wedge Z+
                         [Y,W]\otimes Z\wedge X+[Z,W]\otimes X\wedge Y .
 \end{split}                                                       \tag{1}
$$
The first map accounts for the cubic term in the decomposition. The second accounts for the Lie actions on $W$ itself. In the cyclic sum here only the four ordinary slots move.

We may change $P$ by
$$
                 R([Y,Z],W)+S([Y,W],Z)-S([Z,W],Y),                 \tag{2}
$$
where $R,S$ take a cubic and a quadratic in addition to four ordinary slots. Indeed the first term is a bracket change of $U$, while the second pair comes from the alternating action on an array with one quadratic and five remaining slots, supported on a cubic in one of the five. Both change the triple restriction equation only by terms through $\Psi_3$. At the four-momentum frame the cubic and quadratic must be pure vertical powers with horizontal outputs. They supply the five required lower fifth indices, and the ordinary vector and auxiliary labels must be horizontal. The [completing-row construction](../seven-transport/#three-insertions-at-four-momenta) extends every such ordered array with ordinary orders at least five, using the five last inverse columns. This justifies both changes without further low overlaps.

For any horizontal outputs $u,k$ choose the first horizontal $j$ distinct from both. Let $Z=z^j z^5 e_u$. The entries
$$
                P(Y_j,Z,Y_k),\qquad P(Y_j,Y_k,Z)
$$
detect respectively $R((z^5)^3 e_u,Y_k)$ and $S((z^5)^3 e_u,Y_k)$ since $[Y_j,Z]=(z^5)^3 e_u$ and the other brackets vanish. Normalize these entries to zero with (2), first on ordered arrays. One may impose the conditions before alternating the four ordinary slots and projecting onto the auxiliary tensor type, because the final equality of $P$ with (2) is preserved by both operations.

Take row four as active, leaving the fifth direction vertical. In the [ordered filtration](../seven-transport/#ordered-five-momentum-calculation) replace the active label five by four. Filter by row-four order increasing, then by the active weight $d$ of the three spectator polarizations and auxiliary arguments including the determinant, decreasing. Thus $5\le d\le11$. The leading operator uses only the row-four Hessian and row-four polarization correction. A matrix unit changing a spectator label to four comes from higher $d$ and drops out. On the three inserted fields the full matrix units are retained.

At fixed order and $d$ treat one vertical spectator label first, then none. The total quadratic charge must be five plus the number of vertical vector labels. The [calculation](tagged.cpp) gives the following two tests.

* With one vertical spectator only three pure squares and a horizontal active polarization occur. The number of entries is $3\binom42\cdot4=72$. The [integer relations](tagged.py) in (1) alone give full rank.
* With no vertical spectator there are $3(\binom42\cdot16+4\cdot16\cdot4)+\binom42\cdot4=1080$ entries. The $2\cdot3\cdot4^2=96$ normalized coordinates and the shears $R_{5j}$ for $j=1,2,3$ have joint rank 312. For these shears a spectator term produces one vertical spectator, already handled at the same order and $d$. The shear inputs have three pure squares and horizontal labels. Thus the shear changes only the active polarization and the square labels in the remaining test. Adding (1) gives rank 1080.

These ranks hold at every indicated $d$ and both primes. The equations are homogeneous in the active row degree since they differentiate just that row, and the three shear directions avoid it. This proves $P=0$ after the changes, so the two quadratic arguments of $U$ extend to an alternating primitive.

## Cubic overlaps

Use the [two cubic-slot tests](README.md#two-cubic-slot-tests) with minimum charge five. The additional [extension computation](extend.cpp) yields
$$
 \begin{array}{c|r|r|r}
   &\text{coordinates}&\text{tests}&\text{independent incoming rows}\\\hline
   \eta &7065+5824&33160&74+144\\
   S &14300&223954&720
 \end{array}
$$
Both stacks have full column rank. In the first row 144 of the incoming rows come from Jacobi. The symmetric pairing $M$ on two cubics obtained there vanishes on any additional argument of order at most three: $3+3+3<10$, the required count in two missing directions. Thus it extends as before.

In the second test we must allow one more cubic in the ordinary slots of $R$. To verify its alternation, use the notation of (3) in the [triple proof](README.md#two-cubic-slot-tests). For cubics $A,B,C'$ and a quadratic $X$ the cyclic sum on the cubics of $S(X,A,B)(C',-)$ is zero by alternation of the ordinary slots of $V$. Consequently
$$
  \sum_{\mathrm{cyclic}\ (A,B,C')}
       \big(R([A,X],B)(C',-)+R([A,X],C')(B,-)\big)=0 .
$$
Take the three ordinary momenta as the first three coordinate covectors. The two missing directions require ten lower indices. In $R(L_4,L_3)(L_3,-)$ this saturates $4+3+3$. Thus the three fields have horizontal outputs and monomials entirely in $z^4,z^5$. For any required quartic $p q e_j$ with $p,q$ quadratic monomials in these two coordinates, take $X=p e_i$, $A=z^i q e_j$ for horizontal $i\ne j$. Then $[A,X]=-p q e_j$ while $[B,X]=[C',X]=0$. The cyclic identity gives precisely the required alternation. This makes the Jacobi correction on the cubic slots well defined. The remaining steps remove the triple restriction as in the degree-eight proof.

## Lower restrictions

All [double and single tests](descent.md) apply in the same ranges with the additional ordinary weight $d=5$ in the constant-slot calculation. The [extra rank](five.log) is again 11320 with 116 incoming and 280 Jacobi rows. The arrays on one constant, linear field and quadratic field have five other orders at least five, four and three respectively, sufficient for their use in the gauge changes. Finally $U(X)(Y,-)=T_3([X,Y],-)$ can now have one additional quadratic $Z$. This value is alternating in $X,Y$ by the bracket and in $Y,Z$ by the already alternating ordinary slots. The [rank 11200 bracket identity](../seven-transport/#removing-the-double-contraction) gives zero. Thus the extra slot causes no ambiguity. The final single-contraction proof uses only the lower bound four on the selected momentum order of the primitive, unchanged here.

Run the [additional replay](five.sh) beside the [degree-eight replay](replay.sh). The distinguished-slot tests use relations of length at most seven checked over the integers. Each coefficient has magnitude at most 96 before the four doubled quadratic expansions. At most two matrix units act, with scalar at most eleven. All modular pivot and residual conventions are as in the degree-eight replay.
