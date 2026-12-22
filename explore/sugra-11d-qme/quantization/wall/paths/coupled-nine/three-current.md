# Three differentiated currents in the doubleton equation

At determinant nine take six copies of the closed two-form $D$, with an exterior two-form mark at the point. In the subcomplex of differential polynomials using at most **three** copies of $D$ above Taylor order zero,
$$
                            H^5(d_X)=0 .                            \tag{1}
$$
No further bound on the orders of those three copies is used. This extends the [two-current result](two-current.md). In the [sourced equation](secondary.md#the-sourced-coefficient) it suffices to prove the point primitive modulo this subcomplex. The comparison with the actual spinor equation and the terms involving four or more differentiated copies are separate questions.

Use the [polarization resolution](five.md#linear-slots) with the same $s$, $n$, $\lambda$ and vector degree $h=8-s$. In each term the [fivefold](five.md), [fourfold](four.md) and [threefold](triple-slot.md) arguments give a relative representative zero on any three quadratics. It remains to remove the last two restrictions. We continue to write $Q=L_2$ and use $L_i$ for the divergence-free fields of Taylor order $i$.

## Six ordinary arguments

Let $G(X,Y)$ be the restriction to two quadratics. The remaining arguments are $6-s$ vectors and $s$ current slots, with vector orders at least three. Compatibility on the kernel of the alternating triple bracket holds on full jets, since a quadratic acting on a constant gives a linear field. We solve
$$
 G(X,Y)=\mathcal L_X U(Y)-\mathcal L_Y U(X)+V([X,Y]),               \tag{2}
$$
where $\mathcal L$ acts on the six ordinary arguments. Keep a vector as the active fifth row. Freeze another vector at its highest Taylor order, leaving five moving rows. Initially use unrestricted one-form polarizations for the potentials in $p\wedge\varepsilon$.

At active order $m\ge3$ the fifth weight $d$ before counting the distinguished fields satisfies $1\le d\le14$. Indeed two quadratics add at most two fifth upper labels and $\lambda_1+4+1\le14$, allowing four moving spectator outputs and one frozen output. For $1\le d\le13$ use the [ordered leading test](../eight-transport/descent.md#one-frozen-taylor-field). For $d=14$ use the [full leading equations](../seven-transport/#removing-the-double-contraction), retaining the corresponding horizontal weights. At that value every active order already exceeds three. This gives (2) on the chart with $U$ of active order at least four.

Apply the [removal of determinant poles modulo a bracket](../eight-transport/descent.md#removing-poles-modulo-a-bracket). The potential pairs are free in this calculation. Their corrections use only first derivatives, the Hessian coefficient for the determinant is unchanged, and the row used in the minimum-order argument is a vector. Thus the normality, logarithmic decomposition and horizontal restriction in that proof give polynomial $U$ at the chosen frozen order. The action on the frozen argument decreases its order by one and preserves the active order. Descending through order zero gives (2) on the six full arguments.

Restore the [gradient conditions](three.md#extension-and-lower-restrictions) one slot at a time. Replacing a potential by its momentum changes it to a scalar slot. The corresponding restriction $U_0(X)$ obeys single-insertion compatibility because the left side of (2) vanishes on this replacement. Freeze this scalar at highest degree. For $U_0$ of active order at least three the five moving rows need $2\le d\le13$, since a scalar has no output. The [single-insertion test and Hessian argument](../seven-transport/#removing-the-single-contraction) followed by descent in scalar degree give $U_0(X)=\mathcal L_X T$ with active order at least four in $T$. Such $T$ is unique, since the lowest active coefficient of an invariant would vanish on $[Q,L_{m-1}]=L_m$. Thus $T$ respects all previously restored gradients and vanishes at scalar degree zero. Lift to a one-form slot by differentiating in that scalar momentum in the direction of its polarization and dividing by the positive homogeneous degree. Euler's identity gives the required restriction. Subtracting the action on the lift preserves (2) up to the bracket term. After each subtraction $U$ retains active order at least three. Recover $V$ by bracket surjectivity.

## Constant and linear arguments

First keep the vector slots ordered. With one ordinary vector other than the active one set to $c\in L_0$, write $A(X,c)=U(X;c,-)$. The [constant-slot equation](../eight-transport/descent.md#extending-the-single-distinguished-quadratic-in-1) is
$$
 \mathcal L_X A(Y,c)-\mathcal L_Y A(X,c)
   +B(Y,[X,c])-B(X,[Y,c])+E([X,Y],c)=0 ,
$$
with $B,E$ from the linear restriction and the bracket term, up to signs. Here $\mathcal L$ acts on the other five arguments. Treat $c$ as a distinguished vector label. The remaining spectator weight satisfies $2\le d\le13$ by $n-s\ge2$ and $\lambda_1+4\le13$. The [ordered test](triple-last.cpp) imposes zero below active order three on $A$. Stacking that condition and the equations with independent incoming and Jacobi coordinates gives
$$
\begin{array}{c|rrr}
 d &\text{incoming}&\text{Jacobi}&\text{joint rank}\\ \hline
 2&16&280&11320\\
 3&84&280&11320\\
 4,\ldots,13&116&280&11320
\end{array}
$$
Here $11320=4(70\cdot5+70\cdot24+160\cdot5)$ counts every entry of $A,B,E$. The incoming rows are the restrictions of
$$
                U(X;c,-)=\mathcal L_X T_0(c,-)+T_1([X,c],-) .      \tag{3}
$$
Select by active order in the leading equation, projecting away any incoming terms of lower order. This is possible since each homogeneous horizontal weight fixes the active order. The action on $T_0$ uses one more active order and the linear substitution on $T_1$ uses the same order. Thus the ordered filtration proves (3). Both coefficients are polynomial, since apart from the $s$ potentials they cost zero and one inverse determinants respectively. Any other vector order $l$ in them satisfies $l+s\ge n$ and $l+1+s\ge n$ respectively, so the minima are two and one.

The active constant restriction was zero already. Average (2) and these decompositions over the vector placements with alternating signs and over the current placements symmetrically. Support $T_0$ on exactly one constant and subtract its action, with the bracket term of (2) adjusted by the Lie identity. This removes its contribution to (3) since $T_0$ has no linear or other constant input.

To extend $T_1$ check an extra linear input. Evaluate (2) at constants $c,c'$ with commuting $X,Y$. The symmetric part $S$ of $T_1$ in the two linear fields satisfies
$$
           S([X,c],[Y,c'])=S([X,c'],[Y,c]).
$$
At the four remaining momentum rows the missing fifth count required is at least two. Thus both linear fields must be $z^5 e_i,z^5 e_j$ with $i,j$ horizontal. Choose distinct horizontal labels $k,l$ outside $i,j$. Take $X=z^5z^k e_i$, $Y=z^5z^l e_j$, $c=e_k$, $c'=e_l$. The right side vanishes and the left side tests the desired entry. Hence $S=0$. Extend $T_1$ by alternation on every linear placement and zero on constants. Subtract its action with the sign giving (3). Now $U$ vanishes on constants.

The algebraic part of the constant equation then gives
$$
                       U(Y;L,-)=P([Y,L],-)
$$
on ordinary linear $L$. Indeed with $A=0$ only the 280 independent Jacobi changes remain. The coefficient $P$ has no further constant, by $[Q,L_1]=Q$. With another linear input $L$ we have $P([Y,L];L,-)=0$ by ordinary alternation. A generic traceless diagonal $L$ acts invertibly on $Q$, since none of the weights of a quadratic is zero on traceless diagonals. Conjugacy and density give zero on every further linear field.

At two linear fields $L,L'$ and commuting $X,Y$, equation (2) gives for the symmetric part of $P$ on two quadratics
$$
              S([X,L],[Y,L'])=S([X,L'],[Y,L]).
$$
The [commuting-pair test](triple-last.cpp) has rank $2485=\dim\operatorname{Sym}^2 Q$. Thus $P$ alternates on quadratic placements and extends with no constant or linear input. Subtract its action to remove $U(Y;L,-)$.

With an ordinary linear field in (2) the [rank 8740 test](../eight-transport/descent.md#extending-the-single-distinguished-quadratic-in-1) now gives $U(Y;Z,-)=T([Y,Z],-)$ on an ordinary quadratic $Z$. This alternates between $Y,Z$ and is zero on a further quadratic by the [rank 11200 test](../seven-transport/#removing-the-double-contraction). Thus $U$ extends to a relative primitive on one or two quadratic arguments. Its boundary removes the action terms in (2) modulo a bracket, since terms bracketing ordinary arguments also factor through $[X,Y]$. The rank 11200 and 12880 tests there remove the remaining bracket term by extension on cubic arguments.

## Seven ordinary arguments

The single restriction now has seven ordinary arguments with every vector order at least three. Freeze two other vectors at highest total order with a vector still active. The fifth weight before the insertion satisfies $2\le d\le15$ using $\lambda_1+4+2\le15$. Use the [single-insertion argument](../seven-transport/#removing-the-single-contraction) on the five moving rows, retaining the gradient conditions. The Hessian pole calculation and descent in the total frozen order give a polynomial primitive of active order at least four.

The [constant-field argument](../eight-transport/descent.md#the-last-contraction) applies before alternation. At the lowest active order only the chosen vector moves, so all potential rows are spectators. It forces the primitive to vanish on each constant. After alternation and current symmetrization the single equation evaluated at constants, linears and quadratics gives successively vanishing on $[Q,L_0]$, $[Q,L_1]$ and $[Q,Q]$. These span all linear, quadratic and cubic fields. The relative primitive therefore removes the last contraction. Generation by linear and quadratic fields finishes the four vector degrees $8-s$. The exact sequences of the polarization resolution now give (1).

Run the [two-prime replay](triple-slot.sh) and compare with [its record](triple-slot.log). The leading and exchange tests use the [normalized bases and elimination](../eight-transport/#replay) and the [Lie-chain ranks](five.md#certified-bracket-relations). The new pole test differentiates at most twice, with exponents between $-2$ and $17$ before differentiation. The integer coefficients from a cycle of residue less than 1013 and a doubled quadratic remain within $2\cdot1013\cdot17^2$ per differentiated monomial before sparse reduction.
