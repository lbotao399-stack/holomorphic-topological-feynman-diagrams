# Three quadratic insertions at three differentiated currents

Use the [linear resolution and bounds](five.md#linear-slots) after the [fourfold reduction](four.md). We prove that the representative can be made zero on **three or more quadratic fields** in each of the four terms. There are five ordinary slots at this step, $5-s$ vectors and $s$ closed two-forms.

## The ordered equation

Let $J$ be the restriction with three quadratics. Use $Q=L_2$ for quadratic divergence-free fields, $L_j$ for Taylor order $j$, and $K_j$ for the kernel of the alternating bracket $\Psi_j$ on $\Lambda^jQ$, with $K_1=Q$. Write $D$ for the alternating Lie action on ordinary arguments, tested on $K_{j+1}$ for an input on $K_j$. Contraction by a quadratic coordinate preserves bracket relations, and the Lie identity gives $D^2=0$. Closure gives $DJ=0$ on $K_4$, also on full vector jets since $J$ vanishes through ordinary order two. We first solve
$$
                        J=DF\quad\text{on }K_3.                    \tag{1}
$$

Choose a vector for the active fifth row. Use the [ordered chart](five.md#ordered-three-row-equation) with all five momenta present. The determinant and spectators have fifth weight $2\le d\le13$, since $n-s\ge2$ and $\lambda_1+4\le13$. At horizontal weight $v$ of the distinguished quadratics and active polarization, the active order for $j$ distinguished fields is $m+3-j$, where
$$
                     m=d-2-\sum_{\substack{1\le i\le4\\\text{horizontal weights}}} v_i \ge3 .
$$
Here the sum is over horizontal directions. The lower bound is the ordinary order in $J$. The leading action at one less order uses only this active vector, keeping the largest spectator weight first.

The [characters](triple-weights.py) and [leading equations](triple-frame.cpp) use all weights of the Lie chains in grades two through four. As in the [fourfold test](four.md#rank-verification), the ranks after the first term exhaust the dimensions at every internal and final term and the modular first kernels attain the corresponding character bounds. Thus the cycles used below lift over the localization at each prime. Summing over one sorted weight of each type gives
$$
\begin{array}{c|r|rrrr|r}
 j&\text{weights}&\Lambda^j Q&\text{second}&\text{third}&\text{fourth}& K_j\\ \hline
 2&13&124&11&0&0&113\\
 3&35&2191&498&17&0&1710\\
 4&77&31226&14028&1379&26&18551
\end{array}
$$
Let $k_j$ be the horizontal multiplicity of $K_j$ tensored with the active polarization. For a sorted $v$ the tested lower bounds on the outgoing ranks are
$$
    r_0=\mathbf1_{v=(0,0,0,1)},\qquad r_j=k_j-r_{j-1},\qquad 1\le j\le3 .
$$
At zero insertions the active polarization is the sole type and the [triangular action](../eleven-six/#a-quadratic-with-triangular-action) is nonzero for $d\ge2$. The other three counts of nonzero tests are $94,476,1577$ on 170 horizontal types as $d$ varies. Consecutive maps compose to zero, so these bounds prove exactness. Successively restoring lower spectator weights and larger active orders gives (1) on the invertible chart, with $F$ of active order at least four.

## The polar terms

Extend from $K_2$ to $\Lambda^2Q$ by a fixed equivariant projection. Suppose the restriction to $K_2$ has a pole and take its smallest active order $M$. Then $4\le M\le15$, allowing $\lambda_1\le9$, four spectator vector polarizations and two distinguished outputs. At active order $M-1$ only the action on this row of the degree-$M$ part can contribute a pole in (1). The other actions at that order use regular terms.

Set the other momenta to the first four coordinate rows. Write $p=(x_1,x_2,x_3,x_4,t)$ for the active row, $u$ for its polarization with $p(u)=0$. Only the last row $t^{-1}(-x,1)$ of the inverse frame is singular. Let $c$ count fifth lower minus fifth upper labels on the quadratic pair. For a polar term
$$
                         t^{-r}x^\alpha u^f
$$
we need
$$
          1\le r\le2,\qquad |\alpha|=M+r,\qquad
                         c\ge2+r+\mathbf1_{f=5}.                 \tag{2}
$$
Indeed the determinant supplies at least $2+s$ powers of $t$ and each potential costs at most one. Fifth output labels on the two fields or the active vector supply one power each. Reduce $x_1u^1$ by incidence, including the term $-tu^5$. This preserves (2).

For $X=z^j z^k e_i$ the active operator up to common sign on a polynomial linear in $u$ is
$$
  p_i\partial_{p_j}\partial_{p_k}F(u)
       -u^j\partial_{p_k}F(e_i)-u^k\partial_{p_j}F(e_i).
$$
Use the divergence-free combinations, reducing incidence after differentiation. The [pole test](triple-pole.cpp) retains negative powers through order four. Test the alternating action on the 3300 cycles of $K_3$ among 4000 triples of fifth count at least three. Split by the horizontal weight of the two fields plus the upper label of $u$ minus $\alpha$. Its sum is $1-M$ or $2-M$ by (2), with entries between $-M-3$ and $3$. At fixed weight, pair and polarization the exponents are determined. Permuting the horizontal labels allows one sorted weight, using the first coordinate for the incidence reduction in that ordering.

Terms factoring through $[X,Y]$ satisfy the alternating equations on $K_3$. Because the bracket preserves weights, allowing their polar coefficients subject to (2) gives 4183 independent incoming coordinates. Stacking these coordinates with the polar equations gives full rank 81373 in 1632 blocks. Hence every possible polar term vanishes on $K_2$, a contradiction. The chosen four independent rows meet the generic point of the determinant divisor. By [normality](../eight-transport/descent.md#removing-poles-modulo-a-bracket) for vector incidence pairs and free potential pairs, $F$ is polynomial there and everywhere. The gradient constraints extend by density.

## Constant fields and linear fields

Keep the active order bound and fix another ordinary vector to a constant $c\in L_0$. In $\Lambda^jQ\otimes L_0$ let $B_j$ be the common kernel of $\Psi_j\otimes1$ and the alternating replacement of $c$ by $[X,c]$ omitting $X$. This is the first kernel of the Lie chains on nonlinear fields with one adjoint coefficient. Grade an ordinary Lie chain field in $L_l$ by $l-1$ and the adjoint coefficient by $l$. In grade three the chain is
$$
\begin{aligned}
 \Lambda^3Q\otimes L_0
 &\longrightarrow (L_3\otimes Q\otimes L_0)\oplus(\Lambda^2Q\otimes L_1)\\
 &\longrightarrow (L_4\otimes L_0)\oplus(L_3\otimes L_1)\oplus(Q\otimes Q)
 \longrightarrow L_3 .
\end{aligned}
$$
Here $L_1$ consists of traceless linear fields. The [chain calculation](triple-low.hpp) verifies exactness after the first term in grades one through three at all weights with net lower count at least two in some direction. The input and first kernel counts over sorted weights are $(3,3),(193,157),(6396,3870)$. These ranks again certify the modular cycles.

Set $A=F(c)|_{B_2}$. Since $J(c)=0$, the terms acting on $c$ drop on $B_3$ and $DA=0$ there, with $D$ on the remaining four rows. Contraction preserves both defining kernels. Complete the frame by one row. With $c$ among the distinguished labels the active order of $A$ is
$$
                m=d-\sum_{\substack{1\le i\le4\\\text{horizontal weights}}}v_i\ge4 .
$$
For sorted $v$ use $q=-v_1\ge2$, $d+q\ge7$ and $2\le d\le12$ from the shape bounds, exactly as in the [four-row test](four.md#ordered-equations). At one insertion the active order is $m+1$ and we allow $d\ge1$ for a derivative in the completing row. With $k_j$ now the multiplicities of $B_j$ with the active polarization, the [496 rank tests](triple-low.cpp) give outgoing ranks $k_1,k_2-k_1$. Thus
$$
                       A=D R_0\quad\text{on }B_2 .
$$
The derivative of $R_0$ in the completing row solves the homogeneous equation. Its completing degree decreases by one, offsetting the possible negative label of the differentiating covector in the bounds on $q,d+q$. Injectivity at one insertion forces this derivative to vanish. The [four-row extension](../pure-nine/#four-independent-momenta) gives polynomial $R_0$.

Extend $R_0$ on the field labels and subtract its action from $F$, supporting the extension on the indicated constant slot. The remainder of $F(c)$ on $K_2$ factors through the alternating map using $[X,c]$. By a section on these field labels subtract the action of a coefficient on one distinguished quadratic and one ordinary linear field. These changes preserve (1). With one distinguished quadratic and a constant or linear field fixed, another vector order $l$ satisfies
$$
                      2+l+(0\ \text{or}\ 1)+s\ge7+s .
$$
Thus the other vector orders in the two corrections before action are at least five and four respectively. We may do this separately for every nonactive vector without disturbing another constant restriction. The active constant restriction remains zero. Now alternate ordinary vectors and symmetrize currents.

With constants killed, (1) at $c$ says $F(L)$ on $K_2\otimes L_1$ annihilates the alternating $[X,c]$ image from $K_3\otimes L_0$. If $b\in K_2\otimes L_1$ is in the kernel of
$$
      (X\wedge Y,L)\longmapsto X\otimes[Y,L]-Y\otimes[X,L],
$$
then $(0,b)$ is a cycle in the second term of the displayed chain. Four remaining momenta require net lower count at least two in the missing direction. Exactness there says this cycle comes from $K_3\otimes L_0$. Consequently $F(L)$ factors through the displayed map. Subtract the action of a one-insertion coefficient supported on an ordinary quadratic. The other orders in this coefficient satisfy $2+2+l+s\ge7+s$, hence are at least three. This removes all linear restrictions without changing the constant restrictions.

## Extending the two distinguished quadratics

Putting an ordinary $L\in L_1$ in (1) now gives
$$
          \operatorname{Alt}_{XYZ} F(X,Y;[Z,L],-)=0
                                  \quad\text{on }K_3 .
$$
The [exchange calculations](triple-exchange.cpp) use sorted weights of the distinguished fields, testing a net lower count of at least two in one direction for four remaining momenta or at least seven in two directions for three momenta. These follow from the shape bounds, with at most $s$ lower labels supplied by potential polarizations. All image conditions on distinguished labels extend polynomially by density and equivariant sections.

For the displayed linear equation, 36 weights give full joint rank 4422 including 628 incoming coordinates. The incoming terms are functionals of $[X,Y]$ and the following expression on an ordinary quadratic $W$,
$$
                 F(X,Y;W)=U(X;[Y,W])-U(Y;[X,W])
                                           \quad\text{on }K_2 .  \tag{3}
$$
They satisfy the equation by equivariance of the bracket and Jacobi. Thus (3) holds. Adding $U(W;[X,Y])$ makes the right side alternating in all three and zero on $K_3$.

We check an overlap with two ordinary quadratics. The four fields must have total net lower count at least seven in the missing plane. At count two there are nine fields $Y$ with both lower labels in that plane and output outside it. They commute. At count one there are 22 fields $R$. Four fields of type $Y$ give zero by (3). With two distinguished $Y$ and ordinary $Y',R$ apply (3) to $Y'$ first. In the remaining placement the ordinary alternation on $Y',Y''$ gives
$$
 U(Y;[R,Y'],Y'')+U(Y;[R,Y''],Y')=\theta([R,Y],Y',Y'')
$$
for a tensor $\theta$ symmetric in its last two slots, since (3) holds on $K_2$. The brackets lie in the 12-dimensional cubic space with three lower labels in the plane and output outside. The equation has rank $1512=9\cdot12\cdot9+12\cdot45$. Thus both sides vanish separately. This proves zero on two additional quadratics. Choose $U$ by a section so it is zero on any further quadratic.

Extend to a relative primitive on exactly two or three quadratic arguments, using $F$ on two and the alternating completion of (3) on three. On three quadratics the terms bracketing two ordinary arguments vanish on $K_3$ by the completion. Thus subtracting its boundary removes (1) on $K_3$. The new triple restriction factors through $\Psi_3$, including at any additional quadratics. Sixfold values vanish by the shape bound. We check the possible fivefold and fourfold values next.

## Cubic placements

An alternating fourfold value that vanishes on $K_3$ in its first three slots is of the form
$$
     M([X,Y],[Z,W])-M([X,Z],[Y,W])+M([X,W],[Y,Z])                 \tag{4}
$$
for a symmetric cubic pairing $M$, with four ordinary arguments suppressed. Indeed these expressions vanish on $K_3$, and the equations from $K_3$ with their 413 independent incoming coordinates have rank 25852 in 76 weights. With another ordinary quadratic the five signed choices of the omitted field in (4) must agree. In the three-row weights this system has rank 894 on all 894 coefficients. Hence the fivefold value vanishes. Choose $M$ zero on ordinary quadratics.

On an additional ordinary cubic $C$ closure on six quadratics gives zero on alternating products of three brackets for the full symmetrization of $M(A,B;C)$. The rank is 1800 on all 1800 symmetric cubic coordinates in 50 weights. Thus the full symmetrization is zero. Two additional cubics in $M$ are excluded by $6+6+s<13+2s$. On the single extra cubic take
$$
           T(A,B,C)=\tfrac23\big(M(A,B;C)-M(A,C;B)\big).
$$
It is skew in $B,C$ and its normalized symmetrization in $A,B$ is $M$. With no extra cubic take $T=M$. Use $T([X,Y],A;-)$ on two quadratics and an ordinary cubic $A$, alternating the placements. Its boundary on four quadratics is twice (4) up to the differential sign, since each partition occurs in both orders. Subtract with the corresponding signed factor $1/2$. On three quadratics the change factors through $\Psi_3$ by the bracket in $T$. No higher restriction is restored.

Write the remaining triple restriction as $G\circ\Psi_3$ with $G(A,X)$ on a cubic and quadratic, chosen zero on any further quadratic. Let
$$
                  S(X;A,B)=G(A,X;B)+G(B,X;A).
$$
Closure on five quadratics gives
$$
             \operatorname{Alt} S(X;[Y,Z],[U,V])=0 .
$$
The Jacobi identity supplies the solutions
$$
                S(X;A,B)=R([A,X];B)+R([B,X];A).                  \tag{5}
$$
In 64 weights the equations with 1559 independent incoming coordinates have rank 26182 on all 26182 entries. This proves (5).

With a further cubic $C$, full symmetrization of $S(X;A,B,C)$ on $A,B,C$ is zero from alternation of the ordinary arguments of $G$. Thus the symmetric part of $R$ in $B,C$ belongs to the kernel of the map
$$
 L_4^*\otimes\operatorname{Sym}^2 L_3^*
   \longrightarrow Q^*\otimes\operatorname{Sym}^3 L_3^*,
 \qquad R\longmapsto\operatorname{Sym}_{ABC}R([A,X];B,C).
$$
This has rank 23479 on all 23479 coordinates in the three-row weights. Hence $R$ alternates across all ordinary cubic placements. Subtract $R([A,X];B)$ from $G(A,X;B)$ where an extra cubic occurs. The change vanishes on $\Psi_3$ by Jacobi. Now $G$ alternates across all cubic placements and extends to a relative primitive on one cubic and one quadratic. Its boundary removes the triple value without creating a higher one.

The [two-prime record](triple-slot.log) is reproduced by running [triple-slot.sh](triple-slot.sh). It includes the [last two restrictions](three-current.md).
