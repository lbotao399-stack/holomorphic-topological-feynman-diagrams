# Last two contractions on all six currents

Take the [point coefficient of the sourced equation](secondary.md#the-sourced-coefficient), with six full closed two-form jets, an undifferentiated exterior two-form mark, determinant exponent nine and vector degree five. Suppose the restriction of a relative cocycle to **three quadratic vector fields** is zero. Then it is a boundary, without a bound on the number of differentiated currents. Thus only its restrictions with five, four and three quadratics remain to be removed.

Relative representatives suffice before imposing this hypothesis. Indeed any positive linear-field cohomology factor uses at least three slots. The remaining degrees zero through two vanish by the [rank-four contraction](../marked-scaling.md#point-assertion) at exponent nine, since the single mark supplies at most one vertical covector. Linear degrees one and two have no cohomology. The relative and absolute calculations agree in this degree by the linear-field filtration.

Use $Q=L_2$ and $L_j$ for the divergence-free fields of Taylor order $j$. Keep all current slots ordered until symmetrization. Their symbols are $p\wedge\varepsilon$ for momentum $p$ and potential polarization $\varepsilon$.

## The ordered solution

The double restriction $G(X,Y)$ has three ordinary vector arguments, each of order at least three, and all six current arguments. As in the [six-argument proof](three-current.md#six-ordinary-arguments) solve
$$
            G(X,Y)=\mathcal L_X U(Y)-\mathcal L_Y U(X)+V([X,Y]) .   \tag{1}
$$
Here $\mathcal L$ acts on the ordinary arguments, and (1) holds on full vector jets. Take one ordinary vector for row five. Freeze the other two vectors and two currents at highest total order. For the five moving rows use the leading double test at active order $m\ge3$ and ordinary fifth weight $1\le d\le11$. Indeed the two distinguished quadratics add at most two fifth upper labels and only the two frozen vectors can add outputs above determinant weight nine. Take the unrestricted potential symbols at first. The [logarithmic pole removal](../eight-transport/descent.md#removing-poles-modulo-a-bracket) applies on the moving rows with the one-form corrections as in the [gradient calculation](three.md#extension-and-lower-restrictions). A joint homogeneous frozen term is a finite tensor. Subtraction of a solution at that term gives only terms of smaller frozen sum and active order at least four. This proves (1) by finite descent.

Restore gradients one at a time. Replacing a potential by its momentum gives a scalar slot on which $U$ satisfies single-insertion compatibility. Freeze this scalar, one other potential and the two nonactive vectors. The [single-insertion test](../seven-transport/#removing-the-single-contraction) at $2\le d\le11$ and the same descent give a primitive of active order at least four. Its uniqueness at that order follows from $[Q,L_{m-1}]=L_m$ at the lowest active degree $m$. This preserves each preceding gradient equation and gives zero in scalar degree zero. Differentiate the primitive with respect to the scalar momentum along the potential polarization, dividing by the degree on each positive homogeneous term. Subtract the Lie action on this lift from $U$. The commutator identity absorbs the change in the bracket term of (1). Repeat and recover $V$ by a section of the bracket. Thus $U$ has active order at least three.

## A constant argument at eight other rows

Alternate only the two nonactive vectors in (1). With one equal to a constant $c$, write $A(X,c)=U(X;c,-)$. Apply the [constant equation](three-current.md#constant-and-linear-arguments) on the other vector, the active vector and the currents. Freeze the other vector and two currents at top total order. At $m\ge3$ the remaining fifth weight satisfies $1\le d\le10$, since the constant and the distinguished quadratic together can supply two fifth outputs. The [additional test](unrestricted-last.cpp) at $d=1$ gives zero incoming rank and joint rank 11320 with the 280 Jacobi coordinates. At $2\le d\le10$ use the [previous ranks](triple-slot.log). It follows at the frozen order that
$$
                   A(X,c)=\mathcal L_X T_0(c,-)+T_1([X,c],-)       \tag{2}
$$
on the five moving rows. The active orders in $T_0,T_1$ are at least four and three respectively.

We check regularity even with the frozen tensors. At a generic point of the moving determinant divisor write $\operatorname{adj}B=v a^{\mathsf T}$ for the adjugate of the frame matrix. The second derivative of a function of $\det B$ in the moving action has coefficient
$$
              \ell_X=\beta(X(v)),\qquad
              \beta=\sum_{\substack{i=1,\ldots,5\\\text{moving rows}}}a_i^2 p_i .
$$
Here $\beta\ne0$ generically and $\beta(v)=0$ by the [determinant calculation](../eight-transport/descent.md#removing-poles-modulo-a-bracket). For generic $c$ take a vector $w$ with $\beta(w)\ne0$ and $v$ outside the span of $w,c$. Choose $\phi$ with $\phi(w)=\phi(c)=0$, $\phi(v)=1$. Then $X(z)=\phi(z)^2w$ lies in $Q$, satisfies $[X,c]=0$ and has $\ell_X\ne0$. If $T_0(c,-)$ had pole order $r>0$, the coefficient of order $r+2$ in (2) would be its nonzero leading polar coefficient times $r(r+1)\ell_X$ up to sign. This contradicts polynomiality of $A$. This argument computes the differential for each fixed $X$ before selecting its value at the point of the divisor. Normality gives polynomial $T_0$, and then $T_1$ is polynomial by $[Q,L_0]=L_1$. The same argument applies on the potential quotient, since the symbol Lie derivative preserves gradients and the one-form terms use at most one momentum derivative.

The full action on the frozen arguments of $T_0$ lowers the frozen sum by one and retains active order at least four. Subtract these two incoming changes in the constant equation and descend to obtain (2) on all eight other arguments. Each frozen current degree uses the closed symbol module. All actions, including the frozen ones after subtraction, preserve the gradient constraints.

## Overlapping low arguments

We first extend $T_0$ across both nonactive placements. Put both nonactive arguments equal to $c$. Then $U(X;c,c,-)=0$. For $[X,c]=0$ equation (2) gives
$$
                   \mathcal L_X T_0(c,c,-)=0
$$
on the active vector and six currents. At the first nonzero active order $m\ge4$ the coefficient vanishes on $[X,L_{m-1}]$ for all such $X$. These brackets span the kernel of evaluation of $L_m$ at $c$, by the [constant-field calculation](../eight-transport/descent.md#the-last-contraction). Thus the coefficient on the active field $Z$ equals a covector depending on $c$ applied to $Z(c)$. Evaluation is surjective for $c\ne0$, so this covector is unique and regular off zero by local matrix inversion. It is homogeneous of degree $2-m<0$, since $T_0(c,c,-)$ is quadratic in $c$. Regular functions off the origin extend across it in dimension five. This forces zero, a contradiction. Hence $T_0$ alternates on the two constant placements.

Extend $T_0$ on the nonactive slots whenever one is constant, alternating the two, and zero otherwise. Subtract its action from $U$, adjusting $V$ as in (1). The term in which $X$ acts on the constant only modifies $T_1$. Now
$$
                          U(X;c,-)=T_1([X,c],-) .
$$
At two copies of $c$ this gives zero. For fixed nonzero $c$, $[Q,c]=L_1$: integrate a prescribed traceless linear field along $c$, then cancel the resulting divergence by adding a horizontal quadratic independent of that coordinate. Therefore $T_1$ vanishes on an extra constant.

To check an extra linear field let $S$ be the symmetric part of $T_1$ on two linear fields. Equation (1) at constants $c,c'$ implies
$$
          S([X,c],[Y,c'])-S([X,c'],[Y,c])=E([X,Y];c,c')
$$
for a coefficient $E$ alternating on the constants. The [overlap calculation](unrestricted-last.cpp) gives rank
$$
                1900=\dim\operatorname{Sym}^2 L_1
                         +\dim L_3\cdot\dim\Lambda^2 L_0=300+1600
$$
on this equation. Thus $T_1$ extends by alternation to a coefficient with no constant inputs. Subtract its action to kill the remaining constant restriction. Both changes leave active order at least two, so the active constant restriction also vanishes. Now alternate all ordinary vectors and symmetrize all currents.

Apply the rest of the [linear and quadratic argument](three-current.md#constant-and-linear-arguments) unchanged. With constants zero the constant equation gives $U(Y;L,-)=P([Y,L],-)$ for $L$ linear. The commuting-pair rank 2485 gives alternation of $P$ on two quadratic placements. A further linear slot is excluded by invertibility of the action of a generic traceless diagonal on $Q$ and a constant by bracket surjectivity. Subtract the action on the extension of $P$. The rank 8740 then makes $U(Y;Z,-)$ on another quadratic a functional of $[Y,Z]$. The [bracket tests](../seven-transport/#removing-the-double-contraction) of ranks 11200 and 12880 extend the primitive across the remaining placements and remove (1).

## The single restriction

There are four ordinary vectors of orders at least three and six currents. Freeze the three other vectors and two currents at top total order. For the active vector use $2\le d\le12$, allowing three frozen outputs. The [single test](../seven-transport/#removing-the-single-contraction), pole argument and frozen descent give a primitive of active order at least four. Each other vector can be set to a constant before alternation. The same lowest-order argument used above now has degree one in that constant, so every constant restriction vanishes. After alternation and current symmetrization use $[Q,L_0]=L_1$, $[Q,L_1]=Q$, $[Q,Q]=L_3$ successively as in the [last contraction](../eight-transport/descent.md#the-last-contraction). Generation proves the claimed conditional exactness.

Run the [additional tests](unrestricted-last.sh) and compare with [the record](unrestricted-last.log). The overlap matrix uses the same doubled homogeneous bases as the constant test. It keeps a cubic variable to test all bracket relations, including sums of noncommuting pairs.
