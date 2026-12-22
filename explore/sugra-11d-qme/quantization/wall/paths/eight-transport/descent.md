# Descent on six and seven ordinary slots

Continue the [eight-vector proof](README.md) after removing the triple restriction. We first solve
$$
 G(X,Y)=\mathcal L_X U(Y)-\mathcal L_Y U(X)+V([X,Y])               \tag{1}
$$
on six ordinary slots. In this equation $U,V$ are new arrays with one distinguished field. Both the polynomiality of the solution and its extension to an alternating primitive require checks.

## One frozen Taylor field

Each ordinary field in $G$ has order at least three. Thus the [compatibility equation](../seven-transport/#relative-representatives-and-the-contraction-equations) on $\ker\Psi_3$ holds on full jets, extending by zero on constants. An action by a quadratic lowers order by one. Freeze the top order of momentum six. In this order only the first five momenta move, and the sixth Taylor field is a finite tensor argument.

Use the [ordered filtration](../seven-transport/#ordered-five-momentum-calculation). At fifth order $m\ge3$ the ordinary fifth weight satisfies $1\le d\le13$. The lower bound holds since two quadratics add at most two fifth vector labels. The upper bound allows the determinant exponent eight, four ordinary polarizations and the frozen output. For horizontal weight $w$ of the two quadratics and the active polarization together, $m=d-1-\sum_i w_i$, summing over the four horizontal labels.

The [leading test](two.cpp) uses (1) as incoming map and an auxiliary variable $B$ on $L_3\otimes Q$ for the factorization of the outgoing equation through $\Psi_3$. The changes $B(A,X)=T([A,X])$ preserve that equation by Jacobi. As for the [triple test](README.md#three-quadratic-arguments-on-five-ordinary-slots), stack the coordinate rows of independent incoming values and independent Jacobi changes. The [joint ranks](replay.log) are full at every tested weight for $d=1,\ldots,13$. Thus the filtered lift solves (1) on the invertible chart with $U$ of fifth order at least four. At this stage denominators may be powers of the five-row determinant.

## Removing poles modulo a bracket

Write $\Delta=\det B$ for that determinant, and use $D_X$ for the [momentum differential](../vectors/#differentiating-the-test) with positive Hessian term. The sign of $\mathcal L_X$ relative to $D_X$ can be absorbed in $U$. We know
$$
                  D_X U(Y)-D_Y U(X)
                   \quad\text{is regular on }\ker\Psi_2 .         \tag{2}
$$
The $D_X$ are operators on the five ordinary fields. They satisfy the Lie commutator identity up to the corresponding overall sign, including after localization. The formula descends to incidence by the divergence condition.

The ring of the five incidence pairs $p_i(u_i)=0$ is normal, and its determinant divisor is normal and irreducible. On the open where each momentum is nonzero, the polarizations form a vector bundle over the usual determinant hypersurface. The locus of rank at most three has codimension three there. A zero momentum has codimension four in incidence and at least three on the divisor. These estimates give irreducibility and regularity in codimension one, and the equations are a complete intersection. Spectator tensor labels may be handled coefficientwise.

Write $\ell_X$ for the coefficient of the second derivative of a function of $\Delta$ in $D_X$. At a rank-four point $\operatorname{adj}B=v c^{\mathsf T}$, so
$$
    \ell_X=\beta(X(v)),\qquad
    Bv=0,\quad c^{\mathsf T}B=0,\qquad
    \beta=\sum_{\substack{r=1,\ldots,5\\\text{momentum rows}}}
                            c_r^2 p_r .                            \tag{3}
$$
In particular $\beta(v)=0$. The coefficients of the functional $\ell$ have no common divisor on $\Delta=0$. At rank four, $\beta=0$ requires $(c_r^2)$ to be proportional to $c$, giving finitely many projective left null lines. These have codimension four in the space of left null lines, and the rank-four matrices fibre over that space. If $\beta\ne0$, some divergence-free $X$ has $\ell_X\ne0$ as seen by taking a square times a horizontal vector in coordinates adapted to $v,\beta$.

For generic $v,\beta$ the bracket of $\ker\ell$ with itself spans $L_3$. In coordinates $v=e_5,\beta=e^1$ the [bracket test](low.cpp) omits just $(z^5)^2e_1$ and has rank 160. Therefore for any linear array $A$ over the generic point of the divisor,
$$
 (\ell_X A(Y)-\ell_Y A(X))\big|_{\ker\Psi_2}=0
                    \quad\Longrightarrow\quad A(X)=\ell_X S .    \tag{4}
$$
Indeed the functional of the bracket must vanish on all brackets in $\ker\ell$, hence vanishes. If $A$ is regular on the divisor then $S$ is regular by the absence of a common divisor and normality. Lift $S$ polynomially, preserving gradings and covariance by complete reducibility on finite homogeneous pieces. Under rescaling $p_5$ the two possible degrees of $\ell$ are one and two. The degree-one piece from row five is generically nonzero on the divisor. Consequently division by $\ell$ in (4) lowers the minimum fifth degree by exactly one.

Suppose $U$ has pole order $r>0$. At order $r+2$ equation (2) gives (4) for $A=(\Delta^r U)|_{\Delta=0}$, since the leading derivatives of the denominator give $r(r+1)\ell_X$. For $r\ge3$ subtract from $U(X)$ the expression
$$
              D_X\left(\frac{\Delta^{2-r} S}{(2-r)(1-r)}\right).
$$
This preserves (1) after a bracket change and lowers the pole order. Moreover $S$ has fifth degree at least $r+3$, so the correction retains fifth order at least four. Repeat until $r\le2$.

For a polynomial $W$ let
$$
        N_X(W)=D_X(W\log\Delta)-(\log\Delta)D_X W .
$$
This expression is rational. The logarithm here is formal, with derivative $d\Delta/\Delta$ and no branch choice. At pole order two the leading coefficient of $N_X(W)$ is $-\ell_X W$ modulo $\Delta$. For $N_X(\Delta W)$ at order one it is $+\ell_X W$. On $\ker\Psi_2$ the commutator identity gives
$$
    D_X N_Y(W)-D_Y N_X(W)
                =-N_X(D_Y W)+N_Y(D_X W).                          \tag{5}
$$
The right side has poles of order at most two. At $r=2$ use (4) to remove the double pole by $N_X(-S)$. The new alternating action may have a double pole, so its order-three coefficient still vanishes. Apply (4) at $r=1$ and remove the simple pole by $N_X(\Delta S)$ with the new lift. Altogether
$$
                       U(X)=U_{\rm reg}(X)+N_X(W)
$$
with $W$ polynomial of fifth order at least five. These subtractions with $N$ are only a decomposition to diagnose poles.

By (2) and (5), the right side of (5) is now regular on $\ker\Psi_2$. Its double-pole coefficient and (4) give $D_X W=\ell_X S\bmod\Delta$. Replacing $W$ by $W-\Delta^2 S/2$ leaves $N_X(W)$ unchanged modulo polynomials and makes $D_X W$ divisible by $\Delta$. The simple-pole coefficient and (4) next give $(D_X W)/\Delta=\ell_X S'\bmod\Delta$. Replace $W$ by $W-\Delta^3 S'/6$. The fifth order is still at least five and now
$$
                       D_X W\in(\Delta^2)\qquad(X\in Q).           \tag{6}
$$

To prove $\Delta^2\mid W$, restrict the five momenta to a hyperplane and take horizontal divergence-free quadratics in its four coordinates. Their operators use horizontal derivatives only. The restriction of $W$ is annihilated by all of them. If its minimum fifth momentum order is $m\ge5$, the equation of order $m-1$ involves only the action on that slot. The horizontal vector part of this slot is a divergence-free field of order $m$ in four variables and the vertical part is an ordinary homogeneous scalar polynomial times $e_5$. Both are spanned by brackets with horizontal quadratics of the corresponding order-$(m-1)$ slots. For the first this is the [generation argument](../README.md#the-three-terms-in-total-degree-twenty-one) in four variables. For the second the span is invariant in the irreducible symmetric power and contains $(z^1)^2\partial_2 (z^2)^{m-1}$. This contradicts the nonzero lowest order. The restriction is zero for every hyperplane, so $W=\Delta Z$.

Take only the first momentum to have a transverse component $\tau$. Then $\Delta=\pm\tau\Delta_{2345}$ with $\Delta_{2345}$ the horizontal determinant of rows two through five. For horizontal $X$, divide (6) by $\tau$ and specialize to $\tau=0$. This gives $D_X(\Delta_{2345} Z)=0$ on the hyperplane. The same minimum-order argument applies, since $\Delta_{2345} Z$ still has fifth order at least five. Thus $Z$ vanishes on every rank-four frame. This proves $\Delta^2\mid W$, making $N_X(W)$ polynomial. The only changes required in (1) were the genuine exact changes for $r\ge3$. Recover a polynomial $V$ from (1) by bracket surjectivity.

Subtract the solution acting on all six slots. The contribution in the next lower sixth degree comes only from the sixth action on $U$, of fifth order at least four. All equations on $\ker\Psi_3$ are preserved by the Lie identity. Descending to sixth degree zero proves (1) polynomially on full jets. Alternate the six ordinary slots.

## Extending the single distinguished quadratic in (1)

We can change $U(X)$ by $\mathcal L_X T$ for any alternating six-slot array $T$, since the change in (1) factors through $[X,Y]$. The aim is to realize $U(X)$ as the restriction of a seven-cochain. First put an ordinary argument equal to a constant field $c$. Set $A(X,c)=U(X)(c,-)$. Since $G$ vanishes on constants, the five moving arguments obey
$$
 \mathcal L_X A(Y,c)-\mathcal L_Y A(X,c)
       +B(Y,[X,c])-B(X,[Y,c])+E([X,Y],c)=0 .                       \tag{7}
$$
Here $B$ is the linear-slot restriction of $U$ up to sign, and $E$ comes from $V$. In particular the last two types of terms are algebraic. Treat $c$ as a fixed field label under the frame matrix units. At the leading row the other four polarizations and the two exterior forms give $6\le d\le12$.

The [constant-slot calculation](low.cpp) has
$$
 \begin{array}{c|r}
       A &4\cdot70\cdot5=1400\\
       B &4\cdot70\cdot24=6720\\
       E &4\cdot160\cdot5=3200
 \end{array}
$$
unknowns. The incoming values on $A$ are the leading forms of
$$
                  A(X,c)=\mathcal L_X T_0(c)+T_1([X,c]).          \tag{8}
$$
They satisfy (7) with suitable $B,E$ by the commutator identity and have rank $4(5+24)=116$. Indeed the first summand produces a bracket term in (7), and the second produces the two terms on $[X,c]$ and $[Y,c]$. With $A=0$ there are independent Jacobi changes $B(Y,L)=T_2([Y,L])$, of rank $4\cdot70=280$. For all seven $d$ the 116 and 280 coordinate tests stacked with (7) give rank 11320. This proves (8) by the ordered filtration, with the algebraic terms at the same order as the quantity they represent.

The five ordinary orders in $T_0,T_1$ are at least six and five respectively. Thus they define a single alternating array supported on one constant or one linear field, with the relative sign chosen to give (8) as its action at $c$. Change $U$ to kill $A$. Equation (7) now has only its algebraic terms, whose kernel consists precisely of the Jacobi changes just counted. Hence $U(Y)(L,-)$ factors through $[Y,L]$ for a linear $L$. An alternating array on one quadratic with five other orders at least four removes this part without affecting the constant part.

Next put one ordinary linear field $L$ into (1). Its left side is zero. The remaining condition is that
$$
                      U(Y)([X,L],-)-U(X)([Y,L],-)
$$
factor through $[X,Y]$. The [linear-slot test](low.cpp) has $70^2+160\cdot24=8740$ coordinates including the bracket value. Solutions $U(X)(Z,-)=T_3([X,Z],-)$ on a quadratic $Z$ have 160 independent coordinate rows by bracket surjectivity and Jacobi. The stack has full rank, so this is the entire restriction. The five further slots in $T_3$ have order at least three. In particular this is alternating between the two quadratics and vanishes on a third one.

Consequently the adjusted $U(X)$ is the quadratic restriction of a relative seven-cochain $P$. On two quadratics its boundary is the first two terms of (1) modulo a functional of the bracket. This includes terms bracketing two ordinary arguments since $P(X,Y,-)$ itself factors through $[X,Y]$. Thus for $C-dP$ the double contraction factors entirely through the bracket. The [two cubic tests](../seven-transport/#removing-the-double-contraction) now apply unchanged. The rank 11200 forces vanishing on an additional quadratic. Closure on four quadratics and rank 12880 give antisymmetry on every pair of cubic slots. The cubic primitive therefore removes $G$.

## The last contraction

Now $F(X)$ has seven ordinary slots of order at least three. Freeze the top total Taylor degree of the sixth and seventh slots. The [single-contraction proof](../seven-transport/#removing-the-single-contraction) applies on the first five with $2\le d\le8+4+2=14$, allowing the two extra outputs. The same Hessian pole test gives polynomiality coefficientwise. Descend in the frozen total degree, obtaining an ordered polynomial $T$ of fifth order at least four with $\mathcal L_X T=F(X)$ on full jets.

We check low orders **before** alternation. Freeze a slot other than the fifth to a constant $c$. If $X$ is independent of the direction $c$, the restriction of $T$ there is annihilated by the action on all other slots. At its lowest nonzero fifth order $m\ge4$, only the action on the fifth slot can contribute at order $m-1$. Therefore that coefficient, linear in $c$, annihilates $[X,L_{m-1}]$ for every $X\in Q$ with $[X,c]=0$.

For any nonzero $c$ these brackets span exactly the fields of $L_m$ vanishing at $c$. To see this put $c=\partial_s$ in coordinates $(x,s)$ with four horizontal variables $x$. Besides vertical fields $b(x)\partial_s$, the homogeneous divergence-free fields are sums of
$$
           s^j P(x)-\frac{s^{j+1}}{j+1}
                         \operatorname{div}_x P(x)\,\partial_s
                \qquad(0\le j\le m),
$$
where $P$ is horizontal of degree $m-j$. For $m-j\ge2$ use the bracket of $\beta(x)\partial_s$, with $\beta$ quadratic, and the displayed order-$(m-1)$ expression of power $j+1$ with horizontal part $R$ of degree $m-j-2$. The new horizontal part is $(j+1)\beta R$, spanning all possibilities. The vertical-only part is spanned by $-\operatorname{div}_x(\beta R)\partial_s$ from power zero in the order-$(m-1)$ expression, since divergences of horizontal degree-$(m+1)$ fields span all degree-$m$ scalars. At $m-j=1$ vanishing at $c$ means trace zero. These horizontal linear fields come from brackets of horizontal divergence-free quadratics and horizontal constants times $s^{m-1}$. At $m-j=0$ vanishing at $c$ excludes the whole part. Conversely the stated brackets vanish at $c$ since $X$ and its first derivative vanish there.

The lowest coefficient must therefore factor through evaluation of its fifth field at $c$. For independent $c,c'$ the evaluations at $c,c',c+c'$ on $L_m$ are independent. Prescribe all components by homogeneous binary polynomials on their plane, possible for $m\ge2$, then cancel the divergence by adding minus the divergence times a third coordinate in that third direction. This leaves all three evaluations fixed. Linearity in the constant argument now forces every one of the three functionals to vanish, a contradiction. Thus $T$ vanishes on all constants, including in the fifth slot by its order.

Alternate $T$ over the seven slots. The equation with $F$ is preserved, so evaluation on a constant, linear and quadratic field successively gives vanishing on $[Q,L_0]$, $[Q,L_1]$, and $[Q,Q]$, where $L_0$ denotes constants. These span all linear, quadratic and cubic fields. Consequently $\iota_X dT=F(X)$ on quadratics. The relative cocycle $C-dT$ annihilates quadratics, hence is zero by generation. This completes the degree-eight proof.
