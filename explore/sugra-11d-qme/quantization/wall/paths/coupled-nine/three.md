# Three fourth traces with four vector arguments

For the [point tests](README.md#point-tests-needed-for-descent) take $s=3,t=2$. Thus the coefficient contains three copies of the two-form $D$, two unrestricted divergence-free fields $Y$ from the fourth traces, and one exterior mark $U$ of rank $p$. The determinant exponent is seven. We prove
$$
             H^j(\nabla)=0,\qquad
                (j,p)=(3,2),(3,3),(2,1),(1,0),(0,0).               \tag{1}
$$
The three two-forms and the two unrestricted fields each have their ordinary permutation symmetry. Equations on ordered slots will be symmetrized only after the primitives have been found.

In degree zero, including the additional test for a linear-field class at $j=3$, set $D$ constant by [Darboux coordinates](../../darboux.md) on the rank-four open. There are just two free momenta. The three constant two-forms and the mark give width at most four, less than seven. Thus every degree-zero invariant vanishes by polynomiality. The [relative reduction](../seven-transport/#relative-representatives-and-the-contraction-equations) applies.

## Two active vector momenta

For $k=j=2,3$ restrict the cocycle to $k$ quadratics in the divergence-free space $Q$. Call this array $H$. Write $\Psi_k$ for the alternating sum bracketing two of the $k$ quadratics. The ordinary arguments left are exactly three potentials modulo their respective momenta and the two $Y$ fields, with all Taylor orders allowed on the latter. For $X\in Q$, let $\mathcal L_X$ act on these five arguments only. Closure gives compatibility on $\ker\Psi_{k+1}$. We solve
$$
  \left.\operatorname{Alt}\mathcal L_X H\right|_{\ker\Psi_{k+1}}=0
      \quad\Longrightarrow\quad
  H=\operatorname{Alt}\mathcal L_X F+G\circ\Psi_k .                 \tag{2}
$$
Here $F$ takes $k-1$ distinguished quadratics, $G$ a cubic and $k-2$ quadratics. Use the [frame action](../seven-transport/#ordered-five-momentum-calculation) with the [potential correction](../eleven-cycle/#five-independent-momenta). We first work on the invertible frame chart. All homogeneous orders in a row, including negative ones arising in this chart, are kept until we have established polynomiality.

Use rows four and five for the unrestricted vector fields. Filter first by the sum of the two momentum orders, starting at the lowest sum. In the compatibility equation one order lower only the action on these two rows occurs. Write $W$ for their two-dimensional coordinate plane. At fixed sum retain the highest remaining weight in $W$ of the spectators, namely the determinant, the three potential polarizations and $U$. A matrix unit with row in $W$ and column outside $W$ acting on the spectators would need a higher input weight, already removed. This includes the covector substitutions on a potential. The other units on the spectators give their full $GL(W)$ action. In particular each potential polarization modulo its own momentum is stable under this group.

The spectator types are contained in
$$
          (\det W)^d\operatorname{Sym}^a W,\qquad
          3\le d\le d+a\le7,\qquad 2d+a\ge9 .
$$
Indeed at most four covariant factors use one fixed direction. At most five lower labels can lie in the plane, since $U$ supplies at most two. When $d>2k$, the fifth momentum order is already positive. The [two-row test](dual.cpp) is needed only in the other cases.

In that test let $m$ denote the fifth momentum order. At each of the three horizontal weights record the two vector polarizations, a monomial in the symmetric power, and the inserted fields. If the monomial has $r$ fifth labels, then
$$
 m=d+r+\mathbf1_{f_4=5}
       +\sum_{\substack{Z\text{ inserted}\\\text{homogeneous monomials}}}
        (\text{fifth output count of } Z-\text{fifth lower count of } Z).
$$
Here $f_4$ is the fourth-row polarization, and the fifth-row polarization is horizontal with respect to row five. Within the leading two-row calculation the three other weights are preserved. They fix the total of the fourth and fifth momentum orders by homogeneity. The code uses one representative up to permutations of the first three coordinates.

Keep $H$ through $m=1$ and compatibility through $m=0$. This is a closed set of **necessary equations** because the two row actions preserve $m$ or lower it by one. Use $F$ through order two and $G$ through order one, keeping all lower orders. The incoming map in (2) satisfies the retained equations, including the lowest orders, by the Lie identity. For the outgoing equation use an auxiliary variable $B$ giving factorization through $\Psi_{k+1}$. Its Jacobi changes are dual to
$$
 \begin{aligned}
 A\otimes X&\longmapsto[A,X] &&(k=2),\\
 A\otimes(X\wedge Z)&\longmapsto
        ([A,X]\otimes Z-[A,Z]\otimes X,\ [X,Z]\wedge A) &&(k=3)
 \end{aligned}
$$
with $A$ cubic. These changes preserve the equation. In each tested block the ranks of the compatibility equations, independent incoming coordinates on $H$ and independent Jacobi coordinates on $B$ sum to $\dim H+\dim B$. We use both primes and the rank lower bounds as in the [three-insertion test](../eight-transport/#three-quadratic-arguments-on-five-ordinary-slots). For example, at $k=3,d=3,a=3$ the [record](two-rows.log) gives
$$
                   63100+214935=242675+16877+18483 .
$$
Thus (2) holds through order one in every block with an entry at $m\le0$. The untested blocks have no such entries.

Now $m\ge1$ suffices. Use the [one-row filtration](../seven-transport/#ordered-five-momentum-calculation) within the same two-row calculation. The ordinary fifth weight before the insertions ranges from three to eight, since the other vector polarization can add one. In every such weight the [positive-order ranks](active.cpp) give (2), retaining $m\ge1$. Indeed if $w$ is the four-dimensional horizontal weight of the inserted fields together with the fifth-row polarization, then $m$ equals the ordinary fifth weight plus $1-k$ minus the sum of the entries of $w$. The test keeps a representative of every such weight up to horizontal permutations. The equations split by the four weights, so lifting preserves the three horizontal weights of the two-row calculation. At order $m$ choose $F$ at $m+1$ and $G$ at $m$. This solves the remaining leading equations.

Restore the lower spectator weights and higher total momentum orders successively. The leading operators are obtained by taking homogeneous terms of the ordered Lie identities, so the full incoming change preserves compatibility at every stage. The arrays have finitely many weights on the invertible chart. This proves (2) there.

## The possible simple pole

Every potential costs one inverse determinant, and the alternating mark costs at most one by complementary minors. For $k=2$, $F$ has two more lower indices and is polynomial. For $k=3$, $F$ has four more lower indices and can have at most a simple pole along the determinant divisor. We show this pole vanishes. Once $F$ is polynomial, the remainder of (2) is in the bracket image polynomially, by density and a linear equivariant section on the inserted fields. Thus we never need a pole bound on $G$.

Choose one **potential** row as the variable momentum. Decompose $F$ by homogeneous degree in this row. If there is a pole, take the lowest degree with a pole. Degrees below this one are regular. In the alternating action of (2) one degree lower, only the action on this row can give a pole. Indeed the other actions preserve its degree and act on regular terms there. On three commuting quadratics the bracket term vanishes.

Fix the other four momenta to be the first four coordinate rows by a frame change. Write the variable momentum as $(x_1,x_2,x_3,x_4,\tau)$ and its polarization as $\varepsilon$. The determinant is $\tau$ up to sign. At the divisor $\tau=0$, the singular column direction of the inverse frame is $e_5$. Since a pole needs *every* available inverse determinant, its coefficient is linear in $\varepsilon_5$ and depends on the two inserted quadratics only through their values at $e_5$ modulo $e_5$. Indeed each lower field index uses the singular part of the inverse, while the output is multiplied by the frame, which kills $e_5$ on the divisor. Thus it is enough to use
$$
       Z_i=(z^5)^2 e_i,\qquad Z_j=(z^5)^2 e_j,\qquad
        1\le i<j\le4.
$$
For every fixed choice of the other arguments the polar term on these fields is
$$
                        \frac{\varepsilon_5}{\tau}b_{ij}(x)
$$
with polynomial $b_{ij}$. The $Z_i$ commute. On three of them, the coefficient of $\tau^{-3}$ gives
$$
                 x_i b_{jl}-x_j b_{il}+x_l b_{ij}=0.              \tag{3}
$$
The polarization corrections have at most one derivative.

For clarity, on a field $z^u z^v e_k$ the momentum operator in this row has the Hessian $p_k\partial_{p_u}\partial_{p_v}$ and the two corrections $\varepsilon_k\partial_{p_u}$ with polarization replaced by $e^v$, and $\varepsilon_k\partial_{p_v}$ with polarization replaced by $e^u$. Here $p$ in the subscripts denotes the variable momentum. Choose $l$ outside $\{i,j\}$ and $k\ne l$ horizontal. The field $z^5 z^l e_k$ commutes with $Z_i,Z_j$ and has zero value at $e_5$. All terms in which it is an inserted argument are therefore regular under the active-row action. The double pole from its own action gives
$$
                            x_k\partial_{x_l} b_{ij}=0 .
$$
Hence $b_{ij}$ depends only on $x_i,x_j$.

Finally choose four scalars $h_k$ with sum $t$ satisfying $h_i=h_j=-t$, $t\ne0$. The divergence-free field
$$
             X=z^5\sum_{\substack{1\le k\le4\\\text{horizontal axes}}}
                   h_k z^k e_k-\tfrac12 t(z^5)^2e_5
$$
commutes with $Z_i,Z_j$ and has vertical value at $e_5$. Again only its own action enters the double pole. The vertical Hessian gives $-t b_{ij}$, and its polarization correction gives $+t b_{ij}$. The mixed terms leave
$$
                   (x_i\partial_{x_i}+x_j\partial_{x_j}) b_{ij}=0 .
$$
Thus the coefficients are constant polynomials, and (3) makes every constant zero. This contradicts the choice of degree. Normality of the product of the two incidence varieties and the three free potential pairs gives polynomiality on the whole space, since independent spectator rows meet the generic point of the only possible pole divisor. All potential gradient equations survive by density and give polynomial symbols on the closed two-forms.

## Extension and lower restrictions

The initial $k=j$ calculation has no ordinary ghost left. Thus the two arrays define a primitive by placing $j-1$ quadratics, or one cubic and $j-2$ quadratics, with alternating signs. Its boundary removes the all-quadratic restriction. For $j=2$ the remaining single restriction is covered below.

For $j=3$ the double restriction has one remaining ordinary positive vector of order at least three. Freeze one potential at its highest order. Use the [double calculation on five moving rows](../eight-transport/descent.md#one-frozen-taylor-field) with that positive vector active. The retained fifth order is at least three and its weight before the insertions is between one and nine. The [pole calculation](../eight-transport/descent.md#removing-poles-modulo-a-bracket) applies as follows. The two moving potentials are unconstrained covector pairs. The normality and divisor argument is unchanged, the two corrections use only first derivatives, and the coefficient of the second derivative of the determinant is the same. The horizontal restriction in the logarithmic calculation still acts on a divergence-free vector in row five. One may choose the row given a transverse component among the potentials.

In this particular double calculation initially allow **unconstrained** one-form slots, using all five polarizations in each slot. The Hessian is unchanged, and their polarization corrections still use one derivative only. Thus neither division nor a lift on the determinant divisor imposes a gradient condition. Descending in frozen order gives
$$
 C(X,Z,-)=\mathcal L_X A(Z)-\mathcal L_Z A(X)+B([X,Z])
$$
on all six arguments with $A$ of order at least four in the ordinary positive vector. We restore the gradient conditions one at a time.

On replacing a potential by its momentum the left side is zero. This replacement intertwines the Lie action with that on an unrestricted scalar. Thus the restriction $A_0(X)$ on that gradient obeys the single-insertion compatibility. Freeze that scalar at highest order. On the five moving rows use the [single-insertion argument](../seven-transport/#removing-the-single-contraction) with the positive vector active, through frozen order zero. Its ordinary fifth weight is between two and nine where a term is possible. At frozen order zero the scalar momentum is simply a constant coefficient. The determinant pole calculation uses all five moving rows and the same Hessian. Consequently
$$
                        A_0(X)=\mathcal L_X T
$$
with $T$ polynomial of active order at least four. Such a $T$ is unique. Indeed a nonzero lowest active term of order $b\ge4$ in an invariant would vanish on $[Q,L_{b-1}]=L_b$, where $L_b$ denotes homogeneous divergence-free fields of order $b$. The scalar order-zero term of $T$ vanishes by this argument too, since $A_0(X)$ vanishes there and quadratics act trivially on scalar constants. Any already restored gradient equation is preserved in $T$ by the same uniqueness.

Lift $T$ from the gradient to a one-form slot by differentiating the scalar momentum polynomial and dividing by its degree on each homogeneous piece. Euler's formula proves the lift and the other gradient constraints are unaffected. Change $A(X)$ by minus the action of $X$ on the lift. This preserves the displayed decomposition up to a bracket term, by the commutator identity. Repeat for every potential. Finally recover the cubic coefficient by bracket surjectivity. The argument needs only polynomiality of $A$ after the changes, since the low orders on its ordinary positive vector will now be tested separately.

For extension use the [constant and linear slot equations](../eight-transport/descent.md#extending-the-single-distinguished-quadratic-in-1). With the positive vector set to a constant there are five other momenta, the two $Y$ slots and three $D$ slots. Choose a $Y$ as row five, with $3\le d\le8$. In this range the [constant test](single.cpp) imposes no order cutoff on the moving row. Its 116 incoming and 280 Jacobi coordinates give joint rank 11320 with the equations. The ordered solution with one constant or linear input costs at most five inverse determinants from the three potentials, mark and linear input. It is polynomial. For the linear-slot change on a quadratic input the cost is at most six. There is only one ordinary positive slot, so these changes have no overlap. The linear test of rank 8740 gives $A(X)(Z,-)=T_3([X,Z],-)$ on two quadratic inputs. This is alternating and hence extends. The two [cubic-slot tests](../seven-transport/#removing-the-double-contraction) then remove the rest of the double restriction.

For $j=2,3$ the single restriction has respectively one or two ordinary positive vectors. Keep one active as row five, and freeze as many top potential orders as needed to leave five moving rows. Now use the single-insertion argument with the gradient conditions retained throughout. The fifth order is at least three and $2\le d\le10$. The Hessian pole argument and the [constant-field test](../eight-transport/descent.md#the-last-contraction) apply with the potential and unrestricted vector slots as spectators in the lowest active order. The primitive has order at least four on the chosen positive vector. After alternation on positive slots it vanishes through cubic order on all of them by the constant, linear and quadratic tests. For $j=1,p=0$ there are already five moving rows with $4\le d\le8$ on an active $Y$. Its order on the single restriction is at least two, so use the [single rank](replay.log) with lower bound one. There are only three inverse determinants in this primitive. Generation by linear and quadratic fields finishes (1).

Apply the [spatial descent](README.md#spatial-descent) to the pure coefficient with three fourth traces, using (1). To check the only additional step, the integral of the last five-form $\eta_5$ is invariant. Vary one of the two intact fourth traces by the exterior derivative of a free three-form and integrate off this potential. Set $D$ constant by Darboux coordinates. The three two-forms and the undifferentiated potential give width at most four, and only the other fourth trace supplies a momentum strip. This cannot give the required fifth row eight after converting that trace to a vector. Polynomiality, polarization and the [translation argument](../../current.md#integration-and-gradient-shifts) give $\int\eta_5=0$ on the free currents. Descending gives the pure primitive. The residual single triple uses $(j,p)=(3,3)$ in (1).

Run [two-rows.sh](two-rows.sh) for the [two-prime ranks](two-rows.log) and [replay.sh](replay.sh) for the [constant-slot ranks](replay.log). The two-active-row program uses the doubled matrix units and scaled divergence-free monomials of the [one-row replay](../eight-transport/#replay). At most two units act, with sum of absolute coefficients at most $2(7+4+2+9)=44$ per unit before the triangle expansion. The sparse and residual reductions have the same bounds as in that replay. The test vector scalar product is accumulated in signed 64-bit integers.
