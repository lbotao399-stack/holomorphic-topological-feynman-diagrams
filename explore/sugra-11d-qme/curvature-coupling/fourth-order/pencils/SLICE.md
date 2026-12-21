# The nonlinear mixed rank-two slice

Use the orbit and coefficient factors of the [mixed calculation](TWO-MIXED.md) and the [initial bracket calculation](BRACKETS.md). In degree seventeen the supported group on this orbit has dimension at most $247$. The bounds for $b+j=0,1,2,3,4$ are $68,144,33,2,0$. The calculation is for the associated graded at fixed $b+j$. No assertion about the image of the physical class follows from this bound.

## All vector equations first

In the formal frame resolution at the orbit, let $J$ count vector and frame ghosts. Filter by internal degree minus principal weight plus $J-j$, excluding the Čech degree. The Čech differential and the Koszul operator for the vector equations $(F\wedge F)^\sharp/2$ preserve this filtration. Here $F$ is the full closed two-form starting in linear order. The vector action, vector brackets, frame differential and translation transport raise the filtration by two. The excess and the number of frame ghosts bound it in each degree.

The formal zero locus of the vector equations at this orbit is smooth. Indeed take
$$
 R=s+zy+H(y,t),\qquad F=dz\wedge dR,\qquad
 H=ay^2+byt+ct^2+\sum_{\substack{l+m\ge3\\\mathrm{form\ tests}}}h_{l,m} y^l t^m .
$$
Act by the frames and the positive divergence-free fields. The resulting family lies in the zero locus. Its linear span at the base point is the entire kernel of the linearized equations. In the first form order this is the orbit tangent space plus the three displayed quadratics. In every higher order this is precisely the statement that the odd adjoint homology has the representatives $B_{l,m}$. Choose complements to the stabilizer directions in the acting fields. The family on these complements and the displayed coefficients is formally invertible onto the kernel coordinates. Choosing independent equations in the complementary directions gives a regular system. The remaining equations vanish on its zero set because the family parametrizes it. These arguments hold in finite Taylor truncations, taking the vector equations through order one higher than the last form order. The coordinate changes are triangular by Taylor order and formal in the first-jet chart.

Consequently the Koszul homology has the functions of this smooth locus and the exterior algebra dual to vector tests modulo
$$
 [F,\eta],\qquad d\eta=0,\qquad \eta\text{ of order at least one}.
$$
Indeed these are exactly the images of the derivative of the equations. No shift is contributed by the independent regular equations. The remaining support is the vanishing of $a,b,c$, giving the all-negative row in degree three. This follows by using the Koszul contraction on every Čech chart inverting an independent equation.

The next operator is the Chevalley–Eilenberg operator for fields acting on the locus, with the indicated quotient of tests, together with transport. For a field $X$ the parameter action is $-\mathcal L_X F$. An image $[F,\eta]$ has zero action by Jacobi and $[F,F]=0$. The bracket with a parameter-dependent action preserves the image by the derivation identity, including the parameter derivative of $\eta$. This verifies the quotient directly. On the selected orbit coordinates the projected operator has the coordinate and its differential as a formal de Rham pair. Dividing out these pairs restricts to the displayed slice and the fields whose combined action is tangent to it. To see the comparison, filter by order in these pairs. In positive order the Euler contraction divided by the pair degree contracts the formal de Rham operator. One can use the formal group coordinates from the parametrizing family, transporting the tests back by that group element. The orbit fields in these coordinates act by translation of the group coordinate, commuting with transported slice fields. The contraction then acts only on the orbit factor. For the relative frame complex take reductive invariants, as in the [frame argument](RANK3.md). This argument works with support because the positive transformations fix the first form and the slice support is independent of the orbit coordinates.

## The scalar lifts

Write $f$ for a Hamiltonian on $z,R$. The horizontal components of the combined spatial and parameter field are
$$
 Xz=f_R,\qquad (X+\delta)R=-f_z .
$$
Use $f=z^pR^{q+1}/(q+1)$ for $H_{p,q}$ and $f=-z^{p+2}/(p+2)$ for $V_p$, including $V_1$. Use a vertical Hamiltonian $U(z,y,t)$ with $Xy=U_t$, $Xt=-U_y$. For $T_{r,l}$, including $S=T_{0,1}$, set $f=0$ and
$$
 U(z,y,0)=-\frac{r!l!}{(r+l+1)!}z^r y^{r+l+1}.
$$
This coefficient follows from the projection $\Pi$ in the bracket calculation. The other listed fields have $U(z,y,0)=0$.

Tangency to $s=0$ requires
$$
 \delta H=-\frac{d}{dz}f(z,zy+H)-(z+H_y)U_t+H_tU_y .
$$
Here the derivative is at fixed $y,t$. Starting from the highest power of $z$, cancel each positive power by the $-zU_t$ term. Integrate in $t$ with the stated initial value. The constant term gives $\delta H$. A discrepancy $c_0z^i y^j t^k$ with $i>0$ is canceled by adding $c_0z^{i-1} y^j t^{k+1}/(k+1)$ to $U$. Each further correction has a lower $z$ power. The spatial action on $s$ is
$$
 Xs=-f_z-yf_R-(z+H_y)U_t+H_tU_y-\delta H.
$$
The right side is divisible by $s$. Use $Xx^i=x^i(Xs)/(2s)$. In radial and angular variables the volume is $dR\,d\theta\,dy\,dt\,dz$ with $\theta$ the polar angle on the two $x$ coordinates. The triangular change from $s$ has unit Jacobian, including for the combined parameter action. Both planar Hamiltonian fields have zero divergence. This proves spatial divergence zero, and the lift is polynomial order by order.

For the bracket of two lifts, the horizontal Hamiltonian is obtained by their planar bracket. The independent vertical value at $t=0$ is the restriction of
$$
 (f_i)_R\partial_z U_j-(f_j)_R\partial_z U_i
       +(U_i)_t(U_j)_y-(U_i)_y(U_j)_t .
$$
The parameter derivatives of $U(z,y,0)$ vanish. Evaluate at $R=zy+H(y,0)$. Functions of $z,R$ can be subtracted from a vertical Hamiltonian without changing its field. Thus, whenever $i\ge j$, eliminate $z^iy^j$ by subtracting $z^{i-j}R^j$ and continuing downwards in $z$. The surviving $i<j$ coefficients give the $T$ parameters.

To check this reduction, a vertical Hamiltonian vanishing on the graph $s=0$ is $sK$. Its field is the image of
$$
 d\left(K(x^1dx^2-x^2dx^1)/2\right)
$$
under the bracket with $F$. This follows by writing the primitive as $sK\,d\theta$ and wedging with $dz\wedge dR$. The graph value after subtracting a function of $z,R$ is determined by its restriction to $t=0$ and the parameter action. Indeed a difference with zero restriction there satisfies $(z+H_y)U_t=H_tU_y$ on the graph. The same descending recursion makes it zero. A constant term in $K$ is exceptional because the primitive then gives a constant two-form. It is the linear shear
$$
 E=-H_t\partial_y+(z+H_y)\partial_t .
$$
Keep this generator separately. Only brackets between linear fields can produce its linear coefficient. The lifts reduce to the listed linear homology basis at $H=0$ modulo the images. Thus together with the remaining frame fields they form a basis in the formal chart.

## The linear fields and rotation invariants

The two doublets lifted over the full scalar family are
$$
 A_i=(z+H_y)\partial_{x^i}-x^i\partial_y,\qquad
 C_i=x^i\partial_t-H_t\partial_{x^i}.
$$
They and $E$ are brackets of $F$ with constant two-forms. Their commutator with a combined scalar lift is the bracket of $F$ with the Lie derivative of that constant form. Only the constant part of this derivative survives. Direct differentiation gives $[A_i,C_j]=\delta_{ij}E$ modulo rotations. The extra terms of the doublet brackets are the $x$ rotation times the second derivatives of $H$. Their constant parts lie in the relative rotation algebra. The remaining parts are images of the corresponding multiples of $dy\wedge dt$, closed because the multipliers depend on $y,t$.

Write $V=V_1$. Its linear part has $Xy=z-2ay-bt$, $Xt=2at$. On the normal quadratics and the doublets the actions are
$$
\begin{array}{c|ccc|cc}
 &\delta a&\delta b&\delta c &[\ ,A_i]&[\ ,C_i]\\ \hline
 S&-b&-2c&0&C_i&0\\
 V&4a^2&2ab&b^2-4ac&2a A_i&-b A_i-2a C_i\\
 E&0&0&0&b A_i+2a C_i&-2c A_i-b C_i
\end{array}
$$
For $V$ the recursion gives $U=zt-\int_0^t H_y(y,w)\,dw$. In particular $[S,V]$ has linear part $-E+6aS$. Its higher vertical terms are included by the preceding projection. All scalar lifts commute with $E$ in the quotient since their linear fields preserve $dx^1\wedge dx^2$. The three matrices on the doublets have trace zero.

Let $\omega=A_1^*\wedge C_1^*+A_2^*\wedge C_2^*$ in the exterior algebra of doublet cochains. Its rotation invariants consist of $1,\omega,\omega^2$ and a three-dimensional primitive space in exterior degree two killed by $\omega$. On the first three, $d\omega=0$ and
$$
 d E^*=S^*\wedge V^*-\omega,\qquad
 d(S^*\wedge V^*)=0 .
$$
Writing $u=S^*\wedge V^*$ gives $u^2=0$, $\omega^3=0$. The two pairs with sources $E^*,E^*\omega$ split off, leaving the scalar lines generated by $1$ and $E^*(\omega^2+u\omega)$. These have ideal degrees $g=0,5$.

On the primitive space use the dual chain basis
$$
 A_1\wedge A_2,\quad
 (C_1\wedge A_2+A_1\wedge C_2)/2,\quad
 C_1\wedge C_2
$$
in positions $t=-1,0,1$, respectively. The matrix of $S$ sends position $t$ to $t+1$ with coefficient $1-t$. The matrices of $V,E$ are the symmetric squares of the infinitesimal actions in the table, acting by the Leibniz rule. Both counts of $E^*$ occur here, with ideal degrees $g=2,3$. They must be computed together because $dE^*=u$ on this space and $E$ acts on the primitive basis. These two terms cancel the $-E$ contribution in the commutator of the $S,V$ actions.

## Finite matrices

For positive coefficient count first filter the action algebroid by pole order. The normal coefficients drop out and translation transport vanishes on its kernel and cokernel factors. More explicitly one first takes transport at the base point by filtering by action-ghost count at fixed pole. The transport complex is a tensor factor there. The next induced action on its cohomology suffices for an upper bound. Filter those factors as in the [initial calculation](BRACKETS.md), retaining only $S$. The ideal calculation there now applies with the entire scalar action at $a=b=c=0$. This also gives upper bounds for individual pole orders when the coefficient count is zero.

In the zero-coefficient calculation let $K$ count the exterior scalar tests including $S,V$ and excluding $E$. The quantity $(16+g+K)/2$ is the sum of the weights $(e+1)/2$ of the positive vector letters and $e/2$ of the positive form letters, with $e$ the corresponding positive excess. The differential preserves this sum. The initial calculation permits only $(g,K)=(0,2),(2,2),(3,1),(5,1),(3,5),(5,5)$ in the middle. The last two are exhausted by the fixed-pole estimate. For the others use all three normal variables.

On dual chains let $m$ count positive form tests. For a Laurent coefficient $a^{-A-1}b^{-B-1}c^{-C-1}$ put $n=A+B+C$ and $L=m-n$. At fixed pole use $L=m$. An operation on $r+2$ inputs lowers $L$ by $r$. Each normal variable in such a monomial raises its corresponding inverse exponent in the dual matrix. Derivatives of the Laurent monomials are taken before dualizing. For example the dual coefficient of $V$ in the direction $A\mapsto A+1$ is $4(A+2)+2(B+1)-4(C+1)$ before including the primitive action. On positive symmetric factors the differential pairing gives a factorial for each repeated label in the operation. The ordinary chain signs are those of the bracket calculation.

The replay uses successive blocks in decreasing $L$, then increasing $n$ and then increasing flag of $E$. At fixed pole it suffices to use the strings that survived the initial bound. For $K=5$ one can take the interval from one below the least surviving $m$ through the greatest surviving $m$. Both excluded pieces have zero cohomology in the middle by the initial test. At other fixed poles all three neighboring character spaces are enumerated. In the normal calculation the complete middle space is checked against the initial character. A subquotient interval in $L$ containing the middle gives an upper bound since the discarded terms have zero middle dimension.

The largest required operation order is the interval width plus two. In weight $M$ the output of a single operation has weight at most $M-L_{\min}+1$, since at least $L_{\min}-1$ other positive forms remain. The replay checks the resulting bounds $10$ at fixed pole and $8$ with the normals. It checks all consecutive products modulo $1009$. For the ranks, eliminate the diagonal blocks and use simultaneous free columns to test the residual matrix. Concretely, choose the free entries, solve the triangular pivot equations, verify each equation and pass the remaining right-hand sides to later blocks. The rank of the final residual columns plus the diagonal ranks is a lower bound, regardless of the choice of free entries.

| $g$ | Lower exterior count | Middle | Higher exterior count | Two rank lower bounds | Remainder at most |
|---|---:|---:|---:|---:|---:|
| 0 | 5,793 | 4,766 | 1,460 | 3,433 and 1,333 | 0 |
| 2 and 3 | 128,769 | 176,618 | 111,373 | 93,781 and 82,797 | 40 |
| 5 | 29,224 | 98,282 | 121,911 | 29,224 and 69,030 | 28 |

Run `python3 -IB nonlinear.py | cmp - nonlinear.log` with a C++20 compiler. The fixed-pole tests add upper bounds $144,33,2$ at positive coefficient counts. The remaining directions are upper bounds on this page. Neither their persistence nor a nonzero pairing with the fourth residual has been proved.
