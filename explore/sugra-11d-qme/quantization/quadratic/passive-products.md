# Keeping the full passive change in the first curvature test

Take the [binary scalar calculation](singular-transition.md) on the punctured $(a,b)$ plane with $d=1,c=0$. Here we put the **entire** change $f_a=f_b+h^2/(36a^2b)$ in the first calculation. For an ordinary closed scalar input of frame degree five at $T=7,9$ whose leading symbol extends regularly across $d=0,c\ne0$, the leading Moyal transition is in the image of the first Hessian differential. This uses both the classical lifting equations through the second increment and the extension condition. It applies to the leading term of a closed input. For a second input with a prescribed nonzero differential one must take its coupling to the preceding weight into account.

The [rational calculation](passive-products.log) gives the following ranks on blocks with a nonzero curvature column.
$$
\begin{array}{c|r|r|r|r}
 T&\text{nonzero columns}&\text{boundary rank used}&
 \text{remaining after first equation}&\text{remaining after all tests}\\ \hline
 7&10027&93265&15&0\\
 9&50850&452505&65&0
\end{array}
$$
The final zero is at this filtered step on $d\ne0$. It does not identify a primitive at higher steps or on the other mixed charts.

## Filtered scalar functions

Use filtration degree one on $h$ and two on $f,\gamma$, the higher form deviations and the remaining vector letters. The exponents of passive poles enter with their signs. This filtration is finite at fixed effective weight on either normalized chart. The positive generators $\phi_{n,i}$, their supplementary weights $\delta$, and the operators $D_h,D_J$ are those of [the binary calculation](singular-transition.md#transition-matrices-over-the-punctured-plane). The horizontal reduction keeps the curvature $\gamma$ itself. At zero vector the fields used for evaluating scalar functions may be taken as
$$
 dz\wedge d\left(q+zy+P_3+\alpha y^2+\beta yt+ft+
                         \sum_{n\ge4}H_n(y,t)\right)+\gamma\,dy\wedge dt .
$$
Indeed the square equation here has only the rotation component, since the horizontal wedge with $dy\wedge dt$ sees just $dq$. At $\gamma=0$ the binary vector action is [equation (1)](singular-transition.md#the-binary-gauge-action).

For clarity, the use of functions in this comparison can also be checked by eliminating the linear pairs locally. After the supported residue pairs, split the remaining linear pairs over each affine chart. Correct the second member of each pair by its actual differential. The remaining even coordinates can be corrected to closed coordinates, since the linear complex has no odd cohomology. At each stage correct a first error by linear pair contraction. The passive ideal is stable by the [mixed reduction](mixed-two.md#keeping-all-jets-and-the-three-passive-poles). Thus the corrections to its coordinates can be made inside that ideal. There is no pure $h^2$ correction to a vector equation since the Hessian perturbation has the same common factor. Finiteness follows from the original effective weight. Restriction of the resulting even coordinates to the displayed family is the linear scalar comparison at leading order. Consequently this restriction detects their higher changes by successive subtraction. At $\gamma=0$ their restrictions annihilate the binary infinitesimal gauge directions: this is the coefficient of one vector in their closure equation at the displayed fields. Only the action (1) is needed for this assertion, since every binary direction there has a divergence-free lift. A change of a paired coordinate and its differential gives the same supported residue. Changes of the remaining passive coordinates act by substitution on the Laurent row.

Use $m=2r+s$ for the word $f^{-r}h^{-s}$, $r,s\ge1$, and $N=\lfloor(m-3)/2\rfloor$. Keep the [full passive basis](singular-transition.md#the-passive-transition) $X=bU_b,Y=a^2U_a$, with the two-dimensional coordinates $U_b,U_a,V$ defined there. The factor $X^{N-j}Y^j$ has supplementary weight $-4m+8+2N+4j$. In the absolute scalar group with $\gamma^{-u}$, $u=1,2$, write a typical input as
$$
                   X^{N-j}Y^j\gamma^{-u}p,\qquad 0\le j\le N ,
$$
where $p$ is a product of $k$ positive generators times a polynomial in $a,b$. For $d'=T-10$ put
$$
 w=\sum_{\text{positive factors}}(n-3)=2T+15-m-3u,\qquad
 v=d'+2u+4m-2N-8,\qquad \delta(p)=v-4j .                    \tag{1}
$$
The filtration degree on this word is $2k-m-2u$. Only $n\le27$ can occur. Indeed $n\le w+3\le30$, and $v-4j\le 5+4(30-n)$, excluding $28,29,30$ by the [generator weights](singular-transition.log).

The first classical transition is $hD_h$. At even $m$ multiplication by $h$ on this basis is the identity, and at odd $m$ it is
$$
                 (b\partial_X+a^2\partial_Y)/N                 \tag{2}
$$
with zero at $N=0$. The first-increment change of a positive generator is linear in the generators and in $h$. The lower coordinates have no change of increment one. To check this, use the half effective weights $-2,-1,-3,0,n-3$ on $f,h,\gamma,(a,b),\phi_{n,i}$ respectively, together with the filtration degrees above. The curvature is fixed. The only change of filtration degree zero on the two passive potentials is the shift already included. At the preserving step the curvature transition is $D_J$ on the positive generators. The possible change on $f$ is exact in the degree-five scalar functions as in [the preceding test](singular-transition.md#leading-cancellation-for-all-products). It can be removed in both charts since the change of $f$ in the passive gluing is additive.

## Regularity at the other end of the cubic chart

The overlap with $c\ne0,d=0$ is tested in the chart where the only Hessian coordinate is $\alpha$ and $h$ is one third of the determinant of the two translation columns and the Hessian column. On the normalized $b$ chart this is $2b\alpha$. In a neighborhood of $c\ne0,d=0$ the determinant coefficient on $\alpha$ is a unit, since $I\ne0$ there. The shear setting $c$ to zero preserves $\alpha y^2$ and takes $ft$ to $ft$ plus a term in $y$ absorbed by a translation of $z$.

Use the one-parameter test $c=3$, with $A,B$ the original coefficients of $y^3,y^2t$, and write $x=1/d$ for this calculation. Before restoring the torus weights, the normalized substitution is
$$
\begin{aligned}
 a&\mapsto Ax-Bx^2+2x^3,\qquad b\mapsto Bx-3x^2,\\
 g_{n,i}&\mapsto\sum_{l=0}^i
                \binom{n-l}{i-l}(-x)^{i-l} g_{n,l}.
\end{aligned}                                                  \tag{3}
$$
Here the $g$ on the right are the original positive potential coefficients. The shear is $t\mapsto t-xy$ and the remaining torus parameter has fourteenth power $d$. In (3) we extracted the factors $d^{24/14},d^{16/14}$ from the normalized cubic coefficients and $d^{(8i-4n-2)/14}$ from the normalized $g_{n,i}$. The weights of $f,h$ on the torus are both $-6$.

Expand in the $b$ chart and take the component $U_b^{N-l}V^l$. Apart from a common factor at this $l$, its coefficient from the word with index $j\ge l$ is
$$
               \binom jl a^{2(j-l)}b^{N-j-l}p .
$$
It multiplies $r=l+1,s=m-2-2l$. With the extracted powers just described, the overall power of $d$ is
$$
  \frac{8(d'+4s+2u)-4w-14k+6(r+s)}{14}
                =3m-15+2u-k-5l .
$$
Multiply the coefficient by the $l$-th power of the substituted $b$ to clear its denominator. Thus a necessary condition for regularity is that the $x$ degree after (3) in
$$
              \sum_{j\ge l}\binom jl a^{2(j-l)}b^{N-j}p_j
$$
be at most $3m-15+2u-k-3l$, where $p_j$ collects the words at index $j$. It suffices to impose this on the leading symbol. The coordinate change above preserves the filtration, and the restriction to the binary family is regular on the $I$ chart. The paired residues and the two invariant transgressions introduce no additional torus character. The calculation uses $l=N,N-1$ when nonnegative. In most blocks setting $A=B=0$ in (3) suffices. At $(T,m,u,k)=(9,17,1,4)$ use all coefficients in $A,B$ for factor degrees $(4,5,7,9)$ and $(4,7,7,7)$.

## The remaining nonlinear coefficient

A further necessary equation is used in the block $(9,19,1,5)$. In this paragraph set
$$
      U=\phi_{4,0},\qquad V_4=\phi_{4,1},\qquad
      W=\phi_{7,0},\qquad L=\phi_{6,2}.
$$
Their supplementary weights are $3,6,3,8$ respectively. The coefficient of
$$
                     Y^8 U V_4^2 W^2                            \tag{4}
$$
at this block must be zero. The factor $\gamma^{-1}$ is understood. Two consecutive tests prove this assertion.

First consider the only possible competitor needed below, the coefficient of $XY^8 U^2 V_4^3 W$ at $(m,u,k)=(21,1,6)$. Its positive weight is $27$ by (1). In $hD_h$ read
$$
                   Y^8 U^2 V_4^3\phi_{8,3}/(ab^3).
$$
Only a degree-seven factor can give the degree-eight factor, as the other factors have degree four. The remaining weight is $24$ before that degree-seven factor, so at $j=8$ only $W$ fits. At $j=9$ the entire available weight is $23$. The coefficient of $\phi_{8,3}/(ab^4)$ in $D_hW$ is $105138/83725$. Formula (2) multiplies it by $1/9$ here and lowers the inverse power of $b$ by one. Hence the competing coefficient vanishes.

Now in the second classical equation read the coefficient of
$$
                       Y^8 U V_4^3 W L/(a^3 b)                   \tag{5}
$$
at $m=19,u=1$. The following list verifies that the only contributing input is (4).

* A first differential of a correction could come from $m=20,j=8$ with available weight $25$. Replacing $L$ by a degree-five generator in the input costs at least $32-8+4=28$, and replacing $W$ by a degree-six generator costs at least $32-3+5=34$. No degree-three generator is present. Thus this coefficient is independent of such corrections.
* At the second increment a single linear replacement on a positive generator uses $h^2$, $f$ or $\gamma$, raising the degree by $2,2,3$ respectively. In the first two cases the source has $m=21$, and $j=8$ or $9$. Indeed multiplying by $h^2$ differentiates once in the passive basis. Multiplication by a chart coordinate $f$ differentiates in the $V$ direction with $U_a$ or $U_b$ held fixed, up to the common factor $1/N$, hence cannot increase $j$. The weights are $27,23$. Only $L$ can be produced, and the least possible source weight is $32-8+3=27$. This is precisely the competing coefficient excluded above. Two first replacements would need both a degree-five and a degree-six generator in place of $L,W$, costing at least $32-8-3+4+5=30$. This also covers using first-order chart corrections successively. For a $\gamma$ replacement the source has $m=19,u=2$ with weight $23$. Replacing $W$ by a degree-four generator already costs $32$.
* At this increment the parameters and $h$ cannot change, by their two weights. A change on $f$ could contain $\gamma$ times a degree-four generator. Here $\partial_f$ increases $m$ by two and multiplies the binomial model by a multiple of $V=36(a^2X-bY)$. At $m=17,u=2,j=7$ the available weight is $21$, less than $32-6=26$. The curvature is fixed.
* The remaining change is quadratic in positive generators at the original passive exponents. A pair of output degrees $n_1,n_2$ comes from degree $n_1+n_2-3$. At weight $21$ only the pair $V_4,L$ fits, leaving weight $18$ for the unchanged factors and weight three for $W$. Indeed two degree-four factors would cost at least $32-12+4=24$ in the input, and pairing $W$ with $V_4$ or $L$ costs at least $32-3-6+7$ or $32-3-8+6$ respectively. Thus the source is (4).

To compute the last coefficient, differentiate the binary gauge matrices in degrees four and six against each other. Write $B=\int H_y\,dt$ with zero constant. The two lists of output potentials from [the recursion](singular-transition.md#the-binary-gauge-action) are
$$
 \begin{aligned}
  &2yH+\{H,-2y^2t\},\quad3\{H,B\},\quad-y^2H_t,\\
  &H^2+\left\{H,-\int(4yH+\{H,-3y^2t\})\,dt\right\},
    \quad -4\left\{H,\int\{H,B\}\,dt\right\},
    \quad-y^4H_t,\quad-yH H_t.
 \end{aligned}
$$
Substitute $H=P_3$ plus a variation of the opposite degree and use the coefficient linear in this variation. Apply $W$ to the two lists. For the bilinear correction to $W$, its restriction against the unperturbed gauge columns in either argument must be the negative of the corresponding row. Solve these two equations together on each affine chart. The difference of the two solutions lies in the product of the two scalar kernels. The coefficient of $V_4 L/(a^3b)$ in the difference is $3976/7095$ by the [rational replay](passive-products.py). The product rule multiplies this by two for (4). This proves the required vanishing.

## Products and ranks

In each block (1) the first equation is the matrix $hD_h$ on inputs. For the output $D_J$ use the boundary columns of $hD_h$ from $m+1$, with the target weights of $D_J$ and the same number of factors. It is sufficient to use generators through degree thirty on these boundary columns. Treat all of the rows specified as necessary above as constraint rows. First pivot on the boundary columns in the output, then on the simultaneous input columns with the constraint rows ordered above the output. A further output pivot is exactly the rank contributed by inputs in the kernel of the constraints modulo the chosen boundary image. The first pass uses just the first equation. For each positive remainder the second pass adds the regularity tests, except that at $(9,19,1,5)$ it uses (4) instead. All ranks are over the rationals.

Run `python3 -IB passive-products.py | cmp - passive-products.log` in this directory with Python FLINT and SymPy. The replay computes the scalar matrices anew from `singular-transition.py`. Each nonempty second-pass line records $T,m,u,k$, the first three counts from the table and the second-pass tuple of nonzero columns, boundary rank, remaining rank and full rank.
