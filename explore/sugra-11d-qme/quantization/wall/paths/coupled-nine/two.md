# One intact fourth trace on the rank-two stratum

In the [coupled equation](README.md) with $(h,s,r)=(4,5,2)$ take the rank $p=2,3$ exterior test $U$. The point complex with five closed two-forms $D$ and one closed four-form $C_4$ satisfies
$$
                             H^3(d_X)=0
$$
at weight $45+j$ in vector degree $j$. The main extra condition on the possible rank-two support comes from a family of exact symmetries of the **varied** two-form.

## The leading tensor

Write $C_4=\iota_Y\Omega$. Filter first by Taylor order $d$ on $Y$. On the associated graded only the linear coordinate action on this slot remains. At degree three it suffices to use $0\le d\le11$. Before the volume substitution the order-$d$ closed four-form has Young diagram $(d+1,1,1,1)$, by taking the kernel of exterior differentiation. It has to fit in the five-row determinant rectangle of width nine with the three upper vector indices added. In particular $d+1\le12$. This uses the traceless-linear invariants, which suffice by complete reducibility. The full tensor of symmetric derivatives of a vector contains the divergence-free symbol as a direct summand for the linear action. We can therefore test on $\xi^d\otimes y$ with arbitrary covector $\xi$ and vector $y$. The determinant exponent is now eight.

The [rank-four calculation](open.md) works on each such graded piece. The [support argument](../marked-three/#the-invariant-on-the-rank-two-stratum) thus reduces the problem to an invariant Laurent section $T$ with three normal equations to the rank-two stratum. Take the largest pole order $k$ and the first nonzero Taylor order $m$ of its leading tensor on normalized forms about
$$
        D_B=dx_1\wedge dx_2+\iota_{Bz}\nu_3,\qquad
        \nu_3=dz_1\wedge dz_2\wedge dz_3,\qquad \operatorname{tr}B=0.
$$
Take generic distinct nonzero eigenvalues $\lambda_i$ of $B$. As in the [first variation argument](../marked-three/#first-variation-order), at this order all orbit directions in any variation slot vanish. The extra tensor action would involve a lower Taylor coefficient. Thus it suffices to use potentials
$$
                 f(x) u^{r+1}d\log z_i,\qquad u=z_1z_2z_3,\qquad r\ge0
$$
in the eigenframe, taking the exterior derivative for the variation. These are polynomial in $z$. The two independent vertical curls at each $r$ have arbitrary horizontal coefficients. Denote the sum of the $m$ mode numbers $r$ by $R$. Projection onto the modes holds at distinct nonzero resonant eigenvalues by regularity.

In one component let $I$ be the set of vertical indices of $U$, $a=|I|$, and let $\beta_i$ be the exponents of the vertical components of $\xi$, with $b=\sum_i\beta_i$. Put $c=1$ if $y$ is vertical along axis $v$, and $c=0$ otherwise, omitting all $v$ terms then. In the normal equations take each vertical two-form entry labelled by its missing vertical axis. The diagonal determinant-one torus gives the unique possible exponents $-1-j_i$ of the Laurent monomial:
$$
             j_i=n-\mathbf1_{i\in I}-\beta_i+\mathbf1_{i=v},
             \qquad k=3n-a-b+c.
$$
A component with a negative $j_i$ is zero. In particular $n\ge0$.

Write $M$ for the polynomial degree in $B$ plus $m$. The vertical dilation gives
$$
        3(M+R)-2(k+3)+a+b-c=24,\qquad M=10+2n-a-b+c-R .
$$
In the horizontal directions take the horizontal part of $\xi$ along $dx_1$ by covariance. Set $x_U=1$ if the horizontal part of $U$ includes $dx_2$ and $x_U=0$ otherwise. If $p-a=1$ and $d=b$, choose $dx_1$ alone, varying $y$ freely. Set $y_2=1$ for horizontal output along axis two, zero otherwise. For the derivative orders $A_i$ of the horizontal functions in the variations, separate horizontal dilations with $D$ divided by the area factor give
$$
 \begin{aligned}
    L&=8-5+M-(k+3)=10-n-R,\\
    A_1&=L-(d-b)-(p-a-x_U)+(1-c-y_2),\\
    A_2&=L-x_U+y_2 .
 \end{aligned}
$$
Both orders are nonnegative. Hence $L\ge0$ and $n\le10$. Also $x_U=1$ requires $L\ge1$. Indeed at $L=0$ it would require $y_2=1$, $d=b$ and $p-a=1$, a component already covered by the choice of horizontal basis.

## Polynomial coefficients

Proceed in increasing $a+b-c$, then decreasing $R$, then decreasing number $\ell$ of variations in the $b_r$ direction of the [companion probe](../marked-three/#a-regular-companion-probe). For its two background parameters write $B_0,C_0$ in place of $b,c$. Its coordinate weights on $(p_0,q_0,z_1,z_2,z_3)$ are $(0,-1,5,1,3)$, with $D$ divided by weight five. The regular vertical frame is
$$
         \partial_{q_0}-C_0\partial_{z_1},\quad
         \partial_{z_2},\quad \partial_{z_3},
$$
with covectors $dq_0,dz_2,dz_3$ of weights $-1,1,3$. Test the horizontal covectors by $dp_0,dz_1+C_0dq_0$ and horizontal vectors by $\partial_{p_0},\partial_{q_0}$. In normalized coordinates the horizontal error in $dq_0$ lowers $a+b-c$. The other horizontal tests are pure and rescaled by nonzero factors for $C_0\ne0$. The higher corrections to the two companion variations raise $R$ as in the linked calculation.

Test all $k$ normal factors on the first normal equation, the $23$ entry. Its pole weight is $9+k$. For the ordered companion axes write $w_i=-2,0,2$, respectively. Including $U,\xi,y$, the weight of the remaining polynomial in $B_0,C_0$ of weights $4,6$ is
$$
\begin{aligned}
  N &=
 9+k+5x_U+a+b-c+y_2+3R-4\ell-A_2-(64-25)
        +\sum_{i\in I}w_i+\sum_i w_i\beta_i-w_v\\
    &=6x_U-4(L+\ell)+\sum_{i\in I}w_i+\sum_iw_i\beta_i-w_v .
\end{aligned}
$$
Here the last term is omitted for $c=0$. The coefficient is polynomial because the original frame has a unit two-form entry for every $B_0,C_0$, including $C_0=0$. The use of the normalized coordinates to identify its values only requires a dense open.

If $R>\ell$, the [resonance bracket](../marked-three/#the-resonance-on-leading-variations) at $(\lambda_1,\lambda_2,\lambda_3)=(2,1,-3)$ forces every such coefficient to vanish there. Indeed $z_2^2\partial_{z_1}$ has zero linear part at the origin, hence acts trivially on all three test tensors there. For a mode of order at least two the bracket on a nonprojecting input gives both directions. In the remaining case some mode-one slot is a $g_1$ variation, its $b_1$ companion is already zero by descent in $\ell$, and the bracket gives an independent direction. Thus each weighted homogeneous polynomial vanishes at $(B_0,C_0)=(7,6)$. It is divisible by
$$
                         343 C_0^2-36 B_0^3,
$$
as follows by grouping the monomials with exponent steps $(3,-2)$. Divide this common factor out in the generic test. The resulting base weight, before the $w_i$ terms, is
$$
                 6x_U-4(L+\ell)-12\mathbf1_{R>\ell}.                  \tag{1}
$$
In any case where the base is greater than $-6$, no division is used.

## Two angular symmetries of the whole family

Use the [moving spatial point](../marked-three/#the-same-shear-on-the-entire-laurent-section) on the family $D_B$ plus the $m$ labelled variations in the eigenframe. Pull the **whole** Laurent section back at $(0,z)$ and take the coefficient linear in each variation. The leading part of order $k$ comes solely from the leading tensor and the linear normal substitution $n_i=\lambda_i z_i$. Lower pole orders stay lower since the graph stays at $z=0$. Differentiating the linear substitution would involve a vanished lower Taylor coefficient at order $k$. Point covariance implies ambient tensor covariance by using the origin-fixing jet of each transformation at the moving point. This works for all the extra test slots because $Y$ has been replaced by its graded symbol.

Write the vertical and mixed part of the varied form as the exterior derivative of
$$
            H_1(x,u)d\log z_1+H_2(x,u)d\log z_2+H_3(x,u)d\log u .
$$
Indeed replace $d\log z_3$ by $d\log u-d\log z_1-d\log z_2$. The background also has this form, with each $H_i$ a constant times $u$ and the first two constants not both zero. For every homogeneous quadratic polynomial $g$ in two arguments put
$$
  a_i=\partial_i g(H_1,H_2)\quad(i=1,2),\qquad
  a_3=-a_1-a_2,\qquad
  W=\sum_i a_i z_i\partial_{z_i}.
$$
Then $W(u)=0$, $\operatorname{div}W=\sum_i(a_i+u\partial_u a_i)=0$, and
$$
                   \iota_W D=-d g(H_1,H_2).
$$
Thus $W$ preserves the entire varied form. At the background its value is $u Z_A$, where $Z_A=\sum_i A_i z_i\partial_{z_i}$ with any $\sum_i A_i=0$. In fact a symmetric two-by-two matrix applied to the fixed nonzero pair of constants takes every value. All these expressions extend across the axes as polynomials.

In the infinitesimal action at order $k-3$, higher powers of $u$ in $W$ and the horizontal derivatives of its coefficients drop out. The latter contain at least four vertical factors. Terms in which a variation hits $W$ multiply a lower Taylor coefficient of the leading tensor and vanish. The part $u\mathcal L_{Z_A}$ also vanishes since the family is invariant under constant traceless diagonal fields. What remains is the tensor action of the Jacobian $Z_A\otimes du$.

For the row indexed by $(I,v,\beta)$ let $P$ denote the coefficient in the raw Laurent basis $\prod_i z_i^{-1-j_i}$. Set $P=0$ whenever some $j_i<0$. Write $N_{il}$ for the matrix unit sending $e_l$ to $e_i$ on each upper exterior and symmetric tensor index and acting by minus the transpose on the lower output index. The entry of the Jacobian on this unit is $A_i u z_i/z_l$. When the unit changes a row, the monomial factor adjusts the new Laurent exponents exactly, decreasing the new $j$ by one on **each** axis. Consequently the equations are
$$
      \left(\sum_{i,l} A_i N_{il}P\right)_{I,v,\beta}=0
                      \quad\text{if }\min_i j_i\ge1 .                 \tag{2}
$$
Here $A=(1,0,-1),(0,1,-1)$ suffice. The two rows of angular constraints are valid at generic eigenvalues. In particular they still hold after the polynomial division in (1).

## A shorter bound for the resonant shear

For the weights still needing a shear, no polynomial division was made. At $(2,1,-3)$ take $z_1\mapsto z_1+t z_2^2$, which fixes the background. Each $b_r$ potential has shear degree at most $r+1$. In every $g_r$ position we can choose a horizontal function times
$$
                   u^r (z_2z_3\,dz_1-2z_1z_3\,dz_2).
$$
Its vertical curl has direction $(r+1)(2,1,-3)$ at mode $r$. This is independent of the $b_r$ direction. The latter kills the derivative of $\operatorname{tr}B^3$, whereas the direction $B$ gives $3\operatorname{tr}B^3\ne0$. The same comparison applies at each $r$ since projection of the companion monomial $Z_2^{3r+1}$ multiplies the projected linear variation by a common nonzero scalar. Replacing any $g_r$ by the $b_r$ direction gives a leading test already eliminated by descent in $\ell$. Thus the chosen directions detect the desired leading coefficient. The factor in parentheses is shear invariant, so the degree now costs only $r$.

The coefficient linear in each variation of the full pulled-back distribution for this family therefore has shear degree at most $R+\ell$. This is multilinearity in the variations of the field, including the dependence of the normal substitution. The shear generator on the ambient tensor is
$$
                  z_2^2\partial_{z_1}-2z_2N_{12}.
$$
It lowers pole order by one, hence its $q$th power on the leading part vanishes for $q>R+\ell$, independently of lower orders. In the raw basis after $s$ steps each row has indices $j+s(1,-2,0)$. A further step is
$$
          P\longmapsto -(1+j_1+s)P-2N_{12}P,                         \tag{3}
$$
where the first term is diagonal by row. Discard the rows with negative updated index after each step.

## Finite test and descent

Use eigenvalues $(t,1,-1-t)$, so $B_0=t^2+t+1$ and $C_0=t(t+1)$. In the regular vertical frame the eigenvectors have columns $(1,\lambda_i,\lambda_i^2)^T$. Denote the matrix of columns by $V$. Its first row is all ones. The first normal equation is therefore the sum of the three eigenframe equations up to a common nonzero factor. Changing tensor components on the tested polynomial gives
$$
             \Lambda^a V^{-1}\otimes (V^T)^{\otimes c}
                                   \otimes \operatorname{Sym}^b V^{-1}.
$$
For the resulting row value $S$ require $S=0$ if any $j_i<0$. Otherwise recover $P$ up to a common nonzero scalar by
$$
                    P=S\prod_i j_i!\,\lambda_i^{-j_i}.
$$
Indeed the residue of the $k$th power of the sum of the normal equations against this pole is $k!/\prod_i j_i!$. The linear normal substitution supplies the factors $\lambda_i^{-1-j_i}$. Determinants of the frame changes, the normalization of the eigenvectors by a common scalar, and the horizontal rescalings are common to all the tested rows. The transformation is invertible on the full tensor before enforcing the zero rows.

Take one unknown for each monomial $B_0^i C_0^l$ with $4i+6l$ equal to the row weight in (1) plus the $w_i$ terms. Apply the zero rows and (2) at $t=8,10,11,14$. The bounds $R+L=10-n$, $L\ge x_U$ and (1) give the following sufficient tests. Every even base below $-8$ is covered by $-6$ or $-8$ by multiplying the entire putative solution by a power of $B_0$. For a base greater than $-6$ one has $R\le\ell$ and the indicated powers in (3) exceed $R+\ell$ where needed.

| Base | $n$ | Shear power at $t=2$ | Sectors | Columns | Rank before shear | Joint rank |
|---:|---|---:|---:|---:|---:|---:|
| $-8$ | $0$ through $10$ | | 816 | 13911 | 13911 | 13911 |
| $-6$ | $0$ through $10$ | | 816 | 19679 | 19679 | 19679 |
| $-4$ | $9,10$ | | 192 | 7240 | 7240 | 7240 |
| $-2$ | $8,9$ | 3 | 192 | 9608 | 9588 | 9608 |
| $0$ | $10$ | 1 | 96 | 6164 | 6140 | 6164 |
| $2$ | $9$ | 1 | 96 | 7662 | 7624 | 7662 |

The [test](poles.py) includes every $0\le a\le3$, $0\le b\le11$, $0\le c\le1$ with $k\ge0$. Its [ranks](poles.log) at both primes 1009 and 1013 give full column rank over the rationals. The tensor vanishes, contradicting the choice of its first nonzero Taylor coefficient. This proves the point assertion on each graded piece and hence on the filtered complex.

For the [spatial descent](README.md#spatial-descent), the rank-four calculation supplies degrees zero through two on polynomial jets. The last five-form $\eta_5$ has invariant integral. Vary its only fourth trace by the exterior derivative of a free three-form, integrate off that potential, and set $D$ constant by Darboux coordinates. The five two-forms and one undifferentiated potential have total width at most six, less than nine. Polynomiality and the [integrated gradient injection](../../current.md#integration-and-gradient-shifts) give $\int\eta_5=0$. Thus $\eta_5$ is a spatial derivative and the descent removes the pure component. The residual single triple uses the same point assertion with $p=3$.

Run `python3 -IB poles.py | cmp - poles.log` with NumPy and python-flint. The integer arrays hold residues below 1013 between steps. Each matrix unit contributes at most $11+1+1$ in absolute tensor multiplicity per output row and the Kronecker products multiply at most three residues. Factorials and determinant expansions use Python integers.
