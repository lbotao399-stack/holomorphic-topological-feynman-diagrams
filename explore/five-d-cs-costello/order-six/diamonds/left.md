# The common left side of 418–421

This calculation removes the first twelve lengths from the exterior
algebra of four [original graphs](../census/graphs_10.json). It keeps
their effect on currents and scalar denominators. Only a four-row
holomorphic determinant and two ordinary two-forms on the seven right
lengths remain. I use the incidence and length order of the
[original square formula](direct.md).

## Statement in original coordinates

Let $U$ be the six-cycle metric determinant, $A$ the determinant
on the three internal cycles of the left side, and $B$ that on
the two internal cycles of the right. Write
$$
 P=p_0+p_1,\quad \delta=[p_0,p_1],\quad \beta=[Y,P],\quad
 Y=y_{2\to7},\quad R=\frac{U}{AB},\quad
 T=t_1t_3(t_6t_9-t_5t_{11}),\quad F=\frac{\delta T}{A},
 \qquad X=\beta R+F.
$$
On each right edge use the row of coefficients of the currents
$(W_R,r_R,Y)$, where the first two are the currents entering
$4\to5$ and $4\to7$. In the order of the five paths
$45,46,47,56,57$ the rows are
$$
 (1,0,0),\quad(-1,-1,0),\quad(0,1,0),\quad
 (1,1,1),\quad(0,-1,-1).
$$
All segments on a path use the same row. Write the metric of these
rows in blocks with upper left $2\times2$ block $C$ and off-diagonal
column $k$. Thus $\det C=B$. Put
$$
 b=dk-dC\,C^{-1}k,\qquad \Omega_C=dC\,C^{-1}\wedge dC .
$$
Let $H_R$ be the product of the four holomorphic voltage forms
of the first two rows of the cycle basis, ordered by component
first. At the actual right currents define $L/B$ and $Q/B^2$ as
the radial coefficients of $H_R\wedge(\Omega_C)_{12}$ and
$H_R\wedge b_1\wedge b_2$ respectively. For instance, take the
coefficient of $dt_{12}\wedge\cdots\wedge dt_{17}$ and divide by
$t_{18}$. The forms are horizontal for radial variation of those
seven lengths, since the two internal voltage equations are zero,
and $b$ and $\Omega_C$ are horizontal as well.

The full signed density $D$ including the metric square root is
$$
 \boxed{\displaystyle
 U^{5/2} D=
 \sigma\,\frac{3X F^2}{8 T R^2}
 \left(\frac{X L}{B}+\frac{(X+4F)Q}{R B^2}\right).}
$$
In original segment order $\sigma=+1,+1,-1,-1$ on graphs
418, 419, 420, 421 respectively. The extra signs on the last
two are cancelled on passing to the five path lengths followed by
the two subdivision coordinates. Indeed moving these coordinates
from their positions immediately after their paths crosses $4-i$
later lengths for each marked path $i$, counted from zero.
The marked paths in 419–421 are $(0,4),(3,4),(2,3)$.
The signed right numerator in the opposite voltage convention is
$V=-BX$.

[Exact facet checks](left.py) · [Results](left.json)

## Left rank-one terms

Work at fixed currents and impose the holomorphic equations as in
[the first calculation](direct.md). On the left side retain the four
coordinates $x_0,x_1,x_{L1},x_{L2}$. The global cycle equation
determines the two cut lengths since the two corresponding current
vectors have nonzero determinant up to sign $\beta$. By linearity
we may assign their contributions separately to a variation of the
left side and one of the right side. Their only metric entry is
in the crossing direction $Y$.

Let $V_L$ be the four left columns of the first calculation restricted
to the rows $D_{\rm direct},W_L,r_L,Y$, where $D_{\rm direct}$ is
the current on $0\to9$. Write $x$ for the four coefficients in this
column order and let $\lambda=V_L^{-1}E_Y$. In the notation
$\alpha_L,k,\Delta_L$ of the first calculation, with $k$ here
denoting its scalar direct-current ratio, one has
$$
\begin{aligned}
 \det V_L&=-(1-k)\Delta_L,\\
 \lambda&=\left(
 -\frac{\beta}{\alpha_L(1-k)},\
 \frac{\beta}{\alpha_L(1-k)},\
 \frac1{\Delta_L},-\frac1{\Delta_L}\right)^{\mathsf T},\\
 \prod_i x_i&=\frac{-\delta T}{\beta(1-k)^2\Delta_L^2}.
\end{aligned}
$$
The last sign follows from the ordered outer determinant
$t_9t_6-t_{11}t_5$. The determinant of the left metric, including
its assigned crossing entry, is therefore $-\delta T/\beta$.
Its internal cofactor is $A$. Consequently
$$
 \tau=\sum_i\frac{\lambda_i^2}{x_i}=-\frac{\beta}{F}.
$$

Write $J_L$ for the determinant of the six left holomorphic forms
and the four $dx_i$ on the ten left segments. The left blocks of
the previous Jacobian give $J_L=\pm\alpha_L^2\delta/((1-k)\Delta_L)$.
Converting the four metric rows back to their original basis
multiplies the Pfaffian by $\det V_L$. Together with the determinant
of the two cut equations this gives the useful cancellation
$$
 J_L\beta\,\det V_L\prod_i\frac{\lambda_i}{x_i}
 =\pm\frac{\beta^4}{T}.
$$

## Mixed Pfaffian contraction

Return to $k$ denoting the right off-diagonal column. Complete the
right metric square at the point by subtracting $C^{-1}k$ in the
internal directions from the crossing cycle. This shear has determinant
one. Write $r$ for the resulting right crossing entry including its
assigned cut term. In the new frame the full metric and differential are
$$
 M'=
 \begin{pmatrix}\operatorname{diag}(x)+r\lambda\lambda^{\mathsf T}&0\\
 0&C\end{pmatrix},\qquad
 dM'=\begin{pmatrix}
 \operatorname{diag}(dx)+\lambda\lambda^{\mathsf T}dr&\lambda b^{\mathsf T}\\
 b\lambda^{\mathsf T}&dC
 \end{pmatrix}.
$$
Here the frame is frozen when taking the differential. The entry
$dr$ is the differential of the right Schur complement by direct
differentiation. It only uses right variables. The full crossing
resistance is $R=1/\tau+r$ by the determinant formula, so
$r=X/\beta$. Put $s=1+r\tau=R\tau$ and $\mu_i=\lambda_i/x_i$.

We need all four $dx_i$ in the Pfaffian because $H_R$ has no left
differentials. Using the rank-one inverse of the upper block, the
needed entries of $dM'(M')^{-1}\wedge dM'$ are
$$
\begin{array}{ll}
 \text{left pair }i,j & -(r/s)\mu_i\mu_j\,dx_i\wedge dx_j,\\
 \text{mixed pair }i,a & (\mu_i/s)\,dx_i\wedge b_a,\\
 \text{right pair }1,2 & (\Omega_C)_{12}+(\tau/s)b_1\wedge b_2 .
\end{array}
$$
The three matchings with a right pair give the first term below,
and the twelve matchings with two mixed pairs give the second.
Each Pfaffian permutation sign cancels the same differential
permutation sign. Omitting $\prod_i\mu_i$ and the four left
differentials leaves
$$
 3\frac{r^2}{s^2}\left((\Omega_C)_{12}
       +\frac{\tau}{s}b_1\wedge b_2\right)
 -12\frac r{s^3}b_1\wedge b_2 .
$$
Substitute $\tau=-\beta/F$, $r=X/\beta$, $s=-\beta R/F$.
Multiplying by $\beta^4/T$ and restoring the three factors $-1/2$
gives the claimed expression up to overall sign.

## Sign and continuation

As in the square formula, the sign left by these determinant
computations is constant as a rational-function identity. The
[replay](left.py) verifies nonzero left discriminant, required
denominators, full right rank and a nonzero result on each graph.
It compares the formula with the original nineteen-segment minor
expansion on three distinct frames, omitting global facets 0, 9 and
18 in succession. This fixes the sign on each graph. The algebraic
proof then extends through vanishing auxiliary denominators by
clearing them. In particular $F^2/T=\delta^2 T/A^2$ has no pole at
$T=0$. All original metric determinants used in the displayed
answer are positive in the open time domain.

~~~sh
python3 -B left.py > /tmp/diamond-left.json
cmp /tmp/diamond-left.json left.json
~~~
