# Two exterior letters at ninth and tenth orders

At $T=15,17$ and frame degrees $h=12,16$, the mixed scalar quotient in [normalized exterior degree zero](mixed-normal.md) vanishes. Together with the [frame degree zero calculation](mixed-higher.md) this removes the two-exterior restriction at both orders. We use only the first three polynomial degrees of the [cubic invariants](mixed-jacobian.md). The reduction of higher degrees is uniform.

## The lowest polynomial degree

Use the [total derivative coordinates](mixed-trace.md) $u_{j,k}=X^k b_{j,2}$ at $A=x=0$ and $\beta=u_{0,1}\ne0$. In particular $a=h_{0,3}=-(5/24)\beta$. Each remaining jet has positive cubic weight $m=3j+k-1$. The lowest index $k$ is $k_0=2$ for $j=0$ and $k_j=0$ for $j>0$. Count such positive-weight letters for the polynomial degree. An invariant has the form
$$
             G=a^{-d_0}F\big((a^{i+k}J_{i,k})_{i+k>0}\big),
 \qquad w=\frac{5(T-1)}2+\frac{5h}4,\qquad
 d_0=\frac{T-3}2+\frac{3h}4=\frac w5-1+\frac h2 .
$$
Here $F$ is homogeneous of cubic weight $w$, with each $J_{i,k}$ of weight $2i+3k$. The linear parts of these coefficients at $P=a y^3$ are independent, so $G$ and $F$ have the same lowest polynomial degree $L$. When computing coefficients in the positive jets we may put $a=1$ and $\beta=-24/5$. Indeed a monomial with $L$ letters and first indices $j_1,\ldots,j_L$ has a unique power $\beta^{-p}$, where
$$
                         p=d_0+L-\sum_{\substack{1\le\nu\le L\\\text{polarized slots}}} j_\nu .
$$
This follows from $S-3m=5(1-j)$ for each jet.

For a fixed ordered list of first indices polarize the degree-$L$ coefficient of $G$. In slot $\nu$ evaluate the variation of $u_{j_\nu,k}$ at $\xi_\nu^{k-k_{j_\nu}}$, with all other first indices zero in that variation. Take the mixed derivative in the $L$ independent slots. A necessary condition to lie in the cubic residue image is
$$
          \left(\sum_{\substack{1\le\nu\le L\\\text{polarized slots}}} \xi_\nu\right)^{\max(p-1,0)}
                     \quad\text{divides the resulting polynomial}.       \tag{1}
$$
To see this, take a normalized Laurent input $x A^{-p}F_p$. For $p>1$ the numerator is independent of $\beta$. Its residue is
$$
      \frac{1}{(p-1)!}
       (\beta^{-1}X)^{p-1}\left(\frac{F_p}{\beta}\right).
$$
On the positive jets $X$ shifts $k$ by one. Its derivative of $\beta$ introduces another positive jet. In the lowest degree the shift acts after polarization by multiplication by $\sum_\nu \xi_\nu$. This operation is injective on every positive degree by polarization. The inputs have no term constant in the positive jets in these weights, since the required $W$ weight forces a positive weight for $F_p$ at $p>1$, and the simple pole has cubic weight $w>0$ on its numerator. At $p=1$ all powers of $\beta$ in $F_1$ are nonnegative. Distinct leading poles therefore cannot cancel. This proves (1).

## A minor at every cubic weight

At weight $m>0$ put $d=\#\{(i,k)\ge0:2i+3k=m\}$. At $a=1$ the first $d$ jet directions
$$
                 (j,k)=(j,m+1-3j),\qquad 0\le j<d
$$
span the variations of the $d$ Jacobian coefficients. In particular these first indices satisfy $j\le m/6$.

We prove the minor for the corresponding potential directions $h_{j,m+3-3j}$. In linearizing the jet change of coordinates at the cubic, a term $a^l\,\delta h_{j',r}$ in $\delta u_{j,k}$ has $j'=j+l$ by the two gradings, with $l\ge0$. The diagonal is nonzero by the moment shift. Hence the first $d$ directions in the two coordinate systems span the same subspace. In the [Jacobian remainder calculation](mixed-jacobian.md#independence), write $q=R-zy-y^3$. The identity for $[R q^j y^r]$ gives an invertible triangular change from the first $d$ perturbations $[q^j y^{m+3-3j}]$ to
$$
                       [R^s y^{m+3-3s}],\qquad 0\le s<d .
$$

Put $Z=-z$. The relation from $L(y^{n-2})$ reads
$$
 [y^n]=\frac{2n-3}{2n-1}Z [y^{n-2}]
            +\frac{2(n-2)}{2n-1}R [y^{n-3}],
 \qquad n\ge2 ,
$$
with the second term absent at $n=2$. Regard each step as increasing the $Z$ or $R$ exponent by one at a lattice site $(i,k)$ with $n=m+3-2i-3k$. From the remainder $v+y b$ the negative Jacobian variation is $\partial_R v+\partial_Z b$. Hence the sink for the target monomial $Z^i R^k$ is $(i+1,k+1)$, with the final unit steps from $(i,k+1)$ and $(i+1,k)$ of weights $k+1$ and $i+1$, respectively. All weights are positive.

Order the sources $(0,s)$ by increasing $s$, and order the targets $(i_s,k_s)$ by increasing $k_s$. The latter runs in steps of two while $i_s$ decreases in steps of three. In the determinant expansion, pairs of paths meeting at a vertex cancel by swapping their tails at the first intersection. Disjoint paths can only match in the indicated order by planarity. One such family goes from $(0,s)$ horizontally to $(i_s,s)$, vertically to $(i_s,k_s+1)$ and by the final horizontal step to the sink. The paths are disjoint since $i_s$ decreases strictly and $k_s\ge s$. This proves the minor.

## Reduction to two slots

Suppose $L\ge3$. Choose the smallest weight $m$ appearing in the degree-$L$ polynomial in the linear Jacobian coefficients. By the minor one of the indicated jet directions with index $j\le m/6$ gives a nonzero derivative of this polynomial. In the corresponding slot of (1) take the coefficient of $\xi^{m+1-3j-k_j}$. All lower powers in that slot are zero by minimality of $m$. The divisor in (1) has nonzero constant term in that slot as a polynomial over the other slots. Consequently the extracted coefficient is divisible by the same power of the sum of the remaining frequencies.

Iterate until two slots remain. The nonzero quadratic polynomial so obtained has weight $v\le w-2$ and satisfies (1) with exponent
$$
        \max(D-j_1-j_2,0),\qquad
               D\ \ge\ d_0+L-1-\frac{w-v}{6}.
$$
In the four cases $(w,d_0)=(50,15),(55,18),(55,16),(60,19)$ it suffices to use
$$
       D=\begin{cases}
         \lceil(52+v)/6\rceil &4\le v\le53,\\
         \lceil(66+v)/6\rceil &54\le v\le58 .
       \end{cases}
$$
Indeed only the last of the four cases can reach $v>53$. At every indicated $v$ the [two-slot ranks](mixed-symbol.log) are full. Thus $L\le2$ for a nonzero invariant in the image.

## Linear and quadratic terms together

Let $G_1(j,k)$ and $G_2((j,k),(l,r))$ denote the linear and mixed second derivatives in the jets at $a=1$ and the pure cubic. They use only the linear and quadratic monomials of $F$. For the linear coefficients put $p_j=d_0+1-j$. Before applying the two-slot test to $G_2$, add the following correction for each ordered placement of its two slots that has the form $((0,k),(j,r))$ with $k\le p_j$,
$$
                  \frac{1}{\beta}\binom{p_j}{k}G_1(j,k+r-1).
                                                                  \tag{2}
$$
The corrected second derivative must satisfy (1) with $L=2$, thus $D=d_0+1$.

In fact the residue of $x A^{-p}F_p$ is the coefficient of $t^{p-1}$ in
$$
 \left(\beta+\sum_{k\ge2}u_{0,k}\frac{t^{k-1}}{k!}\right)^{-p}
                F_p\big((u_{j,r}(t))\big),\qquad
 u_{j,r}(t)=\sum_{l\ge0}u_{j,r+l}\frac{t^l}{l!}.
$$
This is the simple-root residue of the [trace calculation](mixed-trace.md). The denominator contributes at second degree only by differentiating it once against a linear numerator. Relative to the leading linear coefficient the contribution is $-p(p-1)!/(\beta k!(p-k)!)$. This proves (2). For $p=1$ no correction is needed. In all four cases each linear slot with $p_j>1$ has $k-k_j\ge p_j-1$, as checked in the replay.

## A third derivative at weight 55

For $(w,d_0)=(55,16)$ the preceding equations leave at most fifteen parameters. Take one derivative in $\gamma=u_{0,2}$, holding $\beta$ fixed, and the other two slots in first indices $j,l\ge1$. The first derivative of every $J_{i,k}$ in $\gamma$ is zero by weight. Hence the mixed third derivative $G_{3,\gamma}$ still uses only the linear and quadratic monomials of $F$. Set $p=d_0+2-j-l$. In the frequency variables of the last two slots, the necessary additional condition for $p\ge2$ is
$$
        (\xi_1+\xi_2)^p\quad\text{divides}\quad
       G_{3,\gamma}
           +\frac{p(p-1)}{2\beta}\frac{G_2}{\xi_1+\xi_2}.                 \tag{3}
$$
Here $G_2$ is already divisible by $(\xi_1+\xi_2)^{p-1}$ since neither slot has first index zero. In the coefficient formula the only possible denominator derivative is in $\gamma$ and gives the factor $-pt/(2\beta)$. The quadratic numerator shifts by the exponential of $t(\xi_1+\xi_2)$. The resulting coefficient is therefore $-p(p-1)/(2\beta)$ times the displayed quotient. The cubic numerator has pole $p+1$ and the $\gamma$ slot has frequency zero, proving (3).

## Ranks

The [replay](mixed-symbol.py) evaluates (1)–(3) at $\xi_1=1,\xi_2=-1+t$ and takes the required low powers of $t$. In (3) use only $j=1$ and $1\le l\le8$. The [Jacobian jet computation](mixed-symbol-jets.md) uses the inverse moment relations. All ranks below are lower bounds over $\mathbb F_{1009}$, hence over the rationals since the denominators are units.

| $T$ | $h$ | $w$ | Linear monomials | Quadratic monomials | Rank through (2) | Further rank from (3) |
|---:|---:|---:|---:|---:|---:|---:|
| 15 | 12 | 50 | 9 | 380 | 389 | 0 |
| 15 | 16 | 55 | 9 | 486 | 495 | 0 |
| 17 | 12 | 55 | 9 | 486 | 480 | 15 |
| 17 | 16 | 60 | 11 | 630 | 641 | 0 |

The ranks force the linear and quadratic terms of $F$ to vanish. The reduction to two slots rules out all higher leading degrees. The [cubic residue injection](mixed-cubic.md) then gives the asserted quotient vanishing.
