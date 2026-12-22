# A point mark and the four-vector term at determinant nine

Consider the [point complex](../marked-three/) with $s$ copies of a single closed two-form $D$ and one undifferentiated exterior mark $U$ of rank $p$. At vector degree $h$ count $5N+h$ lower indices including all form indices, with the $h$ upper vector labels contracted. Then
$$
      H^h(d_X)=0,\qquad N\ge8,\quad 1\le s\le N-2,\quad
                 0\le p\le5,\quad 0\le h\le3 .                      \tag{1}
$$
Here $p=0$ allows a scalar. For $N=9$ the cases $(s,p)=(7,2),(7,3),(6,5)$ remove the paired four-vector term with a single fourth trace, its accompanying triple and the unsourced quintuple.

## Normal weights

Use the [rank-four contraction](../marked-scaling.md#point-assertion). Its base weight is $10N+10v-10b$ for $v$ vertical ghosts and $b\le1$ vertical indices of $U$, so the open contributes nothing. Off the origin in the space of constant two-forms the remaining support has codimension three. The [point support argument](../marked-three/#the-invariant-on-the-rank-two-stratum) gives zero through degree two. In degree three take the top normal pole order $k$ of an invariant section and its [first nonzero variation](../marked-three/#first-variation-order) at the rank-two background $D_B$. The graph normalization, mode projection and regularity of the companion probe there use neither the determinant exponent nor the rank of the exterior mark.

Let $a$ be the number of vertical marked indices and $q=p-a$ the number of horizontal ones, so $0\le a\le3$ and $0\le q\le2$. Test in order of increasing $a$. Write $I$ for the vertical eigenaxis subset of a component of $U$. The normal exponents are $-1-j_i$ with
$$
                    j_i=n-\mathbf1_{i\in I},\qquad k=3n-a.
$$
Let $m$ count the variation slots and $R$ be the sum of their mode indices. Let $M$ be $m$ plus the degree in the background eigenvalues and $A$ the horizontal derivative degree. The two dilations in the [normal weight calculation](../marked-three/#weights-of-the-normal-poles) give
$$
 \begin{aligned}
    3(M+R)-2(k+3)+a&=3N,\\
    A-2M+2(k+3)+q&=2N-2s,\\
    M&=N+2+2n-a-R,\\
    A&=4N-2-2s-q-2n-2R.
 \end{aligned}
$$
Put $\delta=N-2-s$ and $u=N+1+\delta-\lceil q/2\rceil-n-R$. Then
$$
                     A=2u+(q\bmod2),\qquad u\ge0 .
$$
A mode-zero slot needs at least one horizontal derivative, so $m\le A+R$.

Use the [same companion probe](../marked-three/#a-regular-companion-probe) with parameters $b,c$, coordinates $p_0,q_0,z_1,z_2,z_3$ and vertical tests $\gamma_i$ of weights $-1,1,3$. For $q=0,1,2$ take the horizontal mark respectively $1,dp_0,dp_0\wedge(dz_1+c\,dq_0)$, wedged with any $a$ distinct $\gamma_i$. In the one-index case horizontal linear covariance recovers the other direction. Components of smaller vertical degree vanish by induction. Writing $w_U$ for the total test weight gives
$$
             w_U\le5\mathbf1_{q=2}+a(4-a).
$$
The number of $q_0$ derivatives is $A_2=u+(q\bmod2)$ by equality of horizontal degrees including the mark. With $l$ variations of type $b_r$ the companion coefficient is regular at the origin of the $(b,c)$ plane and has degree
$$
 \begin{aligned}
 L &=9+k+w_U+3R-4l-A_2-(8N-5s)\\
   &=2-2\delta-3\lceil q/2\rceil-(q\bmod2)
                     +w_U-a-4(u+l),\qquad \deg b=4,\quad\deg c=6 .
 \end{aligned}
$$
For $q=0,1,2$ the respective upper bounds are $4,0,6$ minus $2\delta+4(u+l)$. Thus every nonzero coefficient is a multiple of one of $1,b,c$, and $u+l\le1$, with $u+l=0$ when $q=1$.

## Ambient shear

Apply the [resonance on leading variations](../marked-three/#the-resonance-on-leading-variations) at eigenvalues $(2,1,-3)$. Each possible monomial is nonzero at $(b,c)=(7,6)$. At fixed $a$, descending in $R$ and then $l$ removes $R>l$ by the two independent resonant directions for a mode at least two, or by the one resonant direction and the already vanishing $b_1$ test for a mode one.

For $R\le l$ we have
$$
       n\ge N-1,\qquad R+m+1\le A+2R+1\le3 .
$$
Indeed $u+R\le1$ for even $q$ and $u=R=0$ for odd $q$. Apply the [finite shear to the entire Laurent section](../marked-three/#the-same-shear-on-the-entire-laurent-section) with power $d=R+m+1$. Its diagonal $\xi_1^d\partial_{\xi_2}^{2d}$ is injective on the leading components since $j_2\ge n-1\ge N-2\ge6$. The exterior-index term is triangular on every exterior power. The transformed $m$-linear coefficient has shear degree at most $R+m$, giving zero at this power and hence zero leading tensor. This proves (1). The [arithmetic test](weights.py) checks the [order-nine cases](weights.log).

## The coupled term

For $N=9$, use the [triple equation](../spin-nine/contact.md#the-terms-of-highest-trace-count) on seven copies of $D$,
$$
     P=\int\alpha\wedge C_4,\qquad \nabla\omega=\partial\alpha .
$$
The second equality is a hypothesis supplied by the spinor component. Here $\partial$ is the spatial exterior differential and $\nabla$ the [point differential](../oriented.md#the-two-tangent-operators). The form $\partial\omega$ has vector degree three and spatial degree three, hence pairs with a rank-two mark. Apply (1) successively to obtain
$$
  \partial\omega=\nabla\eta_3,\qquad
  \partial\eta_3=\nabla\eta_4,\qquad
  \partial\eta_4=\nabla\eta_5 ,
$$
where the subscript is spatial degree. The integral of $\eta_5$ is invariant under transport. Vary a two-form by the exterior derivative of a free one-form potential and integrate by parts off the potential. On the rank-four open put $D$ constant by volume-preserving Darboux coordinates. The six remaining copies supply twelve indices, fewer than the required $45-2+1=44$, so this variation is zero. Polarization and the [translation bound](../../current.md#integration-and-gradient-shifts) give $\int\eta_5=0$ on free closed currents. The [spatial descent](../marked-three/#descent-of-the-fourth-trace) applies unchanged since seven two-form modules suffice for exactness. In particular
$$
      \omega-\nabla\chi_2=\partial\lambda,\qquad
      \alpha-\nabla\lambda=\partial\chi_0,\qquad
      P=d_X\int\lambda\wedge C_4 .
$$
Subtracting the full pair boundary includes the metric completion. Any remaining closed one-triple point coefficient of degree three with seven currents vanishes by (1) at $p=3$. A closed one-quintuple with six currents vanishes at $p=5$.
