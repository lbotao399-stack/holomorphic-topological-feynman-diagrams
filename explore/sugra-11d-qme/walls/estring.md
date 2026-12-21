# E-string inflow from the wall hexagon

For $Q$ positive small instantons on one exceptional wall the [ten-dimensional heat numerator](physical.md) determines the normal-bundle dependence of the local six-dimensional anomaly. The [five-dimensional charge calculation](usp.md) and [threefold heat calculation](ewheel.md) use different diagrams.

## Localizing the wall index

Use the [physical trace prescription](k3.md) with anti-Hermitian curvatures divided by $2\pi$. Let $T$ be tangent to the six-manifold and $N$ its oriented real rank-four normal bundle inside the wall. Set $x=\operatorname{Tr}_{248}F^2/120$ for the regular background gauge curvature $F$. In the conventions of [Ohmori, Shimizu and Tachikawa (1.1)–(1.4)](https://arxiv.org/pdf/1404.3887#page=3),
$$
 \begin{aligned}
 I_4&=x+\tfrac14(p_1(T)+p_1(N)),\\
 -I_8&=\frac{X_8(T\oplus N)}{2\pi}
   =\frac{(p_1(T)-p_1(N))^2-4p_2(T)-4p_2(N)}{192}.
 \end{aligned}
$$
The two spin factors $L,R$ of $N$ give
$$
 p_1(N)=-2(c_2(L)+c_2(R)),\qquad
 \chi_4(N)=c_2(L)-c_2(R),\qquad p_2(N)=\chi_4(N)^2 .
$$
Here $\chi_4(N)$ is the Euler class with the orientation of a positive instanton.

Take a Thom class $U$ on the total space of $N$ with fibre integral one. The magnetic input is the shift $I_4\mapsto I_4+QU$ of [the Bianchi identity (2.21)](https://arxiv.org/pdf/1404.3887). This uses the downstairs charge. In the upstairs description a mirror doubles the source. Work in rational cohomology with compact fibre support for the difference. The pullback of $U$ to the zero section is $\chi_4(N)$, so the projection formula gives
$$
        \int_N U=1,\qquad \int_N U^2=\chi_4(N),\qquad
        \int_N U^3=\chi_4(N)^2 ,
$$
where the integrals are along the fibres. No multiplication of singular distributions is needed.

The open wheel and half of the closed wheel on one end give $I_4^3/6-I_4 I_8$ after division by $2\pi\mathrm i\hbar$. Subtract the smooth background. The purely gravitational term cancels already in this difference. The absolute half is fixed independently by [the six-vector test](README.md#per-wall-polynomial) and [the two K3 halves](k3.md#separate-gauge-and-gravitational-tests). Thus
$$
 \begin{aligned}
 \mathcal A_{E_8+\rm free}(Q)
 &=\int_N\left[\frac{(I_4+QU)^3-I_4^3}{6}-QU I_8\right]\\
 &=\boxed{\frac{Q^3}{6}p_2(N)+\frac{Q^2}{2}\chi_4(N)I_4
              +Q\left(\frac12 I_4^2-I_8\right)} .
 \end{aligned}
$$
In particular the mixed coefficients of $x c_2(L)$ and $x c_2(R)$ are respectively $Q(Q-1)/2$ and $-Q(Q+1)/2$. Setting the normal classes to zero recovers [the K3 transition](k3.md#separated-five-branes-and-the-transition).

## Separating branes

One bulk tensor and its hypermultiplet supply $\chi_4(N)^2/24-I_8$ by [the direct index](../../../subject/physics/m5/inflow.md#linking-sphere). Taking the difference of the wall anomaly at ranks $j$ and $j-1$ and subtracting this free pair gives
$$
 \begin{aligned}
 &\mathcal A_{E_8+\rm free}(j)-\mathcal A_{E_8+\rm free}(j-1)
                    -\frac{\chi_4(N)^2}{24}+I_8\\
 &\qquad=\frac12\left[I_4+\left(j-\frac12\right)\chi_4(N)\right]^2.
 \end{aligned}
$$
The relative sign inside the square and its shift by an integer per brane are checked by the [signed $USp(2Q)$ weights](usp.md#signed-weights). For a substack of $s=Q-m$ coincident branes the [bulk result](../../../subject/physics/m5/inflow.md) includes the centre and equals $s^3p_2(N)/24-sI_8$. Subtracting it and the rank-$m$ wall result leaves
$$
      \frac{s}{2}\left[I_4+\left(m+\frac{s}{2}\right)\chi_4(N)\right]^2 .
$$
This is the [diagonal-source test](usp.md#a-proper-substack) with squared charge $s$.

## Holomorphic restriction

Use the [threefold normal bundle](../../../subject/physics/m5/inflow.md#twisted-free-field-check) with $s=c_1$ now the tangent first Chern class, $c_2,c_3$ the next tangent Chern classes and $\pm u$ the flavour doublet roots. Thus $c_2(L)=-u^2$, $c_2(R)=-s^2/4$, $n=\chi_4(N)=s^2/4-u^2$. Substitution gives
$$
 \begin{aligned}
 -I_8&=(s c_3-c_2 n)/24,\\
 dH_j&=I_4+(j-\tfrac12)n=x+\tfrac12(s^2-c_2)+(j-1)n,\\
 \mathcal A_{E_8+\rm free}(Q)
 &=\frac Q{24}(n^2+s c_3-c_2 n)
    +\frac12\sum_{\substack{1\le j\le Q\\\text{orthonormal brane metric}}}(dH_j)^2 .
 \end{aligned}
$$
The [threefold replay](ewheel.md) gives the first term from four-gons and the second from exchanges of the two-form field, on arbitrary even currents with conserved holomorphic momenta.

Subtract the centre-of-mass hypermultiplet
$$
 \mathcal A_{\rm free}
  =\frac{7p_1(T)^2-4p_2(T)}{5760}
        +\frac{p_1(T)c_2(L)}{48}+\frac{c_2(L)^2}{24}.
$$
For the resulting interacting anomaly $\mathcal A_{E_8}$,
$$
  \left.\mathcal A_{E_8}(1)\right|_{s=0}
   =\frac{x^2}{2}-\frac{x c_2}{2}+\frac{29c_2^2}{240},\qquad
  [u^4]\mathcal A_{E_8}(Q)=\frac{(Q-1)(4Q^2-2Q+1)}{24}.
$$
At rank one the full dependence on $u$ disappears even when $s\ne0$. The calculation uses local anomaly matching and the stated magnetic charge. It does not construct an interacting E-string path integral.

[Exact Thom reduction](estring.py) · [symbolic results](estring.log).
