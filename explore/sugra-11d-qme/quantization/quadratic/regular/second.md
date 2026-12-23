# Second Hamiltonian variation on the rotation family

Use the [same background and Euler convention](variation.md), at unit cubic coupling. Take the [differentiated seven-field primitive](../../../curvature-coupling/third-order/constant-forms/ward.md) $K$ with $QK=-\{J,J\}/2$. The potential variation at one odd vector is
$$
  (V_K\gamma)_{\text{linear in }X}
   =\frac3{10}H_{yyyyy}
        \big((\Delta_x^2 X^y)\,dz-(\Delta_x^2 X^z)\,dy\big).
                                                               \tag{1}
$$
For the two vector slots write $p,q'$ for their respective derivative covectors. As in the [first variation](variation.md#polarization), $p_x$ denotes restriction to the three transverse directions, with $p_x^2=p_x\cdot p_x$ computed using the inverse Hessian of $q$. The symbol of the first bilinear expression is
$$
 B(p,q')=H_{yy}\big(p_x^2(q'_x)^2-(p_x\cdot q'_x)^2\big)
        +p_x^2(q'_y)^2+p_y^2(q'_x)^2-2p_y q'_y(p_x\cdot q'_x).
$$
The second bilinear differential operator $C$ has symbol
$$
\begin{aligned}
 C(p,q')={}&\tfrac3{10} B(p,q')^2\\
 &+\tfrac15\big(p_x^2(q'_x)^2-(p_x\cdot q'_x)^2\big)
   \Big(2H_{yyy}\big[
      p_y\big((q'_x)^2-p_x\cdot q'_x\big)
        +q'_y\big(p_x^2-p_x\cdot q'_x\big)\big]\\
 &\hspace{52mm} +H_{yyyy}\big(3p_x^2+3(q'_x)^2+2p_x\cdot q'_x\big)\Big).
                                                               \tag{2}
\end{aligned}
$$
All derivatives act on the two arguments alone. The square in (2) is polynomial multiplication of symbols at the same point. For $i=y,z$,
$$
 (V_K X^i)_{\text{quadratic in }X}=-C(X^a,\partial_a X^i).        \tag{3}
$$
The contracted slot includes all five spatial directions. The identities hold for arbitrary divergence-free $X$ before restriction to the rotation axis. In particular (1) and (3) retain the linear dependence of $X$ on the rotation coordinates. The order-two variation of the lifted field also requires varying [the first insertion](insertion.md) on the corrected lift.

## Which terms of the primitive enter?

The [constant-form construction](../../../curvature-coupling/third-order/constant-forms/ward.md#1-equations-on-the-seven-input-symbol) gives $K=-P_1-P_3-P_5-P_7$ in the stated convention, with the subscript denoting potential count. The only term contributing to (1) and (3) is $-P_5$. After eliminating the momentum of the varied slot each remaining potential still has at least two derivatives. Thus $L\,dy$ drops out. All other unvaried potentials are $-R\,dz$.

The vector variation of $P_7$ vanishes at zero vectors on this family. Indeed its columns have five determinants and six background covectors $dz$. Its derivative in one arbitrary additional potential direction also vanishes in the required components. To see this take five backgrounds, the additional potential and the varied slot. The five background covectors must occupy distinct determinants. For the $z$ output a repetition remains. For the $y$ output each determinant needs three transverse directions. A background contributes either two transverse derivatives from $q$ or none from $H$. The additional potential contributes at most five transverse momenta and its covector. If even one background uses $H$, the total is at most $8+5+1=14<15$. If all five use $q$, the available derivative count is at most $10+5=15$, below the necessary $25-7=18$. This deals also with a potential correction of exterior count two.

## Coefficient calculation

Regenerate the [497 columns](../../../curvature-coupling/third-order/constant-forms/ward.json) for $P_5$ with the [original determinant generator](../../../curvature-coupling/third-order/constant-forms/symbols.cpp). Use its signed permutations with the stored numerators and denominator. There are $496$ nonzero numerators giving $123360$ signed terms. Number the two vector slots $0,1$ and the five potential slots $2,\ldots,6$ as in that generator. For (1) vary the first vector. For (3) vary potential six and polarize the two vectors. The unvaried potential factors carry divisors $5!$ and $4!$, respectively. Insert the negative sum of the six unvaried momenta for the varied momentum in each determinant and in both vector pairings. A repeated covector in a determinant gives zero. Preserve the exterior sign when sorting the five entries.

For the contraction with $R$ use the three diagonal terms of the Hessian of $q$ and all binary derivatives of $H$. If $m$ slots take the transverse Hessian, (1) requires $2m+4\ge12$ since a single vector momentum supplies at most one transverse direction per determinant. The bound for (3) is $2m+8\ge12$. Thus $m\ge4,2$ respectively. One transverse direction occurs at most six times across the four determinants and two vector pairings, hence at most three Hessians can use it. For multiplicities $m_1,m_2,m_3$ on the axes and $k$ remaining binary slots, permutation symmetry leaves divisor
$$
                  m_1!\,m_2!\,m_3!\,k! .
$$
For each binary slot of derivative order $j$, use the tensor power of $dy+b\,dz$ with a separate parameter $b$. Replace its coefficient of $b^\ell$ by the corresponding contribution for $\partial_y^{j-\ell}\partial_z^\ell H$. Indeed the coefficient already sums the tensor placements of the $\ell$ occurrences of $dz$. This covers mixed derivatives and all binary Hessians.

The [exact contraction](second.py) reads the [signed terms](second.cpp) and performs those steps over the rationals. For (3) it then eliminates the product of the first transverse component of each wave with the same component of its momentum by the respective divergence equation. The leading products use disjoint variables. The comparison polynomial for the ordered input polarizations $u,v$ is
$$
                  -C(p,q')\big(q'(u)v^i-p(v)u^i\big).
$$
The two terms use the symmetry of (2). The [numbers of nonzero coefficients](second.log) are

| Output | After momentum conservation | After background contraction | After divergence equations | Discrepancies |
|---|---:|---:|---:|---:|
| Potential | 9130 | 12 | 12 | 0 |
| Vector $z$ | 9380 | 5078 | 3596 | 0 |
| Vector $y$ | 176064 | 20556 | 3596 | 0 |

Run `python3 -IB second.py | cmp - second.log` with a C++20 compiler. The potential comparison keeps both vector polarizations arbitrary, including the test vector for the Euler derivative. No choice of a seventh-order interaction is used.
