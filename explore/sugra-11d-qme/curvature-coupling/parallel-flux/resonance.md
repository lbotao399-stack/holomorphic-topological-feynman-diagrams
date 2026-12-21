# Two K3 moduli at fixed quantized flux

In the [rank-three calculation](rank_three.md) take $a_2^2=b_1^2$. The potential vanishes along the two correlated boosts of the negative line and the real period plane. The possible flux charges and numbers of integral level types are
$$
\begin{array}{c|rrrr}
 q &6&12&18&24\\\hline
 a_2^2=b_1^2&4&8&12&16\\
 \text{level types}&4&6&8&14 .
\end{array}
$$
The [level list](resonance.log) records all triples. For $q=24$ the six massive photons have squared mass $16(2\pi\ell_p)^6/(V_1V_2)$. Of the 116 harmonic metric fields, 40 have zero mass, 74 have this squared mass and two have four times this squared mass.

## Integral classification

Put $n=a_2^2=b_1^2$. With $Q_{L_i}$ the intersection forms on the saturated images, the condition is
$$
 NQ_{L_2}N^{\mathsf T}Q_{L_1}=n I_3 .
$$
Conversely this equation gives a scaled isometry between the two real spaces of signature $(2,1)$. Choose any positive two-plane in the first and the corresponding plane in the second. Its perpendicular line specifies the negative direction. A generic choice avoids all integral roots on the two lines. Positive Kähler classes in the complements can then be chosen by the [same chamber argument](rank_three.md#unequal-entries). The resulting flux is primitive of type $(2,2)$. This gives two real period parameters. A generic line has no rational vector, so the generic Picard ranks are nineteen.

Since $q=3n/2\le24$, the [parity calculation](rank_three.md#integral-levels-and-parity) gives $n\in\{4,8,12,16\}$. For a Smith triple $d_1\mid d_2\mid d_3$, necessarily
$$
 d_3\mid n,\qquad 4d_1^2\mid n,\qquad 4(d_1 d_2 d_3)^2\mid n^3 .
$$
The first follows by solving for $n N^{-1}$, the second by applying parity to $N/d_1$, the third by taking determinants since both even ternary matrices have even determinant.

For all candidates except $(n;d_1,d_2,d_3)=(16;1,4,8)$ there is a permutation $(x,y,z)$ of the triple with $xy\mid n$ and $4z^2\mid n$. This is a [finite test](resonance.py) on divisors of four integers. With the hyperbolic plane $U$ of off-diagonal entry one take
$$
 N=\operatorname{diag}(x,y,z),\quad
 Q_{L_1}=U\oplus(2),\quad
 Q_{L_2}=\frac n{xy}U\oplus\left(\frac n{2z^2}\right).
$$
These are even lattices of the required signatures. The matrix product is $n I_3$.

For the exception use independent bases making $N=\operatorname{diag}(1,4,8)$. Both determinants must be $-2$ by the product equation. Now
$$
 Q_{L_2}^{-1}=\frac1{16}N^{\mathsf T}Q_{L_1}N .
$$
The bottom two-by-two block has all entries even. Twice the inverse is integral of rank one modulo two, since the determinant of $Q_{L_2}$ has exactly one factor of two. Its last two diagonal entries vanish modulo two, so by symmetry and rank one its last two columns vanish modulo two. Thus in the inverse itself only the first diagonal entry can have denominator two. Every term of the determinant using that entry multiplies it by two even entries. The determinant is integral, contradicting $-1/2$.

## A fixed flux with unbounded period discriminant

Use $Q_{L_1}=Q_{L_2}=4\operatorname{diag}(1,1,-1)$, $N=I_3$. Then $q=24$, with no membrane sources. In each factor choose the Kähler class generically in the orthogonal complement of $L_i$, avoiding every integral class outside $L_i$ that would be orthogonal to it. Since each square in $L_i$ is a multiple of four, no root is orthogonal to the corresponding metric three-plane for any of the following periods.

For any integer $j\ge0$ take the columns
$$
 \begin{array}{c|ccc}
 &p_i&q_i&r_i\\\hline
 i=1&(j+1,0,j)&(0,1,0)&(j,0,j+1)\\
 i=2&(j+1,0,-j)&(0,1,0)&(-j,0,j+1).
 \end{array}
$$
The period plane on each side is spanned by $p_i,q_i$. Put $d=2j+1$. Their Gram matrix is $\operatorname{diag}(4d,4)$ and $r_i^2=-4d$. The two period columns generate the saturated integral plane by the coprime minors $j,j+1$. The coefficient matrix of the flux obeys
$$
 I_3=\underbrace{q_1q_2^{\mathsf T}+\frac{p_1p_2^{\mathsf T}}d}_{G_1}
        +\underbrace{\frac{r_1r_2^{\mathsf T}}d}_{G_0}.
$$
Both denominators are exactly $d$, because the two negative vectors are primitive. Each period discriminant is $16d$. The infinitely many distinct attractive surface pairs lie in the same continuous flux family. The determinant growth does not count isolated vacua. This also distinguishes the family from the case of [separately integral parallel flux](k3_levels.md).

## Wrapped membrane on this family

Let $z$ be the boost angle, $\cosh z=(j+1)/\sqrt d$, $\sinh z=j/\sqrt d$, so $e^{2z}=d$. The two correlated changes of period contribute $-2|\partial z|^2$ to the kinetic term in the [product-metric calculation](k3_mass.md#metric-calculation). The same path exists at real $z$ by replacing $p_1/\sqrt d,p_2/\sqrt d$ with $(\cosh z,0,\pm\sinh z)$. The positive lines along these columns have intersection-unit generators obtained by dividing by two.

On the first K3 take the primitive null class $\delta=(1,0,1)$. It pairs to zero with the original Kähler direction and $q_1$, and to $2e^{-z}$ with the intersection-unit positive line. Rotate the hyperkähler complex structure of this metric so that the latter line is the Kähler direction. This is a choice for calculating minimal area. The rotated Kähler form is $\sqrt{2V_1}$ times that unit vector. Therefore
$$
 \min_{[\Sigma]=\delta}\operatorname{Area}(\Sigma)
 =2\sqrt{2V_1}\,e^{-z},\qquad
 M_{\mathrm{M2}}=2T_{\mathrm{M2}}\sqrt{2V_1}\,e^{-z}.
$$

Indeed the Kähler calibration gives the lower bound. In the rotated structure the integral $(1,1)$ lattice is precisely the span of the first and third columns of the given coordinate basis, by the generic choice of the original Kähler class. It has no roots. Riemann–Roch gives $h^0(\delta)+h^0(-\delta)\ge2$ and $-\delta$ has negative area. Every irreducible component of an effective representative has nonnegative square by adjunction and the absence of roots. Their sum has square zero, forcing all components to lie on the same null ray by the intersection form. Primitivity gives a single reduced component. Two distinct members have zero intersection and hence no base points. A general member is smooth of genus one by Bertini and adjunction. It realizes the bound.

The second K3 gives the same formula with $V_2$ and $(1,0,-1)$. Their mixed flux pairing is $16(1-1)=0$. These are classical area and probe results at leading order for each fixed metric. Hyperkähler rotation need not preserve the complex structure selected by the flux. No quantum BPS multiplicity or uniform validity at shrinking area is assumed.

~~~sh
python3 -IB resonance.py | cmp - resonance.log
~~~
