# Three M5 sheets and the cubic current

Use the [ordered Miura product](screening.md) at $Q_5=3$. Here $J_i$ denotes the current on sheet $i$ with the centre removed, obtained by subtracting $(J_1+J_2+J_3)/3$ from each of the original currents. The sheet metric before projection is the orthonormal metric $\delta_{ij}$. The projected contraction is
$$
 J_1+J_2+J_3=0,\qquad
 \left.J_i(z)J_j(w)\right|_{\mathrm{sing}}
     =\frac{\kappa(\delta_{ij}-1/3)}{(z-w)^2}.
$$
For $d=-2\lambda_0(x+y)$, $\kappa=-4\lambda_0^2xy$, multiply the factors with elementary Wick ordering, using $\partial J_i=J_i'+J_i\partial$ in the operator product. With every derivative on the right this gives
$$
 \begin{aligned}
 :\!(d\partial+J_1)(d\partial+J_2)(d\partial+J_3)\!:
   &=(d\partial)^3+U_2\,d\partial+U_3,\\
 U_2&=:J_1J_2:+:J_1J_3:+:J_2J_3:+d(J_2'+2J_3'),\\
 U_3&=:J_1J_2J_3:
  +d\big(:J_1J_3':+:J_2'J_3:+:J_2J_3':\big)+d^2J_3'' .
 \end{aligned}
$$
At $d=0$ retain these polynomial coefficients. The stress tensor and the weight-three primary in this Miura convention are
$$
 T=-\frac{U_2}{\kappa},\qquad W=U_3-\frac d2 U_2',\qquad
 c_L=2-\frac{24d^2}{\kappa}=2+24\frac{(x+y)^2}{xy}.
$$
In particular no rescaling of $W$ by its norm is made.

## Wick contractions

For $t=z-w$ the contracted derivatives of orders $r,s$ give
$$
 \frac{(-1)^r(1+r+s)!\,\kappa(\delta_{ij}-1/3)}{t^{2+r+s}} .
$$
Pair the first left letter with each right letter or keep it free. Recurse on the remaining left letters. For total pole order $p$ from the pairs, Taylor expand the product of free left letters through order $p$ for the finite part, and $p-1$ for the singular part. This gives
$$
 \begin{aligned}
 \left.T(z)T(w)\right|_{\mathrm{sing}}
 &=\frac{c_L}{2t^4}+\frac{2T}{t^2}+\frac{T'}{t},\\
 \left.T(z)W(w)\right|_{\mathrm{sing}}
 &=\frac{3W}{t^2}+\frac{W'}t .
 \end{aligned}
$$
For the weight-four combination $\Lambda=:TT:-3T''/10$, the normal product $:TT:$ is the $t^0$ coefficient of $T(z)T(w)$. It includes Taylor terms from contractions. All fields on the right are at $w$. The [symbolic products](spin3.py) are
$$
 \begin{aligned}
 \left.T(z)\Lambda(w)\right|_{\mathrm{sing}}
 &=\frac{(22+5c_L)T}{5t^4}+\frac{4\Lambda}{t^2}+\frac{\Lambda'}t,\\
 \left.W(z)W(w)\right|_{\mathrm{sing}}
 &=\frac{\kappa^3(22+5c_L)}{48}
 \left(\frac{c_L}{3t^6}+\frac{2T}{t^4}+\frac{T'}{t^3}
            +\frac{3T''}{10t^2}+\frac{T'''}{15t}\right)
       +\frac{\kappa^3}{3}\left(\frac{2\Lambda}{t^2}+\frac{\Lambda'}{t}\right).
 \end{aligned}
$$
For a direct check at order six, the cubic, quadratic and linear parts of $W$ must each pair with the same number of letters. With $J_3=-J_1-J_2$ they are
$$
 -:J_1^2J_2:-:J_1J_2^2:,\quad
 -\frac d2\big(3:J_1J_2':+:J_1'J_2:+2:J_2J_2':\big),\quad
 -\frac{d^2}{2}J_2'' .
$$
The three full contractions give
$$
 \frac{4\kappa^3}{9}-7d^2\kappa^2+20d^4\kappa
 =\frac{\kappa(12d^2-\kappa)(15d^2-4\kappa)}9 .
$$

## Resonant weights

At $x/y=-3/5,-5/3$ one has $15d^2=4\kappa$, hence $c_L=-22/5$. The cubic self-product reduces to
$$
 \left.W(z)W(w)\right|_{\mathrm{sing}}
   =\frac{\kappa^3}{3}\left(\frac{2\Lambda}{t^2}+\frac{\Lambda'}t\right).
$$
The coefficient of $:J_1^4:$ in the second pole is $2\kappa/3\ne0$. The sixth pole vanishes but the cubic field and its product survive in the free-field image. The displayed $T\Lambda$ product makes $\Lambda$ primary there. At $x/y=-3/4,-4/3$ instead $12d^2=\kappa$, hence $c_L=0$. Only the sixth pole of the generically nonzero terms vanishes. The fourth pole is $11\kappa^3T/12$.

For each coprime pair $p,q>0$ at $x/y=-p/q$ the [transverse jet equation](M5_LINE.md#surviving-jets) reads
$$
 p(i+1)=q(j+1),\qquad i=qk-1,\quad j=pk-1,\quad k=1,2,\ldots .
$$
Thus the first additional constant modes occur at transverse powers $(4,2),(2,4)$ for the first pair of ratios and $(3,2),(2,3)$ for the second. The operator products here concern the screened Heisenberg fields before taking any simple quotient. They do not include other sectors of the resonant cohomology.

Run `python3 -IB spin3.py | cmp - spin3.log`. The [Wick replay](spin3.log) uses independent $\kappa,d$ throughout the identities. Its specialized tests use the elementary factors of [Gaiotto–Rapčák (3.3)](https://arxiv.org/abs/2012.04118v1), in which the field multiplying the derivative-free term has level $-xy$.
