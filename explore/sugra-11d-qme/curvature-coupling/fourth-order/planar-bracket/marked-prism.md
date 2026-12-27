# One cubic vertex on the ten prism classes with a bare triangle

Use the [soft frame and first variation](projections.md) and classes $11,14,17,20,22,23,24,25,26,27$ of the [three-input census](soft_prism.md#contracting-the-triangle). These account for 30 of the 200 graph and soft-slot choices. Their contribution to $[\tau^3]D\mathcal O_4(x)[x^3]$ with automorphism divisors is
$$
 \begin{aligned}
 &\frac{1652524816261173680754409396545684108293}{214740725382167100035634561374688416256000000}\pi^2\\
 &\quad-\frac{243705868682232443601745306198983653}{312559107473208367167983905992081408000000}\pi^4<0.
 \end{aligned}
$$
The sign follows from $3141592653<10^{9}\pi<3141592654$, using $10,11$ terms for the lower bound and $11,10$ for the upper in the alternating series for $16\arctan(1/5)-4\arctan(1/239)$. The [soft equation](projections.md#the-remaining-two-coordinates) multiplies the displayed subtotal by $-(384/\pi)^2/210$ in $[dV^2]c_7$.

## Variation of the contracted triangle

For $F(x)=x+\epsilon x^3$ the soft vertex supplies $F'(0)=1$. At the nine other vertices, write $z_v$ for the area and $\delta$ for its variation in [the summed insertion](soft_sites.md#the-graph-with-three-inputs). The product rule gives
$$
 \begin{aligned}
 [\epsilon]\prod_v F(z_v)
 &=\prod_v z_v \sum_{\substack{v\\\mathrm{vertices}}}z_v^2,\\
 [\epsilon]\delta\prod_v F(z_v)
 &=\left(\delta\prod_v z_v\right)
       \sum_{\substack{v\\\mathrm{vertices}}}z_v^2
 +2\prod_v z_v \sum_{\substack{v\\\mathrm{vertices}}}z_v\,\delta z_v .
 \end{aligned}
$$
The determinant variation uses only the first line. The second line accounts for the factor three when the same vertex is varied and marked.

Use the notation of [the contracted density (2)](soft_prism.md#the-four-inner-weights). At inner corner $i$ the area is $-u_i\Delta$. The inner-cycle component of its logarithmic variation follows from the $*$ row of $\phi_i I-R'$,
$$
 \frac{AW}{2\Delta}
 \left(
  \frac{X_i}{u_i}\sum_{\substack{j\\\mathrm{leads}}}\frac{X_j}{u_j}
     -2\frac{X_i^2}{u_i^2}
 \right)
 +\frac{A^2W}{2\Delta}J^{\mathsf T}G^{-1}J .
$$
In the first parentheses multiply by $W^2$ to obtain
$$
 -w_i^2 X_i^2+
 \sum_{\substack{j\ne i\\\mathrm{leads}}} w_i w_j X_i X_j .
$$
The extra term from the product rule weights this by $2u_i^2\Delta^2$. Since $2X_iX_j=X_k^2-X_i^2-X_j^2$ for distinct indices, the coefficient of $\Delta^2X_i^2$ including the ordinary product marking is
$$
 \begin{aligned}
 \widehat H_i={}&H_i(u_0^2+u_1^2+u_2^2)-2u_i^2w_i^2\\
 &-(u_i^2+u_j^2)w_iw_j-(u_i^2+u_k^2)w_iw_k
 +(u_j^2+u_k^2)w_jw_k .
 \end{aligned}
$$

Thus in (2) replace the first sum over leads by
$$
 \sum_{\substack{i\\\mathrm{leads}}}X_i^2
 \left(
 H_i\sum_{\substack{v\\\mathrm{outside}}}z_v^2+\Delta^2\widehat H_i
 \right).
$$
In the term multiplying $-\sqrt A\,W^2\Delta$, replace $B J^{\mathsf T}G^{-1}S+C$ by
$$
 \begin{aligned}
 &(B J^{\mathsf T}G^{-1}S+C)
 \left(\sum_{\substack{v\\\mathrm{outside}}}z_v^2
       +\Delta^2(u_0^2+u_1^2+u_2^2)\right)\\
 &\quad+2 B J^{\mathsf T}G^{-1}
 \left(\sum_{\substack{v\\\mathrm{outside}}}z_v L_v
       -\Delta(u_0^2+u_1^2+u_2^2)J\right).
 \end{aligned}
$$
In particular the inner part $-3J/\Delta$ of $S$ receives the extra $-2\Delta(u_0^2+u_1^2+u_2^2)J$ from the three equal $J^{\mathsf T}G^{-1}J$ terms. The coefficient of $C$ has no such correction.

## Integration

Clearing the two additional area powers raises the pole from $31/2$ to $35/2$. Integrate the ordered hard positions as in [the shifted three-point integral](soft_prism.md#a-shifted-three-point-integral). Rotate the singled lead to zero. The four weights accompanying $A^{-1/2}U^{-35/2}/4$ have the following inner star poles $q'$ and total degrees in the effective lead, physical lead and rim lengths.

| Inner weight | $q'$ | Total degree |
|---|---:|---:|
| $H_0$ | $13/2$ | 46 |
| $\widehat H_0$ | $17/2$ | 46 |
| $-A W^2$ | $15/2$ | 45 |
| $-A W^2(u_0^2+u_1^2+u_2^2)$ | $19/2$ | 45 |

Indeed the star on an inner monomial $\prod_i u_i^{\beta_i-1}$ carries the power $\sum_{\mathrm{legs}\ i}\beta_i-1-q'$ of $A$. For the first two weights this equals $-1/2$ and for the last two it equals $1/2$. The corresponding initial homogeneities in the distances are $-7-2\sum_{\mathrm{leads}\ i}r_i$ and $-9-2\sum_{\mathrm{leads}\ i}r_i$ with physical lead powers $r_i$. As the largest positive side-length power in the four seeds is two, multiply their Laurent polynomials by $(x_0x_1x_2)^2$ in inverse distances $x_i$. Each Euler operator $x_i\partial_{x_i}$ on the unshifted function acts as $x_i\partial_{x_i}-2$ on this polynomial.

After undoing the shifts, each monomial $\prod_i d_i^{m_i}$ in the distances gives
$$
 \frac{2^{34}\pi^2}{(\Gamma(35/2)/\sqrt\pi)\,16!}
 \int_{\substack{0<d_i<1\\d_0+d_1+d_2=2}}
 \prod_{i=0}^2 d_i^{m_i+1}(1-d_i)^{16}\,dd_1\,dd_2 .
$$
The radial exponent at $d_i=0$ is $m_i+34$. The [replay](marked_prism.py) verifies $m_i>-35$ for each product before summing.

## Checks

At three positive time assignments per graph the marked density agrees with the original [site formula](soft_sites.py). The first assignment also checks all twelve split sites at fractions $1/4,1/2,3/4$ against the thirteen-edge kernel. The integrated polynomials pass 44 independent checks by ordered monomial moments. In particular, at two positions $x<y$ on a physical edge of length $l$ the moment is
$$
 \int_0^l dy\int_0^y dx\, x^i y^j
 =\frac{l^{i+j+2}}{(i+1)(i+j+2)} .
$$
Expanding the shifted lead powers in one example per row gives $353,341,302,302$ ordinary prism periods at $35/2$. Both rational coordinates agree in every row. The [log](marked_prism.log) gives the four monomial counts and the two coefficients after division by $4|\operatorname{Aut}\Gamma|$ in each class.

~~~sh
python3 -IB marked_prism.py | cmp - marked_prism.log
~~~
