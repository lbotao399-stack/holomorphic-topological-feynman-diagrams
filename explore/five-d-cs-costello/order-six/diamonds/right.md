# Three placements on the right diamond

The [left-side formula](left.md) reduces the geometric density to two four-row determinants on the right side. Here we compute both determinants, integrate all seven shape variables and evaluate every remaining scalar via [two completed tetrahedra](scalar.md). [right.py](right.py) gives the exact [polynomials and original assignments](right.json).

## Source frame and interpolation

A bracket means the determinant of the two displayed momentum columns. First use the frame
$$
 p_0=(1,0),\qquad p_1=(-1,1),\qquad p_2=(c,d),\qquad p_3=(-c,-1-d).
$$
For arbitrary balanced sources with $\delta=[p_0,p_1]\ne0$, put
$c=[p_3,p_2]/\delta$, $d=[p_0,p_2]/\delta$ and multiply the frame answer by $\delta^6$.

The [nested cut bound](../color-spans/flags.md) gives orders $(2,2)$ on the two pair-collinearity loci and $(2,2,3,3)$ on the four zero-source loci. The verifier checks the hypotheses separately on 419, 420 and 421. Thus the answer is $c^2$ times a quadratic in $c,d$, vanishing after division by $c^2$ at $(0,0)$ and $(0,-1)$. In the receipt the four successive rows of each polynomial multiply
$$
 c^4,\quad c^3,\quad c^3d,\quad c^2d(d+1).
$$
These four coordinates are determined by the four frames with $c=\pm1$ and $d=0,1$. Every coefficient row gives the multipliers of $\pi^3,\pi^5,\pi^7$ in order. Homogenization gives a polynomial, so it also covers $\delta=0$.

## Five paths and through-flow

In either diamond write $t=(m,a,b,h,k)$ for the central length and four outer lengths, with the outer list in lexicographic order of the two central and two terminal vertices. For the right side the paths are $45,46,47,56,57$. For the left they are $81,82,83,12,13$, with orientations reversed where necessary. Denote by $C_i$ the two internal entries of the cycle row on path $i$ and by $g_i$ its last entry in the list
$$
  (1,0,0),\quad(-1,-1,0),\quad(0,1,0),\quad
  (1,1,1),\quad(0,-1,-1).
$$
The crossing variable $Y$ is the actual current on $2\to7$. On the left the second internal variable is the current on $8\to3$. The two entering currents on the central paths are the first internal variables. Put
$$
 C=\sum_i t_i C_i^{\mathsf T}C_i,\quad
 B=\det C=m(a+b+h+k)+(a+h)(b+k),\quad
 M_{ij}=C_i\operatorname{adj}(C)C_j^{\mathsf T}.
$$
The unit crossing currents multiplied by $B$ are
$$
 H_i=B g_i-\sum_j M_{ij} t_j g_j.
$$
Explicitly they are
$$
 (ak-bh,\ m(h+k)+h(b+k),\ -m(h+k)-k(a+h),\
 m(a+b)+a(b+k),\ -m(a+b)-b(a+h)).
$$
The two-forest numerator is $hH_3-kH_4$. Paths and entries are numbered from zero.

The right marked paths $i,j$ are $(0,4),(3,4),(2,3)$ on 419, 420, 421. Use their downstream length fractions $r,s$. For each of the two sources add the momentum multiplied by its tail fraction to that path's voltage offset. Also add a particular flow from the downstream endpoint to terminal 6. This adds the full momentum to path 3 when the endpoint is 5, and adds it to 3 and subtracts it from 4 when the endpoint is 7. Denote these combined vector offsets by $k_i^0$. The effective source voltage numerator and mean path currents multiplied by the determinant are
$$
 (V,W)=\sum_i t_i H_i k_i^0,\qquad
 D_i=H_iY+B k_i^0-\sum_j M_{ij}t_j k_j^0.
$$
These equations follow by solving the two internal cycle voltage equations. In particular the right voltage numerator convention is $V=-BX$ with $X$ as in [the left calculation](left.md).

## The two exterior coefficients

For a path $i$ and a two-component vector $u$ let $J(i,u)$ be the four-column vector with successive blocks $u_1 C_i^{\mathsf T},u_2 C_i^{\mathsf T}$. Choose two indices $l<n$ in $1,2,3,4$ and let $v<w$ be the other two. Form
$$
 E_{ln}=\operatorname{sgn}(l,n,v,w)\det(C_l,C_n)
 \det\big(J(v,D_v),J(w,D_w),J(i,p_2),J(j,p_3)\big).
$$
Here the first determinant uses the two rows, and the second uses four columns. In the chart of five lengths followed by the two tail fractions, the two numerators of the left formula satisfy
$$
 Q=\frac{\sum_{l<n} E_{ln}H_lH_n}{mB^2},\qquad
 L=\frac{\sum_{l<n} E_{ln}M_{ln}}{mB^2}.
$$
Indeed omit the first path length in the radial coefficient, dividing by $m$. Each of the two time columns in the holomorphic determinant carries $1/B$. Each tail column contributes its path length, cancelling the absolute subdivision Jacobian when restoring the original density. The two-form entries supply $H_lH_n/B^2$ or $M_{ln}/B$. Moving the two tail coordinates past the later paths contributes $(-1)^{8-i-j}$, exactly the sign $\sigma$ in the original formula. No extra sign remains in this chart.

The divisions are exact in the polynomial ring. The verifier checks that $Q$ is independent of $Y$ and $L$ is a polynomial of degree at most two in $Y$ independent of lengths and tails.

## Removing the bubble and links

Keep the original segment numbering from [the square formula](direct.md). Put
$$
 b_0=t_2+t_3+t_4,\quad H=t_1+b_0,\quad u=t_1/H,
 \qquad R_0=t_1 b_0/H,\quad M=t_0+t_7+R_0.
$$
Use $x=R_0/M$, $s_0=t_7/M$, $m_0=(t_3+t_4)/b_0$ and $n_0=t_4/b_0$. The left central voltage offset equals $M(z,w)$ with
$$
 z=x(m_0-n_0),\qquad w=s_0+x n_0.
$$
Apply the five-path formulas to $(M,t_9,t_{11},t_5,t_6)$ and denote its internal determinant and normalized crossing numerators by $A,H_i^A$. Thus the original left determinant of the preceding proof is $HA$. The left longitudinal particular flow adds $p_0+p_1$ on the last path, giving effective numerators
$$
 N=M H_0^A z,\qquad W_A=M H_0^A w+t_6 H_4^A.
$$
In particular $HN=t_1 t_3(t_6t_9-t_5t_{11})$. Write $F_A,F_B$ for the left and right two-forest numerators and $e=t_8,f=t_{10}$ for the links. Their currents are $Y,(0,1)-Y$. Completing the internal squares and summing the crossing voltages gives
$$
 G=AB(e+f)+F_A B+F_B A,\qquad U=HG,
 \qquad GY=\big(-NB-VA,\ -W_A B-WA+fAB\big).
$$
Here $WA$ in the second component means the product of the right numerator $W$ and left determinant $A$.

Substitution in the left formula yields the signed original density
$$
 D=\frac{3}{8}\,\frac{P}{H^{7/2}G^{13/2}},
 \qquad
 P=NV\frac{(VA-4NB)QG+V G^2 L(Y)}{B}.
$$
The program computes $G^2 L(Y)$ by homogenizing the quadratic with $GY$ as argument and checks exact division by $B$. Each resulting time monomial has total degree 17. The [grounded checks](right.json) compare the formula times $\sqrt U$ with [the original signed density](../k4/original.py) at six frames on every graph, including two outside the interpolation set.

## Elementary moments and completion

In positive Jacobians the central bubble transformation contributes
$$
 b_0^2\,dt_1\,db_0\,H^{-7/2}
 =R_0^{-1/2} u^{-1/2}(1-u)^{3/2}\,dR_0\,du .
$$
The share integral is $3\pi/8$. The two leads give the additional factor $M^2$ in the change to $M,x,s_0$, leaving $M^{3/2} x^{-1/2}$. The right subdivisions give the factor $t_i t_j$ in right path notation. The ranges are $x,s_0>0$, $x+s_0<1$, $0<n_0<m_0<1$, and $0<r,s<1$. For $z^a w^b r^c s^d$ the remaining moment, including $x^{-1/2}$, is therefore
$$
 \frac{1}{(c+1)(d+1)}
 \sum_{j=0}^b \binom bj
 \frac{\Gamma(a+j+1/2)\Gamma(b-j+1)}{\Gamma(a+b+5/2)}
 \frac{\Gamma(a+1)\Gamma(j+1)}{\Gamma(a+j+3)} .
$$
The first quotient integrates $x,s_0$ and the second integrates $m_0,n_0$. To the twelve time exponents add one for each Schwinger index, then add $3/2$ on the left central path and one on each marked right path. All sums equal $5\cdot13/2$. For every resulting tuple, including those with zero collected coefficient, apply [the two-link formula](scalar.md) at $q=13/2$. The strict tetrahedral checks prove absolute convergence term by term. Combining the share and density factors gives $9\pi/64$ times the scalar sum.

| Target | Four-frame monomial counts | Distinct time powers per frame |
|---|---|---:|
| 419 | 121430, 121430, 130280, 130280 | 21004 |
| 420 | 183012, 183012, 199666, 199666 | 36294 |
| 421 | 173787, 173787, 189902, 189902 | 31364 |

Finally the split graphs 423–425 have geometric coefficients equal to one third of the difference between the base coefficient with the first two slots exchanged and the original base coefficient. This follows from [the parallel-pair calculation](../bubbles/README.md). For 420 and 421 only the $c^3$ term survives integration, so the full geometric coefficient is a constant times $[p_0,p_1]^3[p_3,p_2]^3$. All original rank weights include their original automorphism divisors.
