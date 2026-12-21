# Prism integrals with an unmarked triangle

Use the [summed soft insertion](soft_sites.md) for $F(x)=x$, omitting $(384Vs^3/\pi)^2$. Exactly ten of the eighteen three-input prism classes have an unmarked triangle. Their integrated contribution with automorphism divisors is
$$
 \begin{aligned}
 &\frac{1936505409882908362307563358729329}
 {1004957750089215867457255642099200000000}\pi^2\\
 &\qquad-\frac{7090967487900498722190294007}
 {36319036206489892764801564672000000}\pi^4<0.
 \end{aligned}
$$
Adding the [first eleven four-input graphs](soft_k4.md) gives
$$
 \begin{aligned}
 &\frac{387297592632128176568966686977761}
 {200991550017843173491451128419840000000}\pi^2\\
 &\qquad-\frac{7090906904929251208846012663}
 {36319036206489892764801564672000000}\pi^4<0.
 \end{aligned}                                                     \tag{1}
$$
Both signs follow from $10^{10}\pi>31415926535$ by the alternating arctangent series for $\pi=16\arctan(1/5)-4\arctan(1/239)$, taking eight and three terms respectively. This accounts for 20 of the 34 three-input classes and 74 of the 200 graph and soft-slot choices. The 30 new choices lie on 22 four-input graphs, each with further choices outstanding. Eight prism and six bipartite classes remain.

## Contracting the triangle

For $(i,j,k)$ cyclic in $(0,1,2)$, direct lead $i$ from $i$ to $3+i$, inner edge $i$ from $3+j$ to $3+k$, and rim edge $3+i$ from $j$ to $k$. On the leads and rim put the three hard marks with momenta $(1,0),(0,1),(-1,-1)$ in the order listed below. On a repeated edge take them in increasing distance from the tail. Class numbers start at zero in [the three-input enumeration](soft_sites.py).

| Class | Edges | Automorphisms |
|---:|:---|---:|
| 11 | 0,0,4 | 1 |
| 14 | 0,0,3 | 2 |
| 17 | 0,4,4 | 1 |
| 20 | 0,4,5 | 2 |
| 22 | 0,3,4 | 1 |
| 23 | 0,1,3 | 1 |
| 24 | 0,1,5 | 2 |
| 25 | 0,3,3 | 2 |
| 26 | 3,3,4 | 1 |
| 27 | 3,4,5 | 6 |

Let the inner lengths be $Au_i$, with $A>0$, $u_i>0$ and $u_0+u_1+u_2=1$. Set $w_i=u_j u_k$, $W=u_0u_1u_2$. The lead of physical length $l_i$ has effective length $T_i=l_i+Aw_i$. Write $T_{3+i}$ for the rim lengths. If $p_i$ enters the triangle from lead $i$, then $p_0+p_1+p_2=0$ and the currents on the inner edges are
$$
 f_i=u_k p_j-u_j p_k,\qquad f_{i+2}-f_{i+1}=p_i,\qquad
 \sum_{\substack{i\\\mathrm{inner\ edges}}}u_i f_i=0
$$
with cyclic subscripts. Indeed the differences impose conservation and the last equation fixes the circulation. Also
$$
 \sum_{\substack{i\\\mathrm{inner\ edges}}}u_i f_i^2
 =\sum_{\substack{i\\\mathrm{leads}}}w_i p_i^2
$$
on either scalar component by expansion. Completing the square therefore gives a tetrahedron with these effective lengths and a separate inner entry $A$.

Take the three coordinate columns $e_i$ in rim order and put $c_i=e_j-e_k$, $c_{3+i}=e_i$. These are the tetrahedral cycle columns. Write $G$ for the tetrahedral metric with columns $c_e$ and lengths $T_e$, and $U=\det G$. If $y_e$ is the current at the head and $x_h$ the absolute distance from the tail to mark $h$ carrying $P_h$ on edge $g_h$, the voltage equations read
$$
 \sum_{\substack{e\\\mathrm{tetrahedral\ edges}}}
 c_e T_e y_e
 -
 \sum_{\substack{h\\\mathrm{hard\ marks}}}
 c_{g_h}x_h P_h=0
$$
componentwise. In a particular solution of conservation the starting currents on the rim are zero. Subtract the cycle projection to impose the displayed equation. The six ordinary holomorphic rows $\Psi$ in coordinate-major order are obtained by replacing $T_e,x_h$ by $dT_e,dx_h$ in that equation, keeping currents fixed. Also use $\Psi$ for their wedge and $\Psi_{\widehat h}$ for the wedge omitting row $h$, numbered from zero. Let $\Omega=dG\,G^{-1}\wedge dG$.

## The four inner weights

For each of the three [soft velocities](soft_sites.md#the-graph-with-three-inputs) $Q$, let
$$
 X_i=[Q,p_i],\quad J=X_1c_2-X_2c_1,\quad
 \Delta=[p_1,p_2],\quad \sigma=J^{\mathsf T}G^{-1}dG .
$$
At each of the six outside vertices $v$ let $z_v$ be the incoming area and $L_v$ the area derivative as in the insertion formula using the tetrahedral cycle columns. Use the lead then the incoming rim at an outside corner, and the outgoing edge then the incoming edge at a mark. Set
$$
 Z_o=\prod_{v\,\mathrm{outside}} z_v,\qquad
 S=\sum_{\substack{v\\\mathrm{outside\ vertices}}}\frac{L_v}{z_v}
       -\frac{3J}{\Delta}.
$$
All divisions by areas cancel in the products below. Let angle brackets take the coefficient of $dT_0\cdots dT_4\,dx_0\,dx_1\,dx_2$ at fixed $T_5$, divided by $T_5$. Define
$$
 B=\sum_{\substack{(i,j,k)\\\mathrm{cyclic}}}
   J_i\langle\Omega_{jk}\wedge\Psi\rangle .
$$
For row $h$ let $a$ be its remainder modulo three and $\mu=1+\lfloor h/3\rfloor$ the planar coordinate. Put
$$
 C=\sum_{\substack{(i,j,k)\\\mathrm{cyclic}}}
   \sum_{\substack{0\le h<6\\\mathrm{rows}}}
   (-1)^h Q^\mu
   \langle\Omega_{jk}\wedge(J_i\sigma_a-J_a\sigma_i)
                   \wedge\Psi_{\widehat h}\rangle .
$$
For $H_i=w_jw_k-w_i(w_j+w_k)-w_i^2$ the full density in these coordinates, before automorphism division, is
$$
 \frac{Z_o\Delta^2}{4 U^{5/2}}
 \sum_{\substack{Q\\\mathrm{velocities}}}
 \left(
 \frac{B}{\sqrt A}\sum_{\substack{i\\\mathrm{leads}}} H_i X_i^2
 -\sqrt A W^2\Delta\big(B J^{\mathsf T}G^{-1}S+C\big)
 \right).                                                        \tag{2}
$$
Use ordinary measure on $A,u_1,u_2$ and the three $x_h$, and positive projective volume on the six $T_e$. The bounds are $T_i>Aw_i$ on leads, $T_{3+i}>0$ on the rim and ordered marks on the physical lengths.

### Derivation of (2)

In the completed-square frame the inner cycle column on edge $i$ is one and its three outer entries are $r_i=u_k c_j-u_j c_k$. Differentiating the original metric before changing frame gives
$$
 G'=\operatorname{diag}(A,G),\qquad
 dG'=\begin{pmatrix}dA&A V^{\mathsf T}\\A V&dG\end{pmatrix},
 \qquad V=c_2du_1-c_1du_2 .
$$
Indeed $r_1-r_0=c_2$, $r_2-r_0=-c_1$ and $\sum_{\mathrm{inner\ edges}\ i}u_i r_i=0$. The two inner holomorphic rows are the components of $A(p_2du_1-p_1du_2)$. The outer rows are $\Psi$ since changes of all three $r_i$ coincide and the weighted mean of $f_i$ vanishes.

Write $*$ for the inner cycle. Every Pfaffian term needs the mixed entry
$$
 \Omega'_{*i}=\left(V^{\mathsf T}\wedge
                  (A G^{-1}dG-I\,dA)\right)_i .
$$
Thus a third $du$ would give zero. In coordinates with $Q=(1,0)$ the first inner holomorphic row must be replaced. The second is $A(X_2du_1-X_1du_2)$. Hence in the remaining curvature entry use only $\Omega_{jk}$, since the extra term is $A V_j\wedge V_k$. Moreover
$$
 V\wedge(X_2du_1-X_1du_2)=-J\,du_1\wedge du_2 .
$$

For the scalar potential at the effective centre write $\phi_o$. At inner corner $i$ the potential is $\phi_i=\phi_o-Aw_iX_i$ by the lead voltage. In the [mean matrix](soft_sites.md#the-graph-with-three-inputs) $R'=K'(G')^{-1}$ this gives
$$
 \begin{aligned}
 R'_{**}&=\phi_o-\tfrac12 AW\sum_{\substack{i\\\mathrm{leads}}}X_i/u_i,\\
 R'_{*H}&=\tfrac12 A^2 W J^{\mathsf T}G^{-1},&
 R'_{H*}&=\tfrac12 AW J ,
 \end{aligned}
$$
where $H$ denotes the outer block. Indeed in $K'_{*H}$ the edge opposite $i$ is absent from the mean contribution of $\phi_i$. Its missing weight is $-u_i r_i$ and $\sum_{\mathrm{leads}\ i} X_i r_i=J$. Order the flags at this corner by $p_i,f_{i+1}$. The area is $-u_i\Delta$ and the ratio of its area derivative to its area has entries $X_i/(u_i\Delta),-J/\Delta$. Consequently the inner vertex derivative divided by the product of all nine areas is
$$
 \frac{AW}{2\Delta}
 \left[\left(\sum_{\substack{i\\\mathrm{leads}}}X_i/u_i\right)^2
       -2\sum_{\substack{i\\\mathrm{leads}}}X_i^2/u_i^2\right]
 -\frac{A^2W}2 J^{\mathsf T}G^{-1}S .
$$
Multiplying the square bracket by $W^2$ gives $\sum_{\mathrm{leads}\ i}H_i X_i^2$ by $X_0+X_1+X_2=0$.

For the column term the mixed skew entry modulo $du$ is
$$
 (R'dG'-dG'(R')^{\mathsf T})_{*H}
 =\tfrac12 AW(A\sigma-J^{\mathsf T}dA).
$$
The mixed curvature after wedging with the second inner row gives the same one-form $A\sigma-J^{\mathsf T}dA$ times $A\,du_1\wedge du_2$. The coefficient of $dA$ in the wedge of two such one-forms in slots $i,a$ is $A(J_a\sigma_i-J_i\sigma_a)$. Expansion in the two replaced columns gives the omitted-row sign $(-1)^h$ with the opposite order in $C$. Finally the nine areas multiply to $-W\Delta^3 Z_o$, the metric factor is $(AU)^{-5/2}$, the Pfaffian supplies $1/4$ and the hard assignments supply two. This yields (2), with the common orientation fixed by direct comparison in each graph. In the direct time variables the triangle change has Jacobian $A^2$.

## A shifted three-point integral

Clear (2) to $U^{-31/2}/4$. The [replay](soft_prism.py) performs the exact polynomial divisions and integrates the three absolute mark positions by ordinary antiderivatives. At each mark substitute the next position on a repeated edge, or the physical length at the last position. There remain two types of monomials
$$
 U^{-31/2}
 \prod_{i=0}^2 T_i^{b_i} l_i^{r_i} T_{3+i}^{a_i}
 \begin{cases}
 A^{-1/2} H_0 &\text{first},\\
 -A^{1/2} W^2 &\text{second}.
 \end{cases}                                                     \tag{3}
$$
Rotate indices in the first type to bring the singled-out index to zero. The sums of the nine exponents are respectively $40,39$. No expansion of $T_i^{b_i}=(l_i+Aw_i)^{b_i}$ is needed.

Use the [three-point normalization](../../../../circuit-general/three-point-periods/#the-independent-three-point-integrations). The metric $G$ is the grounded Laplacian on three terminals and one integration vertex. The terminal distances opposite terminal $i$ are $d_i$. Thus the Gaussian in $31$ dimensions with exponent given by $G$ supplies $U^{-31/2}$. Fix one terminal distance for the common scale. A rim monomial gives the star with integer powers $a_i+1$ at $q=31/2$. For the inner variables the same Gaussian calculation for a star with powers $\beta_i$ at pole $q'$ gives
$$
 J_{q'}(\beta)=
 \int_{A>0,\ u_i>0}
 A^{\sum_{\mathrm{legs}\ i}\beta_i-1-q'}
 \prod_{i=0}^2 u_i^{\beta_i-1}
 \exp\left(-A\sum_{\substack{i\\\mathrm{legs}}} w_i d_i^2\right)
 dA\,du_1\,du_2 .
$$
This follows directly by completing the Gaussian square at the integrated vertex with lengths $Au_i$. The two lines of (3) therefore give the functions
$$
 \begin{aligned}
 &J_{13/2}(3,2,2)-J_{13/2}(2,3,2)-J_{13/2}(2,2,3)-J_{13/2}(1,3,3),\\
 &-J_{15/2}(3,3,3).
 \end{aligned}
$$
Multiply either by $\prod_i r_i!d_i^{-2r_i-2}$ from the three $l_i$ integrations. Apply $\prod_i(-\partial_{d_i^2})^{b_i}$ to this product **before** multiplying by the rim star. This inserts precisely the shifted powers $T_i^{b_i}$ in the Gaussian. Parameter differentiation is valid at positive distances by exponential domination with slightly reduced distances.

Write $x_i=1/d_i$ and normalize $d_0+d_1+d_2=2$. For a function homogeneous of degree $-h$ in the distances, with polynomial $P$ in their inverses on this slice, the next derivative is represented by
$$
 -4\partial_{d_i^2}\longmapsto
 x_i\left(h-\sum_{\substack{j\\\mathrm{sides}}}x_j\partial_{x_j}
                 +2x_i^2\partial_{x_i}\right) .
$$
Indeed extend each monomial $x^k$ by the factor $((d_0+d_1+d_2)/2)^{|k|-h}$ before differentiating. The initial $h$ is $7+2\sum_{\mathrm{sides}\ i}r_i$ or $9+2\sum_{\mathrm{sides}\ i}r_i$ and increases by two with each derivative.

Remove $\pi^{3/2}$ from each star. For each resulting monomial $\prod_i d_i^{m_i}$ the remaining factor is
$$
 \frac{2^{30}\pi^2}{(\Gamma(31/2)/\sqrt\pi)\,14!}
 \int_{0<d_i<1,\ d_0+d_1+d_2=2}
 \prod_{i=0}^2 d_i^{m_i+1}(1-d_i)^{14}\,dd_1\,dd_2 .
$$
At $d_i=0$ the other two deficits sum to $d_i$, so the radial power is $m_i+30$. The replay checks $m_i>-31$ and uses the [two-side moments](../../../../circuit-general/three-point-periods/#the-last-position-integral). This proves the two-channel formula for these shifted moments.

The [paired graphs](soft_pairs.md) supply additional placements on the remaining classes.

## Replay

For all ten graphs the vertex and column terms are checked separately at three rational points against [the original site sum](soft_sites.py). As independent checks on (3), expand the shifted powers in two examples, then write the remaining positive integer power of $A$ as the corresponding power of the sum of the three original lengths. These give 253 and 194 unshifted prism periods at $31/2$. Both rational channels agree in each check. The [receipt](soft_prism.log) gives the individual values after division by $4|\operatorname{Aut}\Gamma|$ and the two subtotals. The replay processes 8,261,182 monomials after cyclic alignment. It used 2,436,464,640 bytes peak resident memory on the test host. Run from this directory with Python, python-flint, SymPy and NetworkX.

~~~sh
python3 -IB soft_prism.py | cmp - soft_prism.log
~~~
