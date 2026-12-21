# Wilson pairs with both ghosts on one edge

Four more graphs of the [two-probe interval](interval_four.md#two-probes-at-four-loops) shift the coefficient of $s^6V^2$ by
$$
 \frac{829242111535903136928280269021716425966559}
 {101823239928900195319051288899798750000}
 -\frac{83381158310859571115153270027571283}
 {101049282069960354779942092800000}\,\pi^2.
$$
The [individual entries](interval_pairs.log) are in $\eta^4$ units. The graph numbers use the [thirteen-edge extension](interval_four.md#two-probes-at-four-loops). Edge $e$ carries the Wilson root and edge $f$ both ghosts. The multiplicity counts distinct label assignments and every automorphism fixing the ghost labels is trivial.

| Graph | Core | $(e,f)$ | Orientation | Multiplicity |
|---:|:---|:---:|---:|---:|
| 32 | prism | $(1,3)$ | $-1$ | 2 |
| 35 | prism | $(1,4)$ | $-1$ | 1 |
| 42 | $K_{3,3}$ | $(0,5)$ | $+1$ | 1 |

## Reduction to six columns

Cyclically relabel the three momenta by a determinant-one map, placing $P=(1,0)$ on $e$ at remaining fraction $b$, and $R=(0,1),-P-R$ on $f$ at $c,d$ with $0<d<c<1$. Use the [paired currents](soft_pairs.md#polarizing-the-bare-polynomial) at $\tau=0$. For $\delta=c-d$ the current on edge $i$ begins at
$$
 U y_i=(A_i+d B_i)P-\delta B_i R.
$$
The six unmarked areas multiplied by $U$ are $\delta Y_v$. The other three areas multiplied by $U$ are
$$
 -\delta B_e,\qquad -A_f-dB_f,\qquad A_f+c B_f-U .
$$

With pivot $e$, the two vertical columns on $f$ occupy both planar components of its cycle vector. Thus $f$ belongs to the increasing triple $I=(x,y,z)$ of real columns. Let $J$ be the five remaining horizontal columns in increasing order. In the [six-column determinant](soft_double.md#six-column-determinant) take the list $(e,J)$ and the vertical vector $P$ in its first slot. In each of the five matchings replace the bracket of this slot with $j$ by $-B_j$ and each horizontal bracket by $Y_{kl}$. This removes $\delta^3 U^2$ from a product with horizontal entries $Uy_i$. Write $F_I$ for the resulting linear combination multiplied by $\operatorname{sgn}(e,I,J)\det C_{e,I}$.

Since the real-cycle rows are complementary to $c_e$, their three-column minors give $\det C_{e,I}$ up to a common sign. In the real mean and covariance factors use $W_{ie}$ and $W_{ij}$ respectively. The vertical columns supply $U^3$ in the cleared determinant. Together with the horizontal $U^2$ this gives
$$
 \begin{aligned}
 \widetilde D&=\delta^3
 \sum_{\substack{I\ \mathrm{real\ columns}}}F_I
 \frac{W_{xe}W_{ye}W_{ze}}{T_e U^2},\\
 \widetilde P&=\delta^3
 \sum_{\substack{I\ \mathrm{real\ columns}}}F_I
 \frac{W_{xe}W_{yz}+W_{ye}W_{xz}+W_{ze}W_{xy}}{T_e U}.
 \end{aligned}
$$
The [replay](interval_pairs.py) checks each term including all nine areas against the original twelve-edge density at two nonzero points per representative, fixing the table orientation.

## Three tail integrals and the root moment

Put $U_0=U-B_f$. The only two-ghost moment needed is
$$
 \int_0^1dc\int_0^c dd\,(c-d)^{10}(-A_f-dB_f)(A_f+cB_f-U)
 =\frac{A_f(U_0-A_f)}{132}
  +\frac{U_0B_f}{1716}+\frac{B_f^2}{24024}.
$$
The exponent counts six unmarked areas, the root and three brackets. The remaining factors are $-B_e\prod_vY_v$ and the cleared determinant divided by $\delta^3$. The latter is cubic in $T_f$, the former of pure degree seven in $T_f$, and $A_f,U_0$ are independent of $T_f$, all checked by polynomial division. Hence the possible powers $s$ of $T_f$ are $10,11,12$. Integrate $b^l$ by $1/(l+1)$.

For $B=T_e\partial_{T_e}U/U$ the internal determinant is $S=BU/T_e$. Before the sign and multiplicity the two-probe density in the core lengths is
$$
 \frac{T_e T_f^2\prod_{i=1}^9 (U A_i^{\mathrm{vertex}})}
      {(4\pi)^2 U^{31/2}}
 \left(\frac{T_e^2\widetilde D}{B^2}-\frac{T_e\widetilde P}{2B}\right).
$$
Here $A_i^{\mathrm{vertex}}$ are the nine areas and $T_e T_f^2$ is the splitting Jacobian. If $k$ is the full power of $T_e$, the [root beta law](interval_k4.md#conditioning-one-edge) replaces $1/B^2$ by $29\cdot27/(4k(k-1))$ and $-1/(2B)$ by $-29/(4k)$. Thus $\alpha_e=k+1$, $\alpha_f=s+3$ and the other seven powers sum to $51-s-k$. With those seven lengths and $T_f$ fixed the replay checks this weighted expansion against direct polynomial moments in $b,c,d$ with symbolic $T_e$.

The [scalar integration](soft_pairs.md#scalar-integration-and-controls) gives the $\pi^2,\pi^4$ channels. Division by $(4\pi)^2$ and multiplication by $1536^2$ give the displayed shift.

~~~sh
python3 -IB interval_pairs.py | cmp - interval_pairs.log
~~~
