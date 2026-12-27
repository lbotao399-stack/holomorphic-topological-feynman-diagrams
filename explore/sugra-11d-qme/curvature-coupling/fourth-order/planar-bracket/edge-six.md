# The sign and size of the six-loop response

Use the [large-degree coefficients](planar-rank.md) $L_j$ in the reduced planar bracket. On the family $d=1,\det M=t/k$, where $k$ is curvature order and the area power is $2k+1$, the relative coefficient has limit
$$
 A(2t)=1-\frac{t^2}{10}
 +\left(\frac{383723}{1701000}-\frac{130727\pi^2}{5806080}\right)t^4
 -L_3t^6\pmod{t^8}.
$$
With $E_6(1)$ the [six-loop soft integral](edge-four.md#the-bulk-soft-integral), the following strict bounds separate the contribution of bare vertices from that of all lower-order insertions,
$$
 \boxed{\begin{aligned}
 4842746580521720&<10^{20} L_3<8236587984197284,\\
 81968749822331&<10^{20} E_6(1)<718314013011500,\\
 \frac9{100}&<\frac{16E_6(1)}{3L_3}<\frac{47}{100}.
 \end{aligned}}                                               \tag{1}
$$
Both contributions have the same sign. More than $53\%$ comes from lower-loop graphs with corrected vertices. The response is less than half the value obtained by exponentiating the two-loop term,
$$
 \frac{29}{100}<\frac{6L_3}{L_1^3}<\frac12,\qquad
 [t^6]\log A(2t)=-L_3+\frac{L_2}{10}-\frac1{3000}<0 .
$$

The [real packet calculation](packet-probe.md) gives a test where the bare six-loop contribution changes the sign of the logarithmic coefficient even after keeping all lower-loop insertions. A second packet with the same response through four loops isolates $L_3$ by division.

## Which terms enter

For the [endpoint moments](edge-four.md) write $S_m$ for the sum of $m$th powers of nonsoft areas and $S_{22}$ for the sum of pairwise products of squared areas. The third coefficient of the soft equation is
$$
 3L_3=L_2E_2(S_4)+L_1^2E_2(S_{22})
       -4L_1 E_4(S_2)+16 E_6(1).
$$
Each of the four terms is strictly positive. The contributions to $L_3$ have the following bounds in units of $10^{-20}$.

| Geometric loops | Insertions | Lower | Upper |
|---:|:---|---:|---:|
|2|one four-loop vertex|1610724083509701|1610724083509702|
|2|two two-loop vertices|886770455397906|886770455397907|
|4|one two-loop vertex|1908085375895013|1908085375895014|
|6|none|437166665719099|3831008069394663|

Take the [sharper 97-disk estimate](../../../../five-d-cs-costello/order-six/cartan/loop_split.md#sharper-leading-and-phase-intervals) on the matrix integral
$$
 -360819615053322<10^{20}T_6(1)<-42646983458738 .
$$
The [six-loop sum rule](edge-four.md) and the [lower matrix insertions](../../../../five-d-cs-costello/order-six/planar/triangle/low.md) give
$$
\begin{aligned}
 E_6(1)&=-2T_6(1)+\frac{21557400196587625241}{26285995638302400000000}
   -\frac{5044371196806307}{60703987728384000000}\pi^2,\\
 L_3&=-64 A_6
 =-64\left(\frac{T_6(1)}6-\frac{519295677167593}{1482902733312000000}
                  +\frac{17070776161931}{482061079019520000}\pi^2\right).
\end{aligned}
$$
For (1) retain the **same** $T_6(1)$ in both lines. After multiplying through by the positive denominator, each inequality is affine in $T_6(1)$ and $\pi^2$. It suffices to check the four corners of the rational enclosure in the [replay](edge_six.py). The [log](edge_six.log) also checks the signs and magnitudes of the individual insertions.

## The two real limits at rank one

Use the [normalized rank-one interaction](triality.md) $J/e$ and $m_e(x)=2\sinh(ex/2)/e$. For fixed real nonzero $e$ the limit of $[\epsilon_1^6]\,(J/e)/(x^6m_e(x))$ as $x\to+\infty$ is $L_3/4096$. This limit is independent of $e$. Taking $e\to0$ first after polynomial cancellation gives $1/(64\cdot7!)$. Their ratio therefore satisfies
$$
 \frac{38}{10000}<-5040 A_6<\frac{65}{10000}.
$$
The six-loop large-area term is nonzero with both orders of limits. These bounds do not imply a second calibration of the eleven-dimensional couplings or determine the finite-degree coefficient $[V^3]c_9$.

~~~sh
(cd ../../../../five-d-cs-costello/order-six/cartan && python3 -B loop_split.py | cmp - loop_split.json)
python3 -IB edge_six.py | cmp - edge_six.log
~~~
