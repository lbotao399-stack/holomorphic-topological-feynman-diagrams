# A sharp six-loop bound and a subtraction using six real frames

Use the [four balanced waves and normalization](four-wave-probe.md) with gaps $X,Y,Z>0$,
$$
 L=X+2Y+Z,\qquad p=Y(X+Y+Z),\qquad q=(X+Y)(Y+Z),\qquad q-p=XZ .
$$
At fixed $\sigma_2=24sd>0$, $a=\sqrt{\sigma_2}/2$ and area scale $R$, take
$v=sVR^2/(6d^2)=-\sigma_3^2 R^2/(16\sigma_2^2)$.
Multiply **each** term of the [scalar equation](all-orders.md#the-scalar-equation) by $4a^2e^{-aRL}/(XZ)$.
Write $H$ for the limiting binary Jacobiator and $H^{(2j)}$ for the limit of the term with $2j$ geometric loops, including its explicit loop factor. Limits are coefficientwise as $R\to+\infty$ at fixed gaps. Then
$$
 [v^3]\left(H+H^{(2)}+H^{(4)}+H^{(6)}\right)=0 .
$$
The six-loop term here has **no corrected vertices**. In the [real five-dimensional family](triality.md) with $v=-t^2/16$, every sign below for a cubic coefficient in $v$ is reversed for the sixth coefficient in $t$.

## The range of the bare six-loop term

With the [six-loop soft integral](edge-six.md) $E_6(1)$ and the [triangle integral](../../../../five-d-cs-costello/order-six/planar/triangle/) $T_6(1)$, the exact range over open shapes is
$$
 \boxed{\displaystyle
 0<10\big(E_6(1)-E_{\rm crit}\big)
 <\frac{[v^3]H^{(6)}}{L^4}<-64T_6(1).}                         \tag{1}
$$
Both shape bounds are sharp. The lower endpoint uses
$$
 E_{\rm crit}=
 \frac{352750283611903319}{182111963185152000000}\pi^2
 -\frac{335004348752077009091}{17523997092201600000000},
 \qquad
 50043127437638<10^{20} E_{\rm crit}<50043127437639.
$$
The [independent enclosure](edge_six.log) gives $10^{20} E_6(1)>81968749822331$.
The endpoint combination independent of the unknown period is
$$
 \frac5{16}\sup\frac{[v^3]H^{(6)}}{L^4}
 -\inf\frac{[v^3]H^{(6)}}{L^4}
 =\frac{67625624485721}{3347646382080000}\pi^2
  -\frac{159981782411539}{802436544000000}>0 .
$$
These statements concern a sum over geometric six-loop graphs in the reduced Ward equation. The individual disk periods and the exact value of $T_6(1)$ need not be known.

## Separating the geometric terms

Use the [profile coefficients](edge-six.md)
$$
 L_1=\frac1{10},\qquad L_2=\frac{383723}{1701000}-\frac{130727}{5806080}\pi^2,
 \qquad 4842746580521720<10^{20}L_3<8236587984197284 .
$$
In the ordered basis $(L^4,L^2(p+q),p^2+q^2,pq)$, the coefficient columns at degree three in $v$ are
$$
\begin{aligned}
 H &: -L_3(6,-9,2,2)^{\mathsf T}+L_1L_2(0,1,-2,-2)^{\mathsf T},\\
 H^{(2)} &: 4
 \begin{pmatrix}
 6287/900900&1681/1247400\\
 -6011/240240&-231817/64864800\\
 3023/270270&253213/32432400\\
 65011/5405400&377/46200
 \end{pmatrix}\binom{L_2}{L_1^2},\\
 H^{(4)} &: -16L_1
 \begin{pmatrix}
 -494769851900713/6178761388800000&2325967248413/286941118464000\\
 -5652779324917/58845346560000&1118758576829/114776447385600\\
 59525820166511/55167512400000&-15687312198781/143470559232000\\
 1506874230332147/1029793564800000&-42546392867497/286941118464000
 \end{pmatrix}\binom{1}{\pi^2}.
\end{aligned}                                                   \tag{2}
$$
The [six-loop column](ray_six.log) is minus their sum. The first line follows from multiplying the two binary profiles. In the [signed planar equation](planar-rank.md#recovering-the-signed-disk-equation), each geometric loop pair gives $4v$ after absorbing $1/\pi$ into its measure. At a local area $A_i$, the first two insertions are $-L_1v A_i^2$ and $L_2v^2 A_i^4$. Thus the second line uses the two moments
$$
 S_4=\sum_{\mathrm{vertices}\ i} A_i^4,\qquad
 S_{22}=\tfrac12(S_2^2-S_4),\qquad S_2=\sum_{\mathrm{vertices}\ i} A_i^2.
$$
The third line uses $S_2$ on four-loop disks.

For the two-loop calculation take all eight [saturated assignments](ray-theta.md) of shape $(1,3,3)$. Integrate each moment with its sign, determinant and ordered-tail measure. Before division by $XZ$, these are homogeneous sextics in the gaps. At $Z=1$ the [exact calculation](ray_six.py) verifies (2) times $X$ on all 28 positive integer pairs with $X+Y\le8$. A difference would vanish on seven points at $X=1$, hence contain $X-1$, then on six points at $X=2$ after division, and so on through $X=7$. This proves the identities before division.

For four loops, cyclically relabel the first three waves by the even permutation $(1,2,0,3)$. In this order write $x=[01],y=[12],z=[20]$ before area scaling. Now
$$
 L=x+y-z,\qquad p=x(y-z),\qquad q=y(x-z).
$$
The unique maximizing polygon is $0123$ since its area is $L$ and the other absolute areas are $X+Z,|X-Z|$. All pair determinants are nonzero. The [saturation proof](planar-rank.md#four-hard-inputs) therefore selects exactly the planar contribution of this word. Continue that **single-word polynomial** to the probes below. No large-area assertion is needed outside the chamber.

The [matching symmetry](../../../../five-d-cs-costello/order-six/tensor/#2-why-23-is-the-sharp-dimension-before-integration) applies to the square insertion separately. Reversing all rotations preserves its sign and the insertion. The Klein four group flips pairs of signs of the three polygon areas. In degree six each exponent must then be even. A cyclic shift of the word is odd on its four slots and exchanges the other two squares $L^2-4p,L^2-4q$. The cubic in the three squares is antisymmetric in those two. Dividing by $q-p$ leaves precisely the four-dimensional symmetric quadratic space of (2).

The [direct replay](ray_four.py) uses the [original quadratic worker](../../../../five-d-cs-costello/order-six/quadratic/) and selects the rank-four colors before multiplying by any vertex coefficient. On each probe the surviving graphs among the fifty are $0,3,12,16,23,35$. For the determinant triples
$$
 (1,-1,-1),\quad(0,-1,-1),\quad(1,2,1),\quad(1,2,-1)
$$
the evaluation matrix including $q-p$ is
$$
 \begin{pmatrix}
 -2&4&-8&0\\0&0&-1&0\\-16&-4&-1&0\\256&112&25&12
 \end{pmatrix},\qquad \det=864.
$$
Inverting on the [integrated square moments](ray_four.log) gives (2). The first two inputs reproduce both existing archives graph by graph. On each input the square moment plus twice the distinct-pair moment equals $L^2$ times the unmarked moment from [four loops](ray-theta.md#four-loops), since the oriented areas sum to $L$. This check holds separately in the rational and $\pi^2$ coefficients. The first rows of the two moment matrices are also the negatives of the corresponding [triangle moments](../../../../five-d-cs-costello/order-six/planar/triangle/low.md).

## Angular signs and the soft threshold

Use $r=L^2/(X+Z)^2>1$ and $\rho=(X-Z)^2/(X+Z)^2\in[0,1)$. Every such pair occurs. Divide (2) and the six-loop column by $(X+Z)^4$ and substitute $L^2=r,\ p=(r-1)/4,\ q=(r-\rho)/4$ in the basis. For each term write the result as
$$
 A r^2+B r(1+\rho)+C(1+\rho^2)+D\rho .
$$
Here are [strict bounds](ray_six.log) on the four coefficients times $10^9$.

| Geometric loops | $10^9 A$ | $10^9 B$ | $10^9 C$ | $10^9 D$ |
|---:|---:|---:|---:|---:|
| 0 | $(-112345,-48710)$ | $(-112345,-48710)$ | $(-52387,-48144)$ | $(-52387,-48144)$ |
| 2 | $(-3689,-3688)$ | $(31596,31597)$ | $(28934,28935)$ | $(30525,30526)$ |
| 4 | $(49205,49206)$ | $(10080,10081)$ | $(15779,15780)$ | $(14445,14446)$ |
| 6 | $(3192,66828)$ | $(7033,70668)$ | $(3430,7673)$ | $(3173,7416)$ |

At six loops divide this quadratic by $r^2$. It is strictly decreasing in $r$ and strictly increasing in $\rho$. The infimum at $r\to\infty$ equals
$$
 A=\frac{15}{8}\left(
 L_3-\frac{320399866104671}{37661021798400000}\pi^2
     +\frac{540117714436141}{6436209780000000}\right)
 =10(E_6(1)-E_{\rm crit}),
$$
using the [soft equation](edge-six.md#which-terms-enter) $L_3=K+16E_6(1)/3$, where $K$ collects lower insertions. The supremum as $r,\rho\to1$ equals $A+2B+2C+D$, the first coordinate of the six-loop column in (2). The [triangle relation](edge-six.md#which-terms-enter) gives $-64T_6(1)$. These are limits of the angular polynomial after the large-area limit, with no interchange at a degenerate shape.

Even treating $L_3$ as undetermined, strict positivity throughout the open chamber is equivalent to $E_6(1)\ge E_{\rm crit}$ in this reconstruction. Indeed $B,C,D$ remain strictly positive at equality and increase with $L_3$. Below the threshold $A<0$ forces a negative value for sufficiently large $r$. At $(1,1,1)$ one obtains
$$
 1322315569<10^{12}[v^3]H^{(6)}<21753240820.
$$
If one sets $L_3=K$ in the reconstruction, the same residual times $10^{12}$ lies in $(-1309427759,-1309427758)$. This last test omits the soft integral in the cubic. The four-wave geometric term itself is isolated below.

At two loops $A<0$, $B,C,D>0$ and $A+B+C>0$. Thus there is exactly one zero $r_2(\rho)>1$, simple and strictly increasing since the derivative in $\rho$ is positive and that in $r$ is negative at the zero. Its endpoints satisfy
$$
 94018<10^4r_2(0)<94019,\qquad 184349<10^4r_2(1)<184350 .
$$
The second uses the continuous extension. For algebraic $\rho$ the root is transcendental. Otherwise the rational and $\pi^2$ parts of the polynomial would both vanish. Their [resultant in $r$](ray_six.log) is a quartic in $\rho$ with all five coefficients positive.

## Extracting the geometric term at finite area

For the [original four frames](four-wave-probe.md) with signs $(+,+,-,-)$ the signed basis vector is $(0,60,48,12)$. Hence the signed bare contribution is
$$
 -420L_3-\frac{8981891416207}{853991424000}\pi^2
 +\frac{6682296631102189}{64362097800000}<0 .
$$
The signed two- plus four-loop term is positive. Adding the bare contribution reverses that sign.

For exact subtraction of the lower geometric terms add two frames, giving the ordered list
$$
 (1,3,1),\ (2,1,3),\ (1,2,2),\ (1,2,3),\ (1,1,1),\ (1,2,1).
$$
Use a matrix with one row per frame and five columns. At large finite $R$ use the normalized terms before taking limits in
$$
 [v]H,\quad [v^2]H,\quad [v^2]H^{(2)},\quad
 [v^3]H^{(2)},\quad [v^3]H^{(4)} .
$$
The first three limiting columns are an [invertible change of basis](four-wave-probe.md#exact-cancellation-at-large-finite-area) from $1,L^2,p+q$. For row $j=1,\ldots,6$, take $(-1)^{j-1}$ times the determinant deleting row $j$, then divide all six entries by minus the sixth one. This gives weights $w_j$ with $w_6=-1$. The [exact bounds](ray_six.log) give nonzero limiting denominator, signs $(-,-,+,+,+,-)$ and
$$
 4576354396
 <10^{12}\sum_{\substack{j=1,\ldots,6\\\mathrm{frames}}}
 w_j[v^3]H^{(6)}_j
 <88465340543
$$
in the limit. Coefficientwise convergence therefore keeps the denominator nonzero and the signal strictly positive for all sufficiently large finite $R$. The weights at that $R$ cancel both lower degrees and the two- and four-loop contributions to degree three **exactly**. The negative weighted binary coefficient then measures the geometric six-loop term alone. All five columns require only data through four geometric loops.

The use of $\pi^2$ in the limiting weights is essential on algebraic frames. The rational and $\pi^2$ parts of the two lower geometric columns of (2) have [nonzero determinant](ray_six.log) as four rational vectors. Algebraic weights killing both geometric columns would have to kill each part separately, so would annihilate the entire four-dimensional basis, including the bare six-loop signal.

## Replay

The first command reintegrates all 24 graph and probe pairs with the original period dependencies and a C++17 compiler. The second uses those records, integrates the theta moments and checks the bounds with rational interval arithmetic. It uses alternating Machin bounds on $\pi$, the two endpoints for $L_3$ and Horner evaluation in $\pi^2$ for the minors.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -IB ray_four.py | cmp - ray_four.log
python3 -IB ray_six.py | cmp - ray_six.log
~~~
