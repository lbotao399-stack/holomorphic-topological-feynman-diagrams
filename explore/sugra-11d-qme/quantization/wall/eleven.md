# The eleven-field-strength equation at sixth order

Use the [joint solution at eight](full-eight.md) and the [bulk solution at nine and ten](ten.md#reduction-to-the-eighth-wall-equation). Write $R_{n,h}$ for the bulk defect at determinant order $n$ and vector count $h$, and $H_n$ for the wall defect. At $n=11$ let $w$ be the field-strength count and $m$ the power of the [auxiliary coupling](branch.md). The defect has $h+2w=27$ and $h+w=m+4$. The last three positions through power twelve are
$$
\begin{array}{c|rrr}
 h & 1&3&5\\
 w &13&12&11\\
 m &10&11&12\\
 \text{ordinary vector degree} &6&8&10\\
 \text{ordinary principal weight}&35&40&45
\end{array}
$$
In the last column the four-loop contribution of [the physical equation](../sixth.md) uses seven form cubics and fifteen vector cubics. There are $22$ vertices and $25$ edges. Indeed each internal edge removes one potential, so $3\cdot7+15-25=11$. The $\binom{22}7=170544$ assignments are before graph symmetries and numerator tests.

## Reduction through six vectors

The interior identity gives $d_0R_{11,h}=0$ in all three columns, where $d_0$ is vector transport in the bulk. The only unsolved lower defect that could occur is $R_{10,x}$ with $x\ge9$. The one-loop insertion vanishes by reflection. The tree with the form cubic or the curvature vertex needs $x=h+2$ or $x=h-2$, respectively, in the equation at $h+1$ vectors. These components already vanish. The [extension theorem](extension.md) gives primitives for $h=1,3$ since $6<8$, $12\le8+6$ and $12-8$ is even. By the [translation comparison](branch.md#translation-comparison-at-fixed-count) add the two cancelling bulk terms. Only their own $d_0$ differentials enter the bulk defect at this order.

Write $d=d_X+d_g$ for wall transport and gauge splitting, $T,T_2$ for the order-one and order-two wall derivatives, and $\Phi$ for the initial substitution. Let $\Phi_D$ use only the metric current $D=\tfrac12 B(\partial A\wedge\partial A)$ of the skew gauge field $A$ with the prescribed wall pairing $B$. In the actual exceptional identity use this same formula on the entire gauge field. The [local consistency identity](heat.md#the-two-identities) gives
$$
\begin{aligned}
 dH_9 &= 0,\\
 dH_{10}+TH_9 &= 0 &&\text{through seven vectors},\\
 dH_{11}+TH_{10}+T_2H_9+\Phi_D(R_{11,5}) &= 0 &&\text{through six vectors}.
\end{aligned}                                                    \tag{1}
$$
For the last line a tree on $R_{10,x}$ would require a wall input of order one, which is absent. At one loop with $b$ bulk vertices at most $b$ edges can join two of them. Wall vertices contain no bulk potential. Thus at least $x+2(b-1)-b\ge8$ bulk vectors survive. Every gravitational replacement in $\Phi(R_{11,5})$ adds two vectors. This proves the cutoff in (1). A [tree in $T$](inserted.md#three-operations) lowers vector count by at most one, and its loop cannot lower the count. Thus through six output vectors one needs the pure tenth input through seven and the two-spinor tenth input through six.

The [grading check](eleven.py) tests all three rows and the ranges of the one-loop insertion. Run `python3 -IB eleven.py | cmp - eleven.log`.

## A closed pair in all grades at nine

Use the [reflection-odd vanishing](paths/pure-nine/) in degree twenty-two. Extend its primitive by projecting each gauge argument onto $\mathfrak{so}_{16}$. Subtract the **full** order-zero boundary of that extension. On the even component use the [pure current reduction](ten.md#reduction-to-the-eighth-wall-equation) and the same projection of its primitive. The bulk change at nine is made before solving the tenth bulk equation. For any change by a wall primitive $U$ at nine, the simultaneous changes of the three defects in (1) are
$$
             -dU,\qquad -TU,\qquad -T_2U .
$$
Indeed changing the wall input by $-U$ has no quadratic term below order eighteen. Equivalently the changes preserve (1) by the first two coefficients of the square of the wall derivative. The lower actual defects vanish through order two. Only invariance under the constant skew algebra is needed for these auxiliary changes, by the [relative tests](heat.md#relative-tests-in-the-wall-operation). They have no effect on the interior defect.

The pure restriction is now the evaluation of a closed formal polynomial $P$ containing a fourth trace in each monomial. Lift the quadratic spinor coefficient to $Z$ using the [even Clifford model](paths/clifford.md). Let $d_S$ use the abelian spinor ideal and $\beta$ substitute the spinor bracket for one skew input. The error $d_S Z+\beta P$ is closed and evaluates to zero in **every** grade, since the actual odd component has been removed, including its bracket substitution. Subtract a primitive in the [full degree-twenty-three kernel](paths/spin-nine/high.md). This gives
$$
                        dP=0,\qquad d_S Z+\beta P=0 .             \tag{2}
$$
All higher actual spinor components include the induced changes. No truncation of those components is implied by (2).

## The tenth pure equation with its source

Denote by $T^{[0]}$ the pure reflection-even output of $T$ on skew inputs. Its formal value $V=T^{[0]}(P,Z)$ uses the scalar spin trace with dimension $128$. The [first derivative identity](paths/spin-contact.md) and (2) give $dV=0$. By the loop valence, four spinor inputs at nine cannot enter this pure output. Take any formal lift $J_0$ of the even pure part of $H_{10}$. Then $dJ_0+V$ lies in the trace kernel by (1), with total degree twenty-five and $50+h$ derivatives. It is closed through seven vectors. Apply the [degree-twenty-five vanishing](paths/higher/integrated.md) in that quotient and subtract a kernel primitive. With the same notation for the corrected lift,
$$
                       dJ_0=-V\quad\text{through seven vectors}. \tag{3}
$$
The source remains in (3) before any trace projection.

The [further reduction of the ninth pair](paths/lower-nine/) makes both $P$ and $Z$ zero through four vectors. It uses the full order-zero differential at every subtraction and therefore fixes the lower data for (3). In particular the four-spinor equation is homogeneous in these degrees.

## The two-spinor comparison and the missing term

Let $J_2$ lift the actual two-spinor coefficient of $H_{10}$. For this paragraph use the quotient by $f\ge7$, where $f$ is half the Clifford degree minus the relative spinor momentum order. The [tenth-order comparison](paths/spin-ten/comparison.md#the-vector-cutoff) proves that a degree-twenty-five kernel error closed through six vectors is removable through five. Its [second family](paths/spin-ten/second.md) uses the same momentum action as the first, with the opposite Clifford multiplication on the indicated associated term.

To apply this result a source $S$ is needed with
$$
  d_S S=-\beta V,\qquad
  \operatorname{ev}(S)=(TH_9)^{[2]} .
$$
Here $[2]$ denotes the two-spinor output, and the first equation is required through six. Indeed (3) and $d_S\beta=-\beta d$ give
$$
        d_S(d_SJ_2+\beta J_0+S)=\beta V+d_SS.
$$
The odd pure part of $H_{10}$ contributes only in $f=7$ by [chirality](paths/clifford.md#which-grades-enter-the-hexagon). Thus the displayed error would be a kernel cocycle in the required range. The source includes a hexagon on the **four-spinor** part of $H_9$. Neither the pure equation nor (2) determines this part. A [second-derivative identity](paths/second-contact.md) with higher coefficients set to zero does not justify deleting the term.

The [formal Jacobi calculation](paths/four-spin/jacobi.md) reduces the source problem to matching the differential of the four-to-two hexagon to its value on the spinor bracket. The apparent Jacobi correction vanishes in the required Clifford grades. The [four-spinor construction](paths/four-spin/source.md) now controls the actual coefficient through six and gives both source equations. It removes the two-spinor error through five. At six the pure hexagon of the residual still enters the closure test.

For the final bulk test one needs a closed formal representative of the joint insertion in (1) through six vectors. The [degree-twenty-seven result](paths/eleven-gluing.md#closure-through-six-gives-exactness-through-five) would then remove the trace error through five. Only after that step does exactness of the eleven-metric projection imply the desired transport primitive on eleven free closed two-forms.
