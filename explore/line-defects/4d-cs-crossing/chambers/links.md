# All coefficients of the linear Wilson connection by ordered link moments

The [Ward construction](../fourth/variation/higher.md) and its [extension to symmetric and exterior powers](../powers/README.md) specify the connection by two-input integrals. Here we give a finite graph generation rule and explicit series with error bounds for every coefficient. We also evaluate two entire families individually, and extract a nonzero combination of the **undecorated** fourth-order Ward integrals.

Use the same linear homogeneous connection
$$
 E(X)=\sum_{j\ge0}e_j\hbar^j\rho(X^{(j)}(0)),
 \qquad e_0=1,\quad e_1=e_3=e_5=\cdots=0.
$$
Here $X$ is a traceless matrix test polynomial at the line. For the first nontrivial terms put $A=m^2+\varepsilon(m-1)N$ for the degree $m$ symmetric ($\varepsilon=1$) or exterior ($\varepsilon=-1$) power of the defining representation of $\mathfrak{sl}_N$. Exclude the zero Lie algebra action of the determinant line. The defining case has $A=1$. Then
$$
 e_2=\frac{N^2}{144}+\frac{N^2}{48\pi^2}+\frac A{24}.
$$
Write $B_{4,\mathrm{bare}}$ for the order-four two-input operation using only ordinary line couplings. With $z$ now the local holomorphic coordinate centered at the line, the identity is
$$
\boxed{
 B_{4,\mathrm{bare}}(za,z^3 b)-B_{4,\mathrm{bare}}(z^2a,z^2b)
 =e_2\left(\frac{N^2}{180}+\frac{N^2}{96\pi^2}+\frac{A}{30}\right)
   \rho([a,b]).
}
$$
Both numerical factors are nonzero since their nonzero $\pi^{-2}$ coefficients are rational and $\pi^2$ is irrational. This isolates a difference of the bare integrals independently of the value of $e_4$.

## 1. Which terms enter the recursion

At any even order $h\ge2$, evaluate the two inputs $z a,z^{h-1}b$. The [three-input identity](../powers/README.md#1-the-two-input-contact-on-one-power) proves that the trial operation before $e_h$ is $h!e_h\rho([a,b])$. The two tree contacts give $[E(X),E(Y)]-E([X,Y])$. In this split the trial tree contribution is zero because $e_1=0$ and the trial $e_h=0$. Read a single coefficient on $a=E_{12},b=E_{21}$ by the unit bracket test of the powers calculation.

For the other terms consider one ordered connected graph, with $v$ bulk vertices, $l$ ordered line slots, two free test flags and $e$ propagators. Disconnected line groups vanish by the independent translation calculation in the [line-link argument](../fourth/variation/README.md#1-varying-the-angle). A test directly at a line slot is isolated and therefore occurs only in the two-endpoint tree. With the two tests at bulk vertices, the number $h_0$ of undeformed powers and the total order are
$$
 2e=3v+l-2,\qquad h_0=e-v=(v+l-2)/2,\qquad h=h_0+\sum_i j_i ,
$$
where $j_i$ are the individual endpoint derivatives. Their coefficients are $\prod_i e_{j_i}$. Each $j_i$ is even, so $h_0$ is positive even. For $v\ge2$ the [pure bulk degree bound](README.md#1-coordinates-and-signs) excludes $l<2$. The two tests are at distinct bulk vertices, since a vertex with only one propagator cannot supply three partial differentials. Two attachments at the same vertex violate the one-line bound $2k<3w+m'-1$ on $w$ bulk points, $m'$ line points and $k>0$ edges. Consequently
$$
 h_0+1\le v\le2h_0,\qquad l=2h_0+2-v .
$$

Enumerate connected simple bulk graphs of maximum degree three on these vertex counts with $e-l$ internal edges. Parallel internal edges vanish by the same relative bound and a tadpole has zero color. One can add a vertex with up to three neighbors to each smaller admissible connected core and identify isomorphic results. Removing a leaf of a spanning tree leaves a connected graph, and the subset bounds are inherited. Thus this enumeration is exhaustive. Choose the two ordered test vertices. The remaining degree deficits must be zero or one and identify the Wilson attachments. Take all orders of these modulo the core automorphisms preserving the tests. Divide by the order of the remaining stabilizer fixing the Wilson sequence, also for a decorated link.

At a bulk triple take $\operatorname{Tr}([a,b]c)$. Every contracted edge meets a bracket so the trace-dual matrix units suffice. [The program](links.py) joins their indices, with $N$ for each free label and a sum over the tensor slot at each Wilson letter. The signs of the two test slots are part of the [ordered flag convention](../fourth/variation/signs.md#sewing-a-line-face). The function jet_terms yields one link and the corresponding rank polynomial per term, including the factors $1/h!$ and inverse stabilizer and division by the bracket entry. Multiply by the scalar in Section 2 and by $\prod_i e_{j_i}$, then sum. No higher jet coefficient occurs on the right.

The complete order-four enumeration for $h_0=4$ is as follows. The initial column includes the pure bulk checks and distinct incidence requirements already. The last column counts the terms retained for the defining bracket entry. A retained term can still integrate to zero.

| Bulk vertices | Line slots | Initial | Two-slot zeros | Other radial zeros | Retained |
|---:|---:|---:|---:|---:|---:|
| 5 | 5 | 120 | 0 | 0 | 120 |
| 6 | 4 | 288 | 0 | 24 | 264 |
| 7 | 3 | 192 | 0 | 0 | 190 |
| 8 | 2 | 81 | 81 | 0 | 0 |
| Total | | 681 | 81 | 24 | 574 |

Two entries on seven vertices have zero defining color on this test. Three of the two-slot cases have stabilizer two, and every other stabilizer is trivial. Section 3 proves the entire two-slot vanishing before color. The remaining possibility for $h=4$ has $h_0=2$, and is evaluated in Sections 4 and 5.

## 2. Exact integration series

Fix the first line parameter at zero and the last at one using the [ordered span section](../fourth/variation/limits.md#5-passing-to-a-span-or-an-edge-gauge). We give the details of the radial change since losing one power here would give a divergent bound.

### Horizontal section

Use Cartesian coordinates $x,y$ along and normal to the straight line. After removing the common translation there are
$$
 D=2v+l-1
$$
horizontal coordinates before fixing the scale. Order the $x$ coordinates of all the bulk and line points, preserving the Wilson order, and order the bulk $y$ coordinates with zero. Use the $D$ successive positive gaps. A fixed span imposes that the sum of the gaps between the first and last Wilson points is one. Instead set the largest of all $D$ gaps equal to one, and allow every other gap to run from zero to one.

In detail let $R$ be the span and $g$ the chosen gap. Denote by $\Phi$ the form including all bulk $dz$'s and the test polynomials after removing the common line translation. This has degree one below the full relative dimension. At any fixed heat parameters it is annihilated by contraction with the vector assigning weight one to all horizontal coordinates, two to every $\bar z$ and zero to every $z$. It follows pointwise that
$$
 g\,dR\wedge\Phi=R\,dg\wedge\Phi .
$$
Indeed contracting their difference gives zero and the difference has top degree. This identity persists after the spectral integral. At fixed positive heat times write the density on the span section by wedging first with the differential of the first Wilson point and then with $dR$. After heat scale integration its horizontal homogeneity is $v-2e=1-D$. On the chart $g=1$ the change of the normalized span to these gaps supplies $R^{-D}$ from the Jacobian, and $R^{D-1}$ from that density by homogeneity. The remaining $1/R$ is exactly removed by replacing $dR$ with $dg$ using the identity. Equivalently, with positive heat intervals retained, rescale the heat variables as well when changing sections. They acquire common bounds multiplied by the appropriate squared scale, and the same identity applies at each heat assignment. The absolute estimates below dominate all these bounded-domain restrictions after the spectral integration. This justifies the change also near vanishing span.

Use the orientation of [the crossing formula](README.md#1-coordinates-and-signs) with two unpaired tests appended to the flag list. Put the two additional rows, differential of the first Wilson point and differential of the chosen gap, first in the determinant. The common sign is $\epsilon(-1)^{e+v+J_+}$ with $J_+$ the number of derivatives at initial ends. In the span section the omission of just the two extreme parameter rows would give the additional sign $(-1)^{l-2}$. The determinant with both prepended rows already contains that sign.

### Spectral integral

Ground the Wilson slots at the common spectral point. Let $U$ be the sum of spanning tree monomials of this grounded graph with positive edge parameters $t_e$. For an edge $i$ and test vertex $p$ let $N_{ip}$ sum the spanning two-component forests with $p$ off the ground component. Give a forest the sign obtained by evaluating the indicator of the nonground component at the initial endpoint minus its value at the final endpoint. The centered Gaussian pairing of the barred edge difference with $z_p$ is $N_{ip}/U$. This is the incidence minor formula obtained by replacing one row of the grounded Laplacian determinant with the edge difference and expanding along the test column. Equivalently each forest supplies the rank-one outer product of its nonground indicator to the adjugate. Adding $i$ to a contributing forest gives a tree and deleting $i$ recovers the forest. Hence
$$
 t_i |N_{ip}|_{\rm abs}\le U .
$$

Each surviving exterior choice has $v$ horizontal numerators and $h_0$ barred numerators, with additional barred factors for the derivatives. For tests of positive powers $p,q$ summing to $h$, pair the $h$ barred factors with the $p$ copies at $X$ and $q$ copies at $Y$. If $n_i$ is the number of barred factors on edge $i$ and $j_i$ now counts its derivatives, the Wick numerator is
$$
 p!q!\,[s^p]\prod_i(N_{iX}s+N_{iY})^{n_i}.
$$
Set $H=\sum_i t_i((\Delta x_i)^2+(\Delta y_i)^2)$. In logarithmic measure the common heat scale has exponent $2e+\sum_i j_i-v-h=e$. Fix a largest edge parameter equal to one and sum over these choices. The density on the two unit cubes of total dimension $d=e+D-2$ is
$$
 \boxed{\displaystyle
 \frac{\epsilon(-1)^{e+v+J_+}\,2^{h_0}(e-1)!}{(2\pi)^e}
 \frac{\prod_i t_i^{1+j_i}\ \cdot p!q!\,[s^p]\prod_i(N_{iX}s+N_{iY})^{n_i}
       \ \cdot\prod \text{horizontal numerators}}
      {U^{1+h}H^e} .}
$$
Sum with the signed exterior determinants as above. The source heat intervals can be exhausted independently before evaluating the series.

### Joint decay estimate

Use dyadic depths $a_i,b_j$ for heat parameters and gaps respectively, fixed coordinates at depth zero. Let $\mu_H$ be the minimum monomial depth in $H$, and $M=\max_i a_i$. Use shifted depths
$$
 a'_i=a_i-M,\qquad b'_j=b_j+(M-\mu_H)/2 .
$$
All shifted heat depths are nonpositive, the shifted minimum of $H$ is zero, and the smallest shifted gap depth $d_0=(M-\mu_H)/2$ is nonnegative since a zero-depth gap occurs in at least one horizontal edge difference. Count linear monomial depths exactly as in the [two-line calculation](README.md#3-uniform-decay-of-every-monomial), keeping the zero-depth fixed variables in the sums. The full exponent $L$ is invariant under a uniform heat shift. It changes by $+d_0$ under this gap shift since $D+v-2e=1$.

Choose greedy bases of the spectral incidence and both horizontal incidences in order of increasing $a'_i$. The horizontal bases here are **before** the gap section, with only horizontal translation removed, of combined rank $D$. Match their rows to all the gaps by a nonzero term of the determinant. If row $i(j)$ is matched to gap $j$, the slack is
$$
 s=\sum_j (b'_j+a'_{i(j)}/2)\ge0 .
$$
Every horizontal numerator contributes at least $-a'_i/2$ on its edge. Each barred numerator contributes at least $-a'_i$ relative to $U$, and the same inequality cancels the heat power of each derivative. At threshold $0<r<M$ put $P=\{i:a'_i<-r\}$. Denote the three ranks there by $r_z,r_x,r_y$ and the number of undeformed barred numerators by $B$. Exactly as for the strong prefixes of the two-line proof,
$$
 L+d_0\ \ge\ s+\int_0^M
 \underbrace{\frac{2r_z+r_x+r_y-3|P|+B}{2}}_{m(r)}\,dr,\qquad
 m(r)\ge\frac12 .
$$
For the last bound the number of horizontal numerators on $P$ is at most $r_z$, and all the pure bulk and one-line inequalities are strict even after including the determinant rows of the chosen gauge. Consequently
$$
 L\ge s+M/2-d_0\ge \max_j b_j
$$
by the gap assignment.

For the heat bound one must also recover $d_0$. For $0<r<2d_0$ the prefix is nonempty and proper. If its combined horizontal rank is $D$, its $x$ incidence is connected on **all** vertices, so the entire spectral rank is $v$. The inequality $|P|\le e-1$ then gives $m(r)\ge3/2$. Otherwise the missing horizontal rank contributes to the slack. More precisely
$$
 s\ge\frac12\int_0^{2d_0}(D-r_x-r_y)\,dr .
$$
This follows by summing $\max(0,d_0+a'_{i(j)}/2)$ over assigned rows. Hence $s+\int_0^M(m(r)-1/2)\,dr\ge d_0$, and
$$
 \boxed{L\ge\max\{M/2,\max_j b_j\}.}
$$

Use the [same rational algorithm](README.md#4-rational-series-and-explicit-truncation) with only $U,H$ of powers $1+h,e$. The bound on a box of maximum depth $k$ per unit numerator coefficient, before the common factor, is now
$$
 2^{-d}2^{v(1+h)}8^e 2^{-k/2}.
$$
On a retained box the lower-to-upper corner ratios are at least $2^{-v}$ and $1/8$, respectively. Thus both error certifiers apply, with geometric decay independent of all other boxes. At each fixed $h$ combine the finitely many graph bounds and the already determined coefficient intervals by ordinary sums and products. Refinement converges because only finitely many operations are required at each earlier order too. This supplies a series evaluation for the connection, even when the full crossing is computed more efficiently by the closed product formula.

## 3. All two-slot links vanish at every fixed heat assignment

Here $l=2$ and both line positions are fixed at zero and one on the span section. Then $v$ is even and $h_0=v/2$. At fixed heat times the spectral part, including any test and all derivatives, is independent of both horizontal Gaussian coordinates.

Fix the set $A_0$ of $v/2$ edges supplying a barred numerator and the set $M_0$ of $v$ other edges. Write $D_0$ for the edge incidence with both Wilson columns deleted, and $D_A,D_M$ for the restrictions to those two row sets. Dependent rows of $D_A$ already give zero since they supply both horizontal differentials. Otherwise let the columns of $U_0$ span $\ker D_A$ and put $J_0=D_M U_0$. Up to a fixed determinant, the remaining horizontal exterior factor is
$$
 \det[-\operatorname{diag}(\Delta y_{M_0})J_0\quad
       \operatorname{diag}(\Delta x_{M_0})J_0] .
$$
The two vectors of edge differences are independent Gaussians with common covariance
$$
 K=\frac12D_M(D_0^{\mathsf T}T D_0)^{-1}D_M^{\mathsf T},
 \qquad T=\operatorname{diag}(t_i).
$$
Their means are zero in $y$ and the affine harmonic solution in $x$. Calling the latter vector of edge differences $u$, one has $u^{\mathsf T}T_M J_0=0$ by the bulk equations of motion, since $D_A U_0=0$. Here $T_M$ restricts $T$ to the indicated edges.

The identity $KT_M J_0=J_0/2$ follows by substituting $D_M^{\mathsf T}T_M J_0=D_0^{\mathsf T}T D_0 U_0$. Each row in the determinant uses its own edge variable only once. Thus, as in the [bulk cancellation](../fourth/variation/higher.md#vanishing-at-every-positive-set-of-heat-times), we may replace both Wick covariances by $K-T_M^{-1}/2$ without changing an expectation. This matrix kills $T_M J_0$ and can be realized algebraically using independent complex multiples of real normal variables on its image. Its fluctuations and both original means are now orthogonal to the columns of $T_M J_0$. Consequently $\mathbf1^{\mathsf T}T_M$ annihilates the displayed determinant matrix on the left. This proves the assertion for all two-input links with exactly two line attachments. It includes every decorated four-cycle irrespective of the placement of its tests.

## 4. Every decorated chain word in closed form

Consider the ordered Ward chain with triples $(X,c,l'),(l',d,r'),(Y,e',r')$ as in the [orientation calculation](../fourth/variation/signs.md#the-ordered-two-input-chain). Below $c,d,e'$ refer to the three line attachments, called c,d,e in the code. Take derivative orders $i,j,k$ at these vertices, with tests $z^p X,z^q Y$ and $p,q>0$, $p+q=2+i+j+k$. We first evaluate this scalar before the connection coefficients.

Let the central bulk coordinates be $x,y,z$, and put
$$
 R_b^2=(x-b)^2+y^2+|z|^2,\qquad C_b=(x-b)dy-y\,dx
$$
at a line parameter $b$. In an outer convolution give that point the formal holomorphic displacement $z_b$ with barred coordinate still zero. The outer integral with the first test becomes
$$
 \frac{C_b}{\mathrm i((x-b)^2+y^2+(z-z_b)\bar z)}
 \frac{z^p-z_b^p}{z-z_b}.
$$
To verify, keep the two heat parameters $\alpha,\beta$ of that convolution. The conditional mean in the holomorphic test is $z_b+u(z-z_b)$ for $u=\beta/(\alpha+\beta)$. In the antisymmetric minors of the two displacements the pure mean terms are collinear and the centered two-variable contractions symmetric. At most one barred index occurs, so exactly the first derivative of the test at this mean multiplies the [linear convolution](../quantum-line/README.md#regulated-outer-convolution). Its heat weight is $\alpha\beta(\alpha+\beta)^{-3}d\alpha\,d\beta$. With $s=\alpha\beta/(\alpha+\beta)$ this is $ds\,du$. The exponential depends only on $s$ and the displayed squared distance. The mean derivative integrates over uniform $u$ to the divided difference. The formula for the other end uses the same orientation of the two-edge convolution as the cited sign calculation.

Differentiating $i$ times at $z_b=0$ gives the scalar sum
$$
 i!\sum_{a=0}^{\min(i,p-1)}
 \frac{z^{p-1-a}\bar z^{i-a}}{(R_b^2)^{1+i-a}}
$$
multiplying $C_b/\mathrm i$. The other outer sum uses $k,q$ and index $b'$ instead of $i,p,a$. The central leg supplies $(j+1)!\bar z^j/(R_d^2)^{j+2}$ times its old numerator. Put $L=i-a+j+k-b'$. The numerator left after the exterior multiplication is $y^2|z|^{2L}$ with the [same positive coefficient](../fourth/variation/signs.md#the-ordered-two-input-chain) $1/(8\pi^4)$ before these factorials. In taking the outer heat limits, one may perform these steps under compact intervals first. After the full Gaussian pairing the absolute forest bound of Section 2 controls the individual differentiated assignments. Alternatively differentiate at fixed positive heats before integrating the uniform share. Each derivative hitting the mean polynomial gives a nonnegative factor $1-u$, and each derivative on the exponential supplies $s\bar z$. After the exterior product the remaining factors in the central integral are nonnegative multiples of $y^2|z|^{2L}$ times the Gaussian. Thus the cutoff limits also follow from monotone convergence, with finite moments as evaluated below.

Place the extreme Wilson points at zero and one and call the middle point $s$. In the given line word reorder the three exponents attached to $(c,d,e')$,
$$
 (i-a,\ j+1,\ k-b'),
$$
to obtain $A_0,B_0,C_0$. Use the moments
$$
 J(A_0,B_0,C_0)=
 \int_0^1 ds\int_{\alpha+\beta+\gamma=1,\ \alpha,\beta,\gamma>0}
 \frac{\alpha^{A_0}\beta^{B_0}\gamma^{C_0}\,d\alpha\,d\beta}
 {\alpha\beta s^2+\alpha\gamma+\beta\gamma(1-s)^2}.
$$
The centered integral of $y^2|z|^{2L}$ at total Gaussian parameter $t$ equals $\pi^2 L!/(2t^{3+L})$. The scale now gives exactly one inverse variance. Dividing by the three Feynman factorials gives the complete per-word scalar
$$
 \boxed{\sum_{a,b'}\frac{i!k!\,L!}{16\pi^2(i-a)!(k-b')!}
       J(A_0,B_0,C_0).}
$$

### Finite rational evaluation of the moments

In this paragraph write $A,B,C$ for the three exponents of $J$. Set $\alpha=w\sin^2\phi,\ \gamma=w\cos^2\phi,\ \beta=u^2=1-w$. Integrating over $s$ gives
$$
 J=4\int_0^1 u^{2B}(1-u^2)^{A+C}
 \int_0^{\pi/2} V(\sin^2\phi)\arctan(u\tan\phi)\,d\phi\,du ,
 \qquad
 V(t)=t^A(1-t)^C+t^C(1-t)^A.
$$
Write the primitive of the outer polynomial, zero at zero, as $uP(1-u^2)$, so
$$
 P(x)=\sum_{j=0}^{A+C}\frac{(-1)^j\binom{A+C}j(1-x)^{B+j}}{2B+2j+1}.
$$
At $u=1$ the inner integral equals $\pi^2(2A)!(2C)!/[4^{A+C+1}A!C!(A+C)!]$ by reflection. Its derivative is $\tfrac12\int_0^1 V(t)/(1-(1-u^2)t)\,dt$. Integration by parts with $x=1-u^2$ gives
$$
 J=\frac{4P(0)\pi^2(2A)!(2C)!}{4^{A+C+1}A!C!(A+C)!}
   -\sum_{i,j}[x^i]P(x)\,[t^j]V(t)\!
   \begin{cases}
      \pi^2/6-\sum_{r=1}^i r^{-2} & i=j,\\
      \big(\sum_{r=1}^i r^{-1}-\sum_{r=1}^j r^{-1}\big)/(i-j)&i\ne j .
   \end{cases}
$$
The cases are the integrals of $x^it^j/(1-xt)$ on the square, obtained by summing the positive geometric series. This proves that every ordered decorated chain has a strictly positive value in $\mathbb Q+\pi^{-2}\mathbb Q$. Positivity follows directly from the simplex formula.

## 5. The bare fourth-order difference

At $h_0=2$ only the six chain words and the two-slot zeros are possible. For total order four, sum the three choices of the attachment carrying a second derivative, without its $e_2$ coefficient. Reversing each word preserves its scalar. The preceding formulas give

| Split of input degrees | cde | dce | ced |
|---|---:|---:|---:|
| $(1,3)$ | $1/20+43/(288\pi^2)$ | $1/20-13/(144\pi^2)$ | $1/20-17/(288\pi^2)$ |
| $(2,2)$ | $1/36+11/(144\pi^2)$ | $1/36-11/(288\pi^2)$ | $1/36-11/(288\pi^2)$ |

For the three sums of a color and its reverse the bracket coefficients are $N^2+2A,2A,2A$. Indeed the middle pair minus either outer pair is a double commutator, with color $N^2\rho([a,b])$ by the [adjoint contraction](../quantum-line/README.md#universal-finite-term). The sum of all three pairs is $6Q_{ab}=(N^2+6A)\rho([a,b])$ from the [power calculation](../powers/README.md#2-explicit-second-derivative-connection). These equations determine each pair.

The lower-order terms at the two splits are therefore, in bracket units,
$$
\begin{aligned}
 (1,3):\quad &e_2\left[\frac{N^2}{20}+\frac{43N^2}{288\pi^2}+\frac{3A}{10}\right],\\
 (2,2):\quad &e_2\left[\frac{N^2}{36}+\frac{11N^2}{144\pi^2}+\frac A6\right]+4e_2^2 .
\end{aligned}
$$
The last term comes from the two differentiated endpoints of the commutator tree. After adding the bare fourth-order graphs both rows must be the same $24e_4$ by the three-input identity. Subtracting the two lower-order expressions in reverse order gives exactly the bare difference stated at the beginning.

## Reproduction and scope

[Computation](links.py) · [Finite checks](links.json) · [Independent calculation](../../../../notes/reviews/2026-12-13-ward-links.md)

~~~sh
python3 -B links.py | cmp - links.json
~~~

The program uses SymPy, NetworkX and [the exact chamber arithmetic](chamber.py). The replay checks the summed and individual insertion coefficients, both order-four splits, eighteen paired-word colors through third tensor powers, all graph counts and the polynomial relation for each of eight gap sections on nine decorated examples. The two additional tree contacts are treated analytically above. Calling chain with line word, vertex-ordered derivative tuple and two test powers gives a closed scalar. Link.enclose returns rational endpoints with $(2\pi)^{-e}$ extracted. The unrestricted link enumeration and truncations are finite at every fixed order and accuracy. Their costs grow rapidly with graph size. The explicit low-degree checks do not constitute a numerical evaluation of every higher coefficient, in particular the complete $e_4$.
