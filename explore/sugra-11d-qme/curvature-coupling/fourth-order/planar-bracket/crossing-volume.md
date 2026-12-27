# Crossing areas, graph separators and order one of the reduced cubic

Use the [reduced equation](all-orders.md) and the [soft waves](convergence.md#number-of-graphs-and-size-of-the-heat-kernel). For absolute constants $B,C$ one has
$$
 \boxed{\displaystyle
 \left|[d^{k-3j}V^j]c_k\right|
 \le \frac{6^k B^j(1+\log(2j+2))^{Cj}}
 {(2k+1-2j)!\,(j!)^2},\qquad 0\le3j\le k .}                 \tag{1}
$$
In particular the entire function $F(x)=\sum_{\substack{k\ge0\\\mathrm{curvature\ orders}}}s^kc_k x^{2k+1}$ has order at most one in area. This is a sharp uniform order bound, since $V=0$, $sd\ne0$ gives $\sinh(\sqrt{6sd}\,x)/\sqrt{6sd}$. The logarithmic loss in (1) does not give finite exponential type.

## The area spent by crossings

Take $L=2r>0$, $n=2L+2$ vertices, $3L+1$ internal edges and four external legs. At $0<\tau<1/2$ the external momenta are
$$
 p_0=(-2\tau,-\tau),\quad p_1=(1,0),\quad p_2=(0,1),\quad
 p_3=(2\tau-1,\tau-1).
$$
For a connected graph write $y_e$ for the two-component current and $t_e>0$ for its resistance. The voltage equations give points $P_v$ in the plane, unique up to translation, satisfying
$$
 P_j-P_i=t_e y_e \qquad (e\text{ directed from }i\text{ to }j).
$$
Draw each edge as this straight segment. At mark $i$ append an infinite ray in direction $-p_i$, carrying that outgoing vector. The three outgoing vectors at every original vertex now sum to zero. For a generic drawing write $z_v(\tau)$ for the determinant of two incoming flags in the chosen order. Then
$$
 \boxed{\displaystyle
 \sum_{\mathrm{vertices}\ v}|z_v(\tau)|
 +2\sum_{\substack{\{e,f\}\\\mathrm{internal\ crossing\ pairs}}}
      |\det(y_e,y_f)|\ \le\ 1+\tau .}                       \tag{2}
$$
Crossings are between relative interiors. All pairs at a multiple transverse crossing are counted.

To prove (2) apply the determinant-one shear $(u,v)\mapsto(u+v,v)$ to points and vectors. Orient strands toward increasing first coordinate. On a vertical line avoiding the events of the drawing, list their currents $f_i=(X_i,Y_i)$ from bottom to top, so $X_i>0$. Sweep the line to the right and track
$$
 \sum_{\substack{i<j\\\mathrm{ordered\ strands}}}\det(f_i,f_j).
$$
Across a local event the total incoming vector equals the outgoing total, so pairings with the unaffected strands cancel. The incoming strands at the event are ordered by decreasing $Y_i/X_i$ and the outgoing ones by increasing $Y_i/X_i$. The increase is the sum of the absolute determinants of incoming pairs and of outgoing pairs. Each original vertex, including each mark, contributes $|z_v(\tau)|$ and each crossing pair contributes twice its absolute determinant. This calculation also allows events at the same horizontal coordinate at different heights. On the far left there are just the two incoming rays with vectors $p_1,p_2$ in the sheared frame, giving $-1$. On the far right the other two rays give $|\det(p_0,p_3)|=\tau$. Dropping the nonnegative contributions involving crossings with rays proves (2).

## Exceptional drawings

Here and below volumes refer to the joint image in two sets of $L$ fundamental chord coordinates, with ordinary Lebesgue measure. A change of spanning tree or edge orientations preserves this volume, since the two integral cycle bases are related by a unimodular change in each component. Bridges give zero bare density and can be discarded in the kernel estimate. We take bridgeless graphs throughout. Loops of length one force zero current in an independent chord and thus zero joint volume. A graph of zero joint volume gives zero absolute integral by the [Gaussian section bound](../../../../five-d-cs-costello/order-six/logarithmic/count.md#a-signed-determinant-as-a-zero-count).

For every graph of positive joint volume we may work first with a dense open set of resistances. We verify this in detail. On the full affine space of conserved flows each scalar edge readout is nonconstant because the edge belongs to a cycle. No edge is forced to have zero horizontal component or to be parallel to a fixed external ray. For two distinct internal edges with independent cycle columns, their determinant is a nonzero polynomial on that space. Dependent nonzero columns give a two-edge cut. Indeed no cycle through one edge can avoid the other, so deleting the other makes the first a bridge. If both sides carry exterior legs the total momentum on either side is nonzero, as is seen from the four waves above. Up to signs the two readouts then differ by a fixed nonzero vector, so their determinant is again a nonzero polynomial.

If one side of a two-edge cut has no exterior legs it has a cycle, since a nonempty trivalent tree has at least three boundary flags. The two boundary currents on that side are opposite. Every electrical current on that side is a scalar multiple of the boundary vector by uniqueness of the scalar voltage solution in each component of momentum. But an edge on an internal cycle has a readout independent of a cut readout, by varying that internal cycle. Their determinant is a nonzero polynomial identically vanishing on the attainable image, contradicting positive volume. This covers all possible dependent pairs. In particular parallel edges in the graph cannot occur at positive joint volume, since their voltage differences would be parallel.

All these nonzero polynomials avoid zero simultaneously at some attainable values by positive volume. Currents and grounded potentials are rational functions of positive resistances. Thus the exceptional equalities in the resistance variables are proper algebraic conditions. In addition no two vertex positions agree identically and no third vertex is identically collinear with the endpoints of an edge. To see this, let $G$ be the grounded graph Laplacian with conductances $1/t_e$, let $b_e$ be the grounded incidence column with signs head minus tail and regard $P$ as the matrix of grounded positions. The matrix $GP$ is fixed, so
$$
 \partial_{t_e}P=G^{-1}b_e\, y_e^{\mathsf T}/t_e .
$$
An identity of two positions would, after differentiation at a generic point, make their difference of coordinate readouts annihilate every $G^{-1}b_e$, which span the grounded space. For collinearity with an edge $e=ij$ write locally $P_u=(1-\alpha)P_i+\alpha P_j$ at distinct endpoints. Differentiate and take the component transverse to $y_e$. This kills the derivative of $\alpha$. Since each $y_f$, $f\ne e$, is transverse to $y_e$ at a generic point, the readout $P\mapsto P_u-(1-\alpha)P_i-\alpha P_j$ would annihilate every $G^{-1}b_f$ with $f\ne e$. They still span because $e$ is not a bridge. This is impossible for a third vertex $u$. A vertex lying identically on another vertex's exterior line is excluded in the same way by projection transverse to that fixed line. The differentiation is on the full positive cone, and all excluded equalities are invariant under common scaling.

It follows that (2) holds on the generic set just described. For planarization one may separate multiple transverse intersections by an arbitrarily small perturbation, keeping each pair of crossing internal segments crossing once and creating no new pairs. The nongeneric set of lengths is null in the projective chart. For a volume bound on the entire chord image one can also take closures of the finite encodings below. Their bounds use closed inequalities on currents and vertex areas. The only excluded limit points needed in the integration of the terminal pieces have a zero horizontal edge component, a finite union of null hyperplanes in chord space.

## A local volume bound with fixed boundary currents

For any connected piece with $N$ original vertices and $m$ retained internal edges, put $q=m-N+1$. Freeze all currents on flags leaving the piece. Keep the same positive horizontal orientation on the internal edges, which is acyclic. The $q$ internal chord variables in each component give affine coordinates on conserved currents. Suppose the sum of absolute vertex areas in the piece is bounded by $A$. More generally we may replace one summand $|z_v|$ by $|z_v-\sigma|$ for fixed $\sigma=1$ or $-1$. Then for this orientation the conditional joint volume is at most
$$
 \frac{(2A)^q}{q!}.                                           \tag{3}
$$

Use any deterministic topological order for the given orientation, without summing over such orders. Include deleted incident edges as fixed boundary flags, even when their other endpoint lies in this same piece. With all three horizontal components nonzero, conservation requires one incoming and two outgoing flags or the reverse. All outgoing currents are determined by conservation and previously fixed values except at vertices with two outgoing internal edges. At each such split select one outgoing current. On the affine space determined by the fixed boundary data the scalar readouts so obtained span the dual of the circulation space, because together they determine every current. In order, retain the first readouts increasing that rank. There are $q$ of them. In each component their linear part in fundamental chord coordinates is an integer matrix of nonzero determinant and hence absolute determinant at least one. Each earlier omitted readout depends affinely only on the earlier retained ones. This also proves that the incoming currents at a retained split depend only on earlier retained coordinates.

With $(X,Y)$ the incoming vector and $(u,v)$ the chosen outgoing vector, replace its two coordinates by
$$
                 (u/X,\ Xv-Yu).
$$
The ratio lies in $(0,1)$ and the second coordinate is the vertex determinant up to sign. The change is triangular with diagonal determinant one and is injective by successive reconstruction. The ratio coordinates lie in the unit cube and the others in a possibly translated ball for the sum of absolute values. This proves (3), including $q=0$. An orientation sum costs at most $2^m$.

## A hierarchy of small crossing counts

Fix an integer $J\ge r$ and put $\ell=1+\log(2J+2)$. For $1/J\le\epsilon\le1$ and $0<\tau<\epsilon/2$ restrict to lengths where $M=\max_{v\ \mathrm{nonsoft}}|z_v(0)|\ge1-\epsilon$. Choose a maximizing vertex $v_*$ and $\sigma$ matching its sign, with either sign allowed at zero. By the [tree estimates](flow-volume.md#the-shifted-factorial), $\sum_v|z'_v|\le3$, and the areas are affine in the soft parameter. Give $v_*$ cost $|z_{v_*}(\tau)-\sigma|$ and every other vertex cost $|z_v(\tau)|$. Give a crossing pair of internal edges cost $2|\det(y_e,y_f)|$. By (2) the total cost is at most
$$
 (\epsilon+3\tau)+(1+\tau)-(1-\epsilon-3\tau)
 =2\epsilon+7\tau\le 6\epsilon .
$$
One may increase this last constant to $10$ when passing to the closure, by approximating the restricted lengths by generic lengths with $M\ge1-2\epsilon$.

For a connected piece $H$ of $N$ vertices let $A_H$ be the sum of its vertex costs and the crossing costs of pairs both still retained in $H$, plus $\epsilon N/n$, rounded **up** to a power of two. At each level of a decomposition into disjoint pieces,
$$
 A_H\ge\epsilon N/n,\qquad \sum_H A_H\le22\epsilon.           \tag{4}
$$
All constants in what follows are absolute. A piece with $N\le\ell^{14}$ is terminal. At each larger piece put
$$
                  h_H=A_H\,\ell^8/N^2 .
$$
Mark an edge $e$ of $H$ if at least $N/\ell^8$ other retained edges $f$ cross it and satisfy
$$
                |y_f|\ge |y_e|,\qquad
                |\det(y_e,y_f)|\le h_H ,                     \tag{5}
$$
where lengths of vectors are Euclidean in the original frame. Remove all marked edges. The remaining drawing has at most $C_0 N^2/\ell^8$ crossing pairs. The pairs of determinant larger than $h_H$ are bounded in number by $A_H/(2h_H)$. For the others charge the shorter edge, breaking ties arbitrarily. Each remaining edge receives fewer than $N/\ell^8$ charges, and there are at most $3N/2$ edges.

Insert a new vertex at each of these remaining crossings after the small perturbation above. We use the [weighted planar separator theorem of Lipton and Tarjan](https://doi.org/10.1137/0136016). For a planar graph on $v$ vertices with nonnegative vertex weights of total one, removal of at most $C_1\sqrt v$ vertices leaves components each of weight at most $2/3$. Use weight $1/N$ at the original vertices and zero at the new ones. Delete the retained original edges incident to a selected original vertex or passing through a selected crossing. These additional deletions are called separator edges. There are at most
$$
 C_2\sqrt{N+C_0N^2/\ell^8}\le C_3 N/\ell^4
$$
of them since $N>\ell^{14}$. Keep all the original vertices, with any isolated one forming a singleton. Each resulting connected component has at most $2N/3$ vertices. These are the children of $H$. Recursion has depth at most $C_4\ell$ and removes at most $C_5 n/\ell^3$ separator edges in total.

## The angular restriction on marked edges

Every individual edge current has norm at most $\sqrt2$ by the two unit scalar charge bounds. Currents of norm at most $\sqrt{h_H}$ lie in a disk of area $\pi h_H$. For the remaining marked edges group norms in dyadic bands $[R,2R)$ starting at $R=\sqrt{h_H}$. In such a band (5) puts every one of the counted partners within angular distance $(\pi/2)h_H/R^2$ of the line of $y_e$, modulo $\pi$. Indeed the sine of that distance is at most $h_H/R^2$.

Partition the circle of lines into $\lceil\pi R^2/h_H\rceil$ equal intervals of width between $h_H/(2R^2)$ and $h_H/R^2$. For every occupied interval of marked edges a bounded number of neighboring intervals, including itself, contain at least $N/\ell^8$ distinct partner edges of the piece, counting partners of all sizes. Each partner lies in at most nine such neighborhoods since the angular displacement is at most $\pi$ times the interval width. Hence at most $(27/2)\ell^8$ intervals at this scale are occupied. For each occupied interval the union of its two opposite annular sectors has area at most $3 h_H$. These sets control the **two** current coordinates together.

Since $h_H\ge1/(Jn^2)$ and $n\le4J+2$, there are at most $C_8\ell$ bands and at most $C_8 J n^2$ intervals to choose from per band. The list of occupied intervals at a nonterminal node therefore costs at most $\exp(C_9\ell^{10})$ choices. At every depth there are at most $n/\ell^{14}$ nonterminal nodes, so the total list cost is at most $\exp(C_{10} n)$. Once the lists are fixed each marked edge can be assigned to a region of area at most $C_7 h_H$ with at most $C_{11}\ell^9$ choices including the small disk. The use of closed sectors for the volume estimate changes no bound.

## Graph count times volume

Choose a spanning tree in every terminal component. Recursively extend the trees of the children to a tree of the parent, using deleted edges joining children. This gives a global spanning tree whose restriction to every piece is a spanning tree of that piece. A chord is assigned to the node where it was removed or to its terminal component. Write $d_H$ for the number assigned to $H$, including all types. Thus
$$
           \sum_H d_H=L,\qquad d_H\le 3N_H/2 ,
$$
with $N_H$ the size of $H$.

We spell out the count to avoid a vertex factorial. Root and order the global spanning tree. The number of its plane shapes is at most $4^{n-1}$. Give each vertex three slots and record the parent, ordered children, any external label and the starts or ends of its chords. These local data cost at most a constant to power $n$. Record the deletion depth on every tree edge, using a special value for a terminal tree edge. Cutting tree edges level by level recovers all node vertex sets because the tree restricts to a tree in every piece. One may also record the stopping depth at each vertex. Give each chord start its assigned depth and type. It then has at most $3N_H$ target slots in the specified node, allowing overcounting. This describes every graph, without requiring uniqueness. The inverse automorphism weight is at most one. The total number of nodes is at most $2n-1$ since every nonterminal has at least two children. The dyadic budgets have at most $C_{12}\ell$ choices apiece by (4). Including the angular lists, the choices of regions, the maximizing vertex, its sign and all orientations, the cost apart from the chord targets is bounded by $\ell^{C_{13}n}$.

For precision one can count the records **before** choosing targets. The plane tree, depths and start slots together with the recorded types and budgets already fix every $N_H,d_H$, type and budget in the estimate. For each completion of such a record use its global fundamental chord coordinates. At a marked chord the volume factor is at most $C_7 h_H$, and at a separator chord it is at most a constant. After fixing all these chords, boundary currents of every terminal piece are fixed. Indeed the fundamental cycles of all still free terminal chords lie inside their respective pieces. We may apply (3) independently in each terminal piece and then integrate over the fixed chords. All restrictions discarded here only enlarge the sets.

Combining the target count with these volume factors gives the following bounds per chord, enlarging absolute constants as needed.
$$
 \begin{array}{c|c}
 \text{type at }H & \text{target count times volume per chord}\\ \hline
 \text{marked} & C_{14}\ell^8 A_H/N_H\\
 \text{terminal} & C_{14}N_H A_H\le C_{14}\ell^{28} A_H/N_H\\
 \text{separator} & C_{14}N_H\le C_{14}n^2 J\, A_H/N_H .
 \end{array}
$$
The terminal row drops the factorial in (3). The product of all extra $n^2J$ factors is at most $\exp(C_{15}n)$ by the separator count. Finally, by (4) and the depth bound,
$$
 \prod_H(A_H/N_H)^{d_H}
 \le \left(\frac{\sum_H d_H A_H/N_H}{L}\right)^L
 \le \left(\frac{C_{16}\epsilon\ell}{L}\right)^L .
$$
Write $V_{12}(\Gamma;\epsilon,\tau)$ for the joint chord volume on the indicated length set. Since $n\le 3L$ and $L!\le L^L$, the sum is bounded by
$$
 \boxed{\displaystyle
 \sum_{\substack{\Gamma\\\mathrm{bridgeless\ graphs}}}
 \frac{V_{12}(\Gamma;\epsilon,\tau)}{|\operatorname{Aut}\Gamma|}
 \le \frac{\ell^{C_{17}L}\epsilon^L}{L!}.}                   \tag{6}
$$
Here every power of a constant to power $L$ has been absorbed into the logarithmic factor. At $\epsilon=1$ we may take $J=r$. For the restricted volume the generic drawings with $M\ge1-2\epsilon$ furnish the required finite cover by closed chord regions and vertex inequalities, with the enlarged constant in (4). The orientation and topological order can be kept fixed along a subsequence, so (3) still bounds this cover off the null horizontal hyperplanes. This explains the closure step without assuming that a null set of lengths has null chord image.

## Restricted kernel coefficients

Use the [absolute integral](area-concentration.md#restricting-the-length-integral)
$$
 I_{r,i}(W)=
 \left(\frac{384}{6^3\pi}\right)^r
 \sum_{\substack{\Gamma\\\mathrm{graphs}}}\frac1{|\operatorname{Aut}\Gamma|}
 \int W\,|[\tau^i]D_\Gamma|,\qquad i=1,2 .
$$
The Gaussian section argument restricts to any measurable subset of lengths with the same root multiplicity estimate. In particular, for each $\tau$ it multiplies a bound for the restricted joint volume by $\pi^r$ to bound the restricted integral of $|D_\Gamma(\tau)|$. The restriction $M\ge1-\epsilon$ is fixed as $\tau$ varies. Apply the [signed interpolation and Markov bounds](convergence.md#number-of-graphs-and-size-of-the-heat-kernel) to the sum of integrals of the restricted densities multiplied by the signs of their respective coefficients. The degree is at most $2r$, interpolation gives continuous endpoint values, and shrinking the interval to $[0,\epsilon/2]$ costs $\epsilon^{-i}$ beyond the factor $32^r$. Hence (6) gives
$$
 I_{r,i}(\mathbf1_{M\ge1-\epsilon})
 \le \frac{\ell^{C_{18}r}}{(2r)!}\,
       \max(\epsilon,1/J)^{2r-i}\qquad (0\le\epsilon\le1).     \tag{7}
$$
For $\epsilon<1/J$ we used monotonicity. This cutoff prevents any negative power of $\epsilon$ in the overhead of the graph descriptions.

Fix $\delta=1/\ell$, $r\le j\le J$, $\beta=\delta(j-r)$, and $q=2r-i\ge0$. Integrate (7) against $\beta(1-\epsilon)^{\beta-1}d\epsilon$ when $\beta>0$. This recovers $M^\beta$ by integrating from $1-M$ to one. For $\beta=0$ use (7) at one. The resulting bound is
$$
 \begin{aligned}
 I_{r,i}(M^\beta)
 &\le \frac{\ell^{C_{18}r}}{(2r)!}
 \left(J^{-q}+\frac{q!}{\prod_{m=1}^q(\beta+m)}\right)\\
 &\le \frac{2\ell^{C_{18}r}}{(2r)!}
              \left(\frac{2r}{\delta j}\right)^{2r-i}.        \tag{8}
 \end{aligned}
$$
Indeed $\beta+m\ge \delta j m/(2r)$ for $1\le m\le2r$, since
$\delta(j-r)+m-\delta jm/(2r)
=\delta(j-r)(1-m/(2r))+m(1-\delta/2)\ge0$. Empty products include $q=0$.

## Recovering the second factorial

For the duration of the induction keep $J,\ell,\delta$ fixed. Put $p=2-\delta$ and, for $0\le3j\le k$ with $j\le J$, use
$$
 m=2k+1-2j,\qquad
 Q_{k,j}=\frac{m!}{6^k}[d^{k-3j}V^j]c_k,\qquad
 |Q_{k,j}|\le \frac{T^j}{(j!)^p} .                           \tag{9}
$$
We will take $T=\ell^{C_{19}}$ for an absolute $C_{19}$. The $j=0$ row is an equality by the Moyal solution.

At each nonsoft vertex write $b_v=|z_v(0)|$. For $a=j-r$ the allocation sum satisfies
$$
 \sum_{\substack{\sum_v j_v=a\\\mathrm{nonsoft\ orders}}}
      \prod_v\frac{b_v^{2j_v}}{(j_v!)^p}
 \le \frac{M^{\delta a}}{(a!)^p}.                            \tag{10}
$$
For exponent one the sum is $(\sum_v b_v^2)^a/a!\le M^a/a!$. For exponent two it is bounded by the square of the sum with $b_v^{j_v}/j_v!$, hence by $1/(a!)^2$ since $\sum_v b_v\le1$. Hölder's inequality with weights $\delta,1-\delta$ gives (10).

The [shifted factorial allocation](flow-volume.md#the-shifted-factorial) is unchanged for the remaining powers. Explicitly, for vertex orders $k_v$, put $n_v=k_v-j_v$. We have $\sum_v n_v=k-j-2r$ over $4r+1$ nonsoft vertices. After taking out $6^{k-3r}T^{j-r}$ and the factors in (10), each undifferentiated vertex contributes $b_v^{2n_v+1}/(2n_v+1)!$. The sole possible differentiated vertex instead contributes at most
$$
 \frac{2k_v+1}{2n_v+1}|z'_v|\frac{b_v^{2n_v}}{(2n_v)!}
 \le \frac32 |z'_v|\frac{b_v^{2n_v}}{(2n_v)!}
$$
because $n_v\ge2j_v$. Now enlarge the two allocations independently by dropping that constraint. The multinomial theorem bounds the remaining sum by $1/m!$, or $1/(m-1)!$ with a specified derivative before its factor $3|z'_v|/2$. The soft vertex contributes its linear term. The bounds $|z'_{\rm soft}|\le2$ and $|z'_{\rm soft}|\sum_{v\ {\rm nonsoft}}|z'_v|\le9/4$ give prefactors $2$ and $27m/8$ for kernel orders two and one respectively.

After dividing the recursion by the target in (9), the integral and allocation factor at order $i$ is bounded using (8) by
$$
 \begin{aligned}
 \frac{1}{T^r}\left(\frac{j!}{(j-r)!}\right)^p I_{r,i}(M^\beta)
 &\le\frac{2\ell^{C_{18}r}}{T^r}
 \binom{j}{r}^{\!2}\,\frac{(r!)^2}{(2r)!}
 \left(\frac{2r}{\delta j}\right)^{2r-i}\\
 &\le \frac{2\ell^{C_{18}r}}{T^r}
             (2e/\delta)^{2r}j^i
 \le 2^{-r}j^i .
 \end{aligned}                                                \tag{11}
$$
Use $\binom jr\le(ej/r)^r$ and choose $C_{19}$ large enough, independently of $J$. For $j\ge1$ the [soft recursion](all-orders.md#recursion) therefore gives
$$
 \begin{aligned}
 2k(2k+1)\frac{|Q_{k,j}|(j!)^p}{T^j}
 &\le m(m-1)+
 \sum_{\substack{1\le r\le j\\\mathrm{loop\ pairs}}}2^{-r}
             \left(2j^2+\frac{27}{8}mj\right)\\
 &\le m(m-1)+4mj\le2k(2k+1).
 \end{aligned}
$$
Here $m\ge4j+1$ and $2k(2k+1)-m(m-1)=2j(2m+2j-1)$. This proves (9) by induction on $k$ for every $j\le J$.

For a given $j>0$ take $J=j$. Then $(j!)^\delta\le\exp(j)$, giving (1). Since $m+2j=2k+1$, the multinomial theorem gives
$$
 m!\,(j!)^2\ge3^{-(2k+1)}(2k+1)! .
$$
Consequently on compact sets of $s,d,V$, the absolute Taylor coefficient at degree $2k+1$ is bounded by
$$
 \frac{B_1^k (1+\log(2k+2))^{C_{20} k}}{(2k+1)!}
$$
for constants $B_1,C_{20}$. The logarithm of the reciprocal of this bound divided by $(2k+1)\log(2k+1)$ tends to one. The coefficient formula for the order of an entire function proves the stated growth bound.

The [four-wave estimate](wave-packets.md) extends the same rate to all balanced complex external waves, before summing signs.

## Direct area check

At one rational length assignment for each of the 50 four-loop and 4,420 six-loop graphs the [check](crossing_volume.py) solves the voltage equations and intersects the segments and rays directly in the original potential plane. It verifies equality in (2) with all ray crossings included. The [counts](crossing_volume.log) give segment–segment, segment–ray and ray–ray crossings in that order.

~~~sh
python3 -IB crossing_volume.py | cmp - crossing_volume.log
~~~
