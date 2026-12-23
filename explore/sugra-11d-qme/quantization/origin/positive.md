# The absolute test on differentiated fields

Keep the linear vector fields. Use unit coupling and the ordinary jet differential in the [puncture calculation](puncture.md). Write $P$ for principal weight and $d$ for ordinary absolute degree. Let $C_m$ be the integrated symbols of length $m$ on divergence-free vectors $X_j$ and closed forms $F_j$, **both with $j\ge1$**. Divide by total derivatives on these jets. Use the ten [constant-form actions](../../curvature-coupling/fourth-order/README.md#the-ten-constant-two-form-actions) $D_i$ in volume order, indexed by the ten coordinate two-forms. They anticommute modulo total derivatives.

Consider the two spaces
$$
 \begin{aligned}
 S_m(P+10)&=\Big(\bigcap_i\ker D_i\ \text{in } C_m(P+10)\Big)^{SL_5},\\
 B_m(P)&=\Big(C_m(P)\Big/\sum_{\substack{i\\\text{two-form coordinates}}}
                     D_i C_m(P-1)\Big)^{SL_5}.
 \end{aligned}
$$
The sum is taken before invariants. The differential of $S$ is the strict integrated differential, including integration by parts on undifferentiated forms. On $B$ it is the ordinary bracket on the positive jets, discarding constant slots before computing it. Put $P=5T$. In the following comparisons take $d\ge13$.
$$
 \begin{aligned}
 H^d(E(5|10))_{5T}&\cong H^{d-5}(S(5T+10)) &&(T\ge3),\\
 H^{d-5}(B(5T))&\cong H^{d-5}(S(5T+10)) &&(T\ge5).
 \end{aligned}                                                   \tag{1}
$$
In the first line the induced inclusion of $S$ into the [strict integrated complex](../../curvature-coupling/third-order/constant-forms/tower/translation.md) with differentiated vectors and arbitrary field strengths is an isomorphism on cohomology. In the second line the map
$$
                B_m(5T)\xrightarrow{\,D_1\cdots D_{10}\,}S_m(5T+10)
                                                               \tag{2}
$$
is an isomorphism on individual spaces for every $m\ge5$. At $T=4$ it is surjective. The [relative comparison](../../curvature-coupling/fourth-order/STRONG.md) treats vectors with at least two derivatives separately. Here a single derivative suffices and linear fields contribute as exterior letters. No relative-to-absolute injection is used.

At physical order $k\ge4$ put $T=2k-3$. Then the obstruction is tested in the middle cohomology of
$$
 B_{T+6}(5T)\longrightarrow B_{T+7}(5T)\longrightarrow B_{T+8}(5T).
$$
The reduction alone does not compute either rank.

## One length on the puncture

Write $\tau=X_0$ for the five odd translations and $f=F_0$ for the ten even constant form slots. Count the other letters by $m$. The part of $Q$ preserving $m$ consists of translation transport on the positive slots, the action of $f$ on them and $(f\wedge f)^\sharp\partial_\tau/2$. In particular the action of $X_1$ on $f$ increases $m$ and is absent at this step. Every omitted term increases $m$ by one. These filtrations are finite at fixed auxiliary degree, ordinary degree plus weight, since each counted letter costs at least one and only the five translations have negative cost.

Fix $m$ and localize over $f\ne0$. Take the translation contraction first, then the $f$ action on the positive slots, as in the [relative chart computation](../../curvature-coupling/fourth-order/STRONG.md#localization-below-the-diagonal). The filtration by positive principal weight works unchanged since at fixed auxiliary degree this weight is determined by the translation count. Off the rank-two orbit there is a unit in the Koszul sequence. On the orbit three regular equations and three translations cancel, leaving two planar translation letters. Equivalently project to the orbit and discard those three exterior generators in an adapted frame, a chain comparison by the same filtration.

At $f=dp\wedge dq$ split the covectors into the plane $P_0$ and a normal complement $N$. For clarity we list the one-slot homology on **tests**. Above order one it consists of the planar Hamiltonian vectors. Indeed wedging a form with $f$ hits precisely transverse divergence-free fields and the kernel on closed forms consists of Lie derivatives of $f$, by the [two primitive calculations](../../curvature-coupling/second-order/README.md#1-puncture-the-ten-dimensional-space-of-constant-two-forms). At order one every vector is closed since its constant-form image was discarded. The image of $F_1$ is still the full transverse divergence-free subspace, of dimension $8+6=14$. The quotient of the 24 linear vectors therefore consists of the three planar traceless linear fields, one scalar and six mixed fields. The latter have plane-valued linear components depending on a normal coordinate, hence transform as $\operatorname{Hom}(P_0,N)$ on tests. No even slots survive. All these vector letters are exterior.

Only bounds on this page are needed. The remaining transport and later homology sheaves give equivariant subquotients of the listed exterior terms. Indeed projection to the reduced orbit is a local comparison in adapted frames, and the filtration by positive weight on it is intrinsic. Equivalently one can use the filtration by that weight on the original sheaf complex and the equivariant Koszul cohomology sheaves. The orbit is homogeneous, so locally free pieces can be tested at one point under its stabilizer. The reductive factors are $SL(P_0)\times SL(N)$ and the radical is $\operatorname{Hom}(N,P_0)$. Invariant sheaf cohomology in degree $a$ is computed by [radical cochains](../../curvature-coupling/third-order/constant-forms/tate.md#3-weight-and-depth-tools), $0\le a\le6$. In particular it is a subquotient after tensoring by the exterior power of the dual radical. No triviality of the radical action on the mixed fields is assumed.

Compensate principal scaling in the **cochain** convention of the relative chart computation by weights $1/2,-1/3$ on $P_0,N$. A planar vector of order $j$ then has character $5(j-1)/2$, including $j=0$ for the residual translations. The mixed vector has character $-5/6$ because one plane covector is replaced by one normal covector. The scalar has weight zero. Each radical cochain adds $5/6$, by pullback along the adjoint action. Auxiliary degrees are $2j-1$ for the planar letters and one each for a mixed field, scalar or radical cochain. Write $s\le6$ for the number of mixed fields, $2-j$ for the number of residual planar translations and $r$ for the sum of order minus one over the other planar fields. The two degrees on the page satisfy
$$
 d+5T=m+2r-2+j+a,\qquad 5T=\frac52(r-2+j)-\frac56s+\frac56a.
$$
Solving,
$$
 r=2T+2-j+(s-a)/3,\qquad
 d=m-T+2-j+(2s+a)/3\le m+8-T .                                 \tag{3}
$$
In particular for $T\ge3$ there are no invariant punctured groups above $m+5$. For $T\ge5$ both $m+4$ and $m+5$ are absent.

Independently, subtracting principal weight gives the following **ordinary contributions**.
$$
 \begin{array}{c|c|c|c}
 &\text{multiplicity bound}& d & P+15d\\ \hline
 \text{planar order }j\ge0 & j+2 & (3-j)/2 & 20-5j\\
 \text{mixed} &6&11/6&80/3\\
 \text{scalar} &1&1&15\\
 \text{radical cochain} &6&1/6&10/3
 \end{array}
$$
Keeping only positive entries in each column yields
$$
 \begin{aligned}
 d&\le 2(3/2)+3+4(1/2)+11+1+1=21,\\
 P+15d&\le 2(20)+3(15)+4(10)+5(5)+160+15+20=345 .
 \end{aligned}
$$
The bounds hold on the puncture at every fixed $m$ after taking invariants. They also apply to the whole absolute calculation by filtering by $m$ and using the exactness of reductive invariants. All sheaf calculations here are equivariant before taking those invariants. The global moving-frame argument gives a separate proof of the first bound.

## The two diagonal complexes

At fixed $m$, support at $f=0$ has the all-negative Laurent row in support degree ten. A term of Laurent degree $-10-b$ with $s$ translations has total degree $m+s-b\le m+5$. Thus ordinary fixed-length cohomology above $m+5$ vanishes in the puncture range just proved. For $m\ge5$ the [momentum depth bound](../../curvature-coupling/third-order/uniqueness/positive.md#reverse-the-order-of-the-two-koszul-calculations) leaves only the top translation coefficient modulo total derivatives on the counted letters. Here the order-one vector truncation is allowed since its difference from the untruncated module has finite length. Use first translation transport by filtering by $f$ degree, then project to the five-translation coefficient. On ordinary and on Laurent coefficients this is a chain comparison, since the quadratic contraction lowers translation count and the other incoming terms at the top are total derivatives.

On polynomials the remaining complex is $C_m[f]$ with the differential linear in $f$ given by the $D_i$, up to the common orientation sign. Hence there is no cohomology below $m+5$ and in that degree the kernel is $S_m(P+10)$, since the translation volume has weight $-10$. On support the top Laurent generator has weight $10$ and is invariant. The degree $m+5$ group is $B_m(P)$, since multiplication by $f_i$ contracts the first excess pole with unit coefficient. All other supported groups have lower degree.

For $T\ge3$ the ordinary length filtration in degrees $d-1,d,d+1$ thus has just the diagonal $m=d-5$ at degree $d$ and the corresponding adjacent entries. Small $m<5$ are excluded by $m+5<d-1$ and (3). The first differential increases length by one. Higher arrows entering or leaving the diagonal are absent by their length shifts. This identifies the first line of (1) once the differential is computed. For $T\ge5$ the support map to the ordinary complex at each diagonal entry is an isomorphism by (3), as both $m+4$ and $m+5$ vanish on the puncture. For $T=4$ it is surjective by vanishing at $m+5$.

For ordinary cochains use the [integrated projection](../../curvature-coupling/fourth-order/STRONG.md#the-two-filtrations). In a differentiated symbol the only potentially undifferentiated vector term integrates to zero by divergence and the only constant-form terms are $f_iD_i$ acting on the symbol. For a kernel representative write each $D_i$ result as a total derivative on positive jets. Integration by parts transfers the derivative to $f_i$, giving a first form jet. This is the induced $S$ differential. The five-translation projection computes it because all terms with four translations contribute total derivatives, with the same integration by parts on $f$. For a direct check let the length-$m$ class at the top translation coefficient be represented by a positive symbol $c$. Complete it to a cocycle for the length-preserving differential, using lower translation counts. The five-translation projection of the length-increasing differential on this cocycle equals the integrated differential of $c$, by the [translation identity](../../curvature-coupling/third-order/constant-forms/tower/translation.md#1-five-translations-on-chains). Its top coefficient is positive, since the new total degree is $m+6$ and the positive length is $m+1$. As it is closed for the length-preserving differential, all ten equations hold there. For the differential comparison in (1) the lengths are at least seven. Positive symbols embed into the larger integrated quotient in these lengths. Indeed away from the origin of all balanced momenta, eliminate a slot with nonzero momentum. Its truncation does not matter and the remaining independent momentum blocks preserve the inclusions. At the origin the balanced positive tensor has depth at least $m-5>0$, by the preceding translation calculation, so the kernel is zero. At $m=5$ only Koszul exactness below the top is used for (2). It needs depth five before taking the quotient and no positive depth afterwards. This identifies the two differentials on $S$. Finally an ordinary closed representative may be chosen with no length below $d-5$ by the vanishing already proved. Its five-translation projection reads only that length. Thus the first comparison in (1) followed by inclusion is exactly the [absolute translation theorem](../../curvature-coupling/third-order/constant-forms/tower/translation.md).

For support, project the augmented Čech complex to the all-negative row, a filtered comparison by Čech cohomology at each $m$. Multiply each representative by the translation volume and the simple Laurent pole. The quadratic contraction and all undifferentiated $f$ factors kill the pole. Translation transport, including the term differentiating the pole with an $X_0 F_1$ coefficient, repeats a translation. The linear field acts on each volume line by its trace in the relevant representation, zero on $\mathfrak{sl}_5$. Thus the length-increasing term is exactly the positive-jet bracket on $B$, with the common sign for passing five translations. This proves it descends to the quotient. Equivalently orient both integrated projections by the same degree sign.

## The product map

At $m+5$, support maps isomorphically to ordinary cohomology whenever the puncture vanishes at $m+4,m+5$. After top translation projection, the map is the [ten-operator Čech formula](../../curvature-coupling/third-order/constant-forms/tower/README.md#5-the-map-that-forgets-the-linear-equations). In detail, for a positive representative $c$ and coordinate subset $I$ use the alternating Čech component
$$
 (-1)^{|I|(|I|+1)/2+\sum_{\substack{i\in I\\\text{coordinate indices}}} i}
 \frac{D_{I^c}c}{\prod_{i\in I} f_i},
$$
with increasing operator order, $D_{I^c}$ the product over the complementary subset. The Čech signs cancel the linear differential with the factor $(-1)^{|I|}$ by anticommutation. A common minus in that differential changes the intermediate components by $(-1)^{|I|}$ and fixes both endpoints. The full subset gives the simple pole and the empty subset gives $D_1\cdots D_{10}c$. Naturality of the length filtrations intertwines the quotient bracket with the full integrated differential, including the transferred first form jets above.

## Application to successive bulk equations

In the [strict branch](../uniform.md) fix the initial $J,K,B$ with positive form derivatives and the ten Ward equations, as in the [simultaneous choice](../../curvature-coupling/fourth-order/STRONG.md#application-to-the-primitive). Here $B$ without a length subscript denotes the prescribed third correction. A residual from such coefficients again has positive form and vector derivatives. For a bracket of corrections this follows by varying one slot in each. For a loop the [bivalent source test](../../curvature-coupling/fourth-order/README.md#strict-reduction-and-translations) applies also to an external classical field strength. It can occur only at a bivalent vertex and the polarized three-potential term leaves the field strength times the derivative on an internal flag, transferable along its edge. At zero momentum of that field strength the unmarked composition vanishes, and the heat-marked composition has the same horizontal degree excess. This puts the symbol in each external classical field-strength momentum ideal. As the proof there uses independent ungrounded source blocks, the product of these ideals applies simultaneously. The higher vertices already have the positive derivatives. The ten equations follow from the [Wick identities](../../curvature-coupling/fourth-order/README.md#the-ten-constant-two-form-actions).

Thus every finite strict solution with the initial segment fixed can be matched to one with both derivative conditions and the ten equations from order four on. Indeed the first line of (1) gives injectivity in residual arity and surjectivity in interaction arity. Use the [generator flow](../uniform.md#a-common-tower-of-representatives) to match the difference after adding a closed representative in $S$, retaining higher changes. This uses no uniqueness assumption. Equation (2) then writes each coefficient from order four on as the tenfold product of a positive symbol, uniquely modulo the indicated images.

For the [four successive rows](../filtered.md#the-linear-equations) at $k\ge7$, use this choice of representatives and work at unit cubic coupling. The degree-zero changes start at order $k-3\ge4$. The lifting tests on the residual start at $k$. The maps $L_i$ in that calculation preserve $S$ and act on the quotient in (2) by
$$
 Q_+,\qquad
 \lambda\{J,-\},\qquad
 \lambda^2\{K,-\},\qquad
 u\big(\mathcal O'_2(I)-\{B,-\}\big),
$$
where $Q_+$ is the positive-jet bracket differential. The first equality follows by naturality of the support comparison. For the other three, apply the Wick identities to a single variable input with the remaining inputs fixed. Each $D_i$ passes through the operation up to the graded sign, since all fixed corrections satisfy the equations and the variation at a classical vertex vanishes on the strict contractions. In fact, with the variable argument first, the Wick contraction of $E$ edges has parity $E$ and the action on each later argument vanishes after contraction. Commuting a single $D_i$ to that first argument therefore contributes $(-1)^E$ and commuting the product contributes $(-1)^{10E}=1$. This also sends each single-action image into the sum of such images before projection to invariants. The same source test preserves differentiated fields for an arbitrary positive variable input. Thus applying (2) after these quotient operations equals applying the original operations after (2).

For completeness, the four-row comparison is unchanged by restricting the full equations to $S$. On any window of four consecutive orders, the lower triangular differential $L_0+\cdots+L_3$ squares to zero by the [interior identity](../filtered.md#the-linear-equations) through the three shifts. Filter by order. The quotient of the larger integrated complex by $S$ has zero $L_0$ cohomology in the degrees used, by (1) and the consecutive-degree long exact sequence. To move a sequence of changes in the larger complex to $S$ when its output is in $S$, reduce it modulo $S$. Its earliest term is closed. Subtract the full triangular differential of a primitive of this term in the quotient, lifted arbitrarily. This keeps the output and removes that term modulo $S$. Repeat through the remaining shifts. For a lifted residual whose first term is in $S$, start one order later, so the first term stays fixed. Every ordinary degree in these tests is at least thirteen. This establishes the equivalence for the actual obstruction test with lower changes allowed. If the whole residual quotient is considered, one first chooses a representative of the initial closed residual in $S$ by (1), subtracting a triangular boundary.

## Arithmetic checks

Run `python3 -IB puncture.py | cmp - puncture.log` here. The [exact calculation](puncture.py) checks the linear image dimensions, the normal curvature identity and Bianchi signs on a traceless five-by-five Maurer–Cartan matrix, both degree bounds, the character calculation for $3\le T\le100$ and all 5,120 Čech cancellations. The character argument in (3) holds at arbitrary $T$.
