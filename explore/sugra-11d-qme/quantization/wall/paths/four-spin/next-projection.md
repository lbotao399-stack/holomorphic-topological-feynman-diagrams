# Eleven metric factors with a four-spinor source

Use the [three defect equations](../../eleven.md#reduction-through-six-vectors). Write $B$ for the part of the first contact taking two spinors to zero, $G$ for its four-to-two part and $\pi_{11}$ for exactly eleven cyclic Lie-degree-two factors. Use the following representatives of the ninth defect.

* Use the [closed pair](../../eleven.md#a-closed-pair-in-all-grades-at-nine), with the [lower removals](../lower-nine/) and the [six single marks](multi-five.md). Thus $P$ starts at six vectors and contains a fourth trace in each term. The two-spinor part $Z$ starts at five. Use the undifferentiated exterior representatives after metric completion also at six and seven vectors.
* The [four-spinor term](four-vectors.md) starts at four vectors. At four it consists of undifferentiated first-jet marks with arbitrary current jets and products of two of the bilinears $[Q,F^3]_4,[Q,F^5]_6$ with arbitrary derivatives on the **whole** bilinears, in the notation of [the bracket calculation](five-source.md). At five use the [metric completion](five-vectors.md) $C_D$ of $Z(5)$. Use paired contractions, retaining the original spinor Hessian placements. For products of the bilinears the direct contraction uses the scalar spin trace, the crossed contraction the open Clifford product. Use the [paired lift](free.md#ordinary-paired-lifts) on other undifferentiated marks, keeping their current arguments separate.
* The [source construction](source.md) gives both paired identities through six with the actual evaluation in the indicated quotient. Only these identities are needed from the [six-vector representative](six-residue.md).

For these representatives the formal insertion at eleven can be chosen with exact $\pi_{11}$ through five vectors, allowing a closed change of the order-ten bulk input. The argument uses the two-spinor equation **with** its source. No primitive of the coefficient of the single triple at five vectors is assumed.

## Pure part of the tenth defect

Write $V=T^{[0]}(P,Z)$, $S=T^{[2]}(P,Z)+G(C)$ and $J_0,J_2$ for the two formal tenth coefficients. The [comparison](../../eleven.md#the-two-spinor-comparison-and-the-missing-term) gives
$$
 dJ_0=-V\quad(h\le7),\qquad
 d_S J_2=-\beta J_0-S\quad(h\le5)\pmod{f\ge7}.
$$
Here $h$ counts vectors, $2m$ is Clifford degree, $l$ is relative spinor order and $f=m-l$. The [second derivative identity](../second-contact.md) and $BG(C)=0$ imply formal closure of
$$
             T^{[0]}(J_0,J_2)+T_2^{[0]}(P,Z)
$$
through five. The [correction at six vectors](../spin-ten/endpoint.md) preserves the projection through five as a cochain. We calculate the latter directly.

Through seven vectors, $V$ has at most nine cycles and every term with nine has an intact fourth trace. Indeed the first tree on $P$ adds at most two and the skew loop at most one, starting with at most seven. The metric completion of $P$ retains the fourth trace. Its spinor matrix has no Clifford ends, so at most two cycles can be added to the at most six remaining ones. For the remaining undifferentiated paths at $h\ge5$, with $b$ triples, $c$ quintuples, $s$ metric currents and $r$ fourth traces,
$$
  2(s+r)+b+c=20-h-2b-4c-2r\le13.
$$
For such a path term to reach nine cycles one needs equality and five new gauge actions. This means the triple and six two-forms at five vectors. Its pairing with one more first jet gives an actual fourth trace and the other four first jets pair to two additional metric currents, by the [circle formula](README.md#the-first-spinor-loop). At five vectors the nine-cycle part of $V$ therefore consists entirely of one fourth trace with eight metric currents, including the tree. Also $V$ is zero below five.

All the purely metric projections of $J_0$ with at least nine cycles are closed through seven. Use the [free-current comparison](../../projection.md#returning-to-the-bulk) to take representatives in $D$. At degree twenty-four these have $h+2s=24$ with $h\le6$, so their vector differential is known without a cutoff. Remove them by the [closed bulk change](../../full-seven.md#a-closed-change-of-the-bulk-input) at determinant ten, including the inverse gravitational shift. The common power is $t^{21}$, with $t$ the auxiliary parameter. Indeed the [two possible nine-cycle sources](next-projection-review.log) have a fourth trace, so the pure metric terms have zero differential. For $j=9,10,11,12$ metric factors in $J_0$ the last possible vector count is $24-2j$ and the last outgoing equation is at $25-2j\le7$. Replacing $i$ of the $j$ currents by the gravitational term gives vector count $24-2j+2i$, form count $j-i$ and power $21-j+i$. Terms beyond six vectors are above power twelve and each is separately transport closed. Complete the changed metric terms also on spinors. Include any induced changes at eleven before solving the one- and three-vector bulk equations. The formal boundaries used here change the spinor partner by $\beta$ on their pure primitives and change the contact by a boundary.

Through four vectors replace the other components with at least nine cycles by the two-current representatives, since $dJ_0=0$ through four. Here $2s+4r=24-h$. At $h=0$ the [Darboux test](../spin-nine/contact.md#pure-currents) for $r=1,2,3$ gives maxima $0,4,3$ against $9,8,7$. At $h=2,r=1,s=9$ the [integrated contraction](../marked-scaling.md#integrated-assertion) applies with base weight at least $100-10>0$. At $h\ge5$ a nonmetric cycle among nine requires at least twenty skew letters, unavailable. The remaining nine-cycle terms have $(h,s,r)=(2,7,2),(4,8,1)$. A tree preserves a fourth trace and the skew loop cannot reach eleven cycles. Thus $\pi_{11}T^{[0]}(J_0,0)=0$ in these representatives.

## The ordered two-spinor quotient

For $a$ old cycles put
$$
                    R=2a+m,\qquad L=R+l.
$$
The [trace bound](../spin-contact.md#projection-to-nine-degree-two-factors) kills $R\le16$ under $\pi_{11}B$, even with arbitrary spinor derivatives. Work modulo $L<17$, $f\ge7$ and terms with an intact cyclic Lie-degree-four factor. These are differential subspaces. In contrast, $R\le16$ is used only as a bound on the contact and as a subspace stable under point transport. The bracket substitution on a pure term with $a$ cycles has $L=2a-1$ after moving derivatives off the whole bracket, or is zero. Thus only the last pure term $(4,8,1)$ can contribute modulo these exclusions. Its bracket is one undifferentiated exterior triple with eight $D$'s.

For the moment order the spinors and integrate all derivatives off the first. The second spinor and all skew arguments are ordinary jets at a point. Use $E_q$ for their formal, skew-equivariant coefficient space at $q$ positive skew arguments, in the preceding quotient and further modulo the subcomplex of undifferentiated exterior triples, quintuples and current jets with no singleton. Include the scalar spinor matrix in this last subcomplex for the ordered calculation. The gauge differential $d_g^{\rm spin}$ on $E_q$ is a point map. It commutes with point transport. Indeed the undifferentiated variation cancels by covariance, and a spatially constant transport drops out of the integral by zero divergence. The upper derivative indices of an operator transform by the inverse jet action on its arguments. All total jet orders can be bounded above, since nonlinear transport lowers input derivative order in a cochain and the gauge map preserves total order.

In degree twenty-five at $4\le h\le6$ the subcomplex just removed has only
$$
    h=4:\quad \text{one triple and eight } D,\qquad
    h=5:\quad \text{scalar matrix and nine }D.
$$
Indeed $q=23-h=2s+3b+5c$ and $q-L=2b+4c$. Its $\pi_{11}B$ is zero. The triple would have to pair with a single additional gauge action, giving a symmetric fourth trace. The undifferentiated scalar vanishes under skew transpose. Hence the projected contact is well-defined on these quotient terms. Apply negative formal transpose projection when returning to the spinor pair. It commutes with both differentials, preserves the symbol cutoffs and leaves the Hessian unchanged.

The source components $S(4),S(5)$ define classes in $E_{19},E_{18}$. They obey
$$
   d_g^{\rm spin} S(4)=0,\qquad
   d_X S(4)+d_g^{\rm spin} S(5)=0
$$
there, since $d_S S=-\beta V$ and the only relevant part of $\beta V(5)$ is again a single triple and eight currents.

## Parts of the source

Separate from $S(5)$ the first hexagon on each of the two marks at $r=0$ together with the four-to-two contraction of its metric completion. Denote this operation with its original signs by $S_Z$. Regard the coefficient $K_Z$ of a mark as an independent multilinear differential operator on $s$ closed two-forms, with output a two-form for $s=6$ or a scalar for $s=5$. Assign it vector count five and ordinary operator transport, as in the [sourced doubleton calculation](../coupled-nine/secondary.md#independent-differential-operators). Write $S_Z(0)$ for its value without explicit vector arguments.

All of $S(5)-S_Z(0)$ belongs to $R\le16$ in $E_{18}$. In $E_{19}$ the term $S(4)$ belongs to the sum of $R\le16$ and the span of $G_0$ on undifferentiated first-jet marks, where the subscript means five gauge actions.

* For a product of two differentiated bilinears without a fourth trace there are at most four old metric currents. A crossed contraction uses the two skew matrices of the bilinears and at most five new actions. In an open Clifford product each nonempty cycle costs at least two such matrices and each remaining path at least one. Thus $R\le8+2+5=15$. If the internal pair is in the same bilinear, at most three new cycles and one path remain, giving the same bound. Derivatives change none of these counts. With an undifferentiated mark one explicit transport in the circle is zero.
* The tree on $Z(5)$ at four vectors is already a single triple with eight currents or invisible. A tree on $P(6)$ or its quadratic completion retains a fourth trace. A spinor contraction on a metric completion with $r>0$ also retains one.
* For the two-spinor hexagon on $Z(5)$ with $r>0$ one must cut every fourth trace. With two skew flags at the mark the skew loop adds at most one cycle and the residual matrix has $m\le1$. With one spinor flag there one must cut a unique fourth trace, leaving at most four metric currents. The remaining segment is a single skew matrix propagated by commutators to the other external spinor vertex. The old path is another matrix, and there are at most four further actions. Thus $R\le8+2+4$. With two internal spinor flags the fourth trace is untouched.

Let $H$ denote the span of $G_0$ just used, including also the undifferentiated two-bracket marks of [the explicit variations](five-source.md#the-two-explicit-variations). Use arbitrary spatial coefficient tensors and current jets, retaining the original pair exchange symmetry and Hessian weights. This space is killed by $d_g^{\rm spin}$ and is stable under point transport. All explicit skew letters in the circle are first jets, as are the undifferentiated open marks. The Jacobian acts naturally on them and the volume, and higher jets act only on the current factors.

Moreover $\pi_{11} B H=0$ through two additional vectors. With no extra vector the two equal odd hexagons cancel upon exchanging contracted pairs. With one, the circle vanishes. With two there are exactly twenty-two skew arguments, so only metric pairs can occur. The old closed traces are untouched. Each of the five new first jets of $G_0$ must pair against a first jet, possibly an old open singleton. Each such pair yields the same alternating spatial two-form $D$, up to a constant. For a numerical two-form all five slots of the first volume then lie in its support, of dimension at most four. Their alternation is zero. This polynomial identity on the two-form entries also holds for the even ghost coefficients. It includes the case of the interleaved brackets in a symmetric trace.

## The two special loops

First prescribe ordinary operator transport on $K_Z$. In the auxiliary complex through total vector count six, including the assigned count five, the two properties needed are
$$
          d_S S_Z=F_Z(K_Z)\in H\quad\text{in the ordered quotient},
                     \qquad \pi_{11}B S_Z=0 .
$$
Here $F_Z$ is defined with its actual sign by the first equality. It is a natural differential operator on the coefficient fields. It has no explicit vector argument.

Indeed apply the [first-loop argument](../coupled-nine/secondary.md#the-differential-of-the-first-loop) without the compensating four-spinor doubleton. The first variation on the metric currents is cancelled by $C_D$. The remaining four-spinor variation at the mark is the two-bracket term in [the explicit variations](five-source.md#the-two-explicit-variations). Before applying the first contact the two integrated variations are
$$
     -6\,\partial\omega\wedge[Q,Q,F,F]_4
               \quad\text{or}\quad
     \tfrac52\,\partial\omega\wedge[Q,Q,F,F,F,F]_6,
$$
with $\omega$ the value of the operator on the metric currents. Its contraction is $G_0$ on that mark. The exterior derivative acts on the entire value. The variation commutes with ordinary transport by naturality of the exterior derivative and the first-jet action. One explicit transport in this contraction vanishes by the circle formula. Terms with two explicit vectors start at seven. The Jacobi contraction vanishes in the needed grades by the [two crossings](jacobi.md#contraction-with-the-jacobi-tensor). The operator-transport tree correction has the original path with up to two additional metric currents, and the pure-loop bracket has only a possible triple with eight currents, as in the first-loop argument. They vanish in $E_q$. For the quintuple even the maximal pure-loop count is $5+3=8$.

For the second equality use the [second pure contact argument](../coupled-nine/secondary.md#the-second-pure-contact). The metric completion contributes zero by interchange of pairs. The direct second operation on the spinor mark needs a theta. With a bivalent mark it gives at most $s+4\le10$ traces. Cutting a skew slot of the path at a trivalent mark can split at most one of the three spin traces in the [two-arm test](../theta-contact.md#the-two-spinor-arms), giving at most $s+3+1\le10$. A cut on a two-form leaves at most five spectators. The same estimates apply to the coefficient variation with $K_Z$ fixed, because it retains the path and all metric arguments. The pure first loop has at most nine cycles, with a fourth trace at nine. Its further tree or skew loop cannot contribute. The [second derivative identity](../second-contact.md) therefore gives zero on the projected composition. These arguments also apply to the scalar coefficient of the quintuple, with one fewer current. Neither argument requires a four-spinor transport primitive.

## Independent operators for the ordered equation

In $E_{19}$ take the point representation
$$
       M_4=H+\big(\{R\le16\}\cap\ker d_g^{\rm spin}\big).
$$
In $E_{18}$ take $M_5=\{R\le16\}\cap(d_g^{\rm spin})^{-1}M_4$. The inequalities denote the spans of the indicated monomials in the quotient. Both are invariant under the action of origin-fixing vectors by the point properties above. Use large enough finite jet bounds, increasing the bound on $M_4$ if needed to accommodate $F_Z$.

In the actual equation $S(4)$ belongs to $M_4$. Moreover $S(5)-S_Z(0)$ belongs to $M_5$, since its gauge derivative is the negative of the transport of $S(4)$ and the additional term $F_Z$. This uses the actual ordered equation, including all derivatives from eliminating the first spinor. No splitting of a differential on the four-spinor input is required.

Introduce free fields $K_4,K_5$ in these coefficient representations and give them assigned vector counts four and five. An element acts by evaluating its ordered operator on the two spinors and the skew arguments. Denote this evaluation by $I$. Use the covariant differential $\nabla$ of the operator, so the coefficient term of $d_S I(K_i)$ is $I(\nabla K_i)$. Let $A K_5$ be the gauge term of $d_S I(K_5)$, with its total sign, under the same identification. Prescribe in addition to ordinary transport
$$
           \nabla K_Z=0,\qquad \nabla K_5=0,\qquad
           \nabla K_4=-A K_5-F_Z(K_Z).
$$
The right side lies in $M_4$. In reading $F_Z$ as an operator coefficient, put every gauge argument, including every argument of a metric current, in the operator. Its coefficients then depend only on $K_Z$ and its spatial derivatives. Likewise $A$ is the gauge map on the operator slots, with no gauge field left in the coefficient. These prescriptions therefore define a differential on the independent coefficient jets. The two maps on the right intertwine ordinary transport and the extra differential vanishes on their arguments. In particular the square vanishes before substituting actual fields. Work linearly in the independent fields. The total auxiliary source
$$
                     I(K_4)+I(K_5)+S_Z
$$
is closed in the ordered quotient through six vectors. Evaluation of an operator in a quotient is taken there. For an ordinary cochain lift choose linear-equivariant representatives at each homogeneous derivative weight. The projected contact of the source is zero by the preceding tests. Substitution of $S(4), S(5)-S_Z(0)$ and the actual two operators in $Z(5)$ intertwines the differential through five. A discrepancy on a field of assigned count five starts at six, including on its spatial derivatives.

## A primitive whose contact is a boundary

The ordered quotient has zero cohomology here in total degree twenty-five. First omit the $f$ cutoff. The [singleton contraction](../spin-reduction.md#removing-the-spinor-derivatives) identifies the two-spinor complex with the undifferentiated singleton-free subcomplex, including scalar matrices for an ordered pair. It works with free coefficient jets and all assigned counts since the extra coefficient differential is triangular in the labels. Thus the further quotient by this subcomplex is acyclic.

To reimpose the cutoff, it suffices by the exact sequence to have zero cohomology in degree twenty-six of $f\ge7$ with $L\ge17$ and no intact fourth trace. Take the gauge page first at fixed spinor order. With $x$ singletons, $b$ triples, $c$ quintuples and $s$ two-forms, the support satisfies
$$
    q=x+3b+5c+2s=24-h\le20,\quad m=x+b+c,\quad
    x\le5,\quad l\le m-7.
$$
Hence $b+c\ge2$ and
$$
            L\le q+x-b-3c-7\le q-4\le16 .
$$
The removed singleton-free subcomplex has no term here either. This proves the assertion even without a parity restriction. Take a primitive $J_*$ and project to negative formal transpose. The discrepancy in the source consists of the excluded terms and the undifferentiated subcomplex, all invisible to $\pi_{11}B$. The [first contact identity](../spin-contact.md) gives
$$
                       d\,\pi_{11} B J_*=0
$$
through six. The contact varies the spinor pair alone and commutes with the coefficient differential with the graded signs. The same identity holds with free coefficient jets by the product rule.

This projected cocycle is exact through five. Integrate off the free coefficient field and take the [cyclic gauge calculation](../../current.md#relative-colour-calculation). Eleven Lie-degree-two factors give precisely eleven free metric currents in gauge degree twenty-two. For a field of assigned count $i$ the remaining explicit vector degree is $27-22-i=5-i$, equal to zero or one. The outgoing tests are retained through six. Filter first by the field labels to retain ordinary transport and then by the finite jet orders defining the operator representations. The associated terms have only the linear action on their operator indices, including any linear subquotient specifying $M_4,M_5$.

For $K_4,K_5$ every spatial index of the ordered operator coefficient is upper, dual to a derivative on a scalar input. Its weight cancels those derivatives in $I(K_i)$. The additional loop supplies five derivatives, giving determinant one after vector outputs are removed. For $K_Z$ the original independent mark has net weight five. The two loops give determinant three in all, as in the [operator point test](../coupled-nine/secondary.md#a-determinant-three-point-calculation). Its lower coefficient indices form at most one exterior column. These counts may be used separately on the associated terms, with the volume converting the two conventions in $F_Z$.

The [rank-four contraction](../marked-scaling.md#point-assertion) now applies. The base weight for determinant $N$ with $v$ vertical ghosts and $u,b$ vertical upper and lower operator indices is $10(N+v+u-b)$. This is at least ten for the ordered operators and twenty for $K_Z$. The complement has codimension three and the coefficient terms are free over the constant two-form variables before projection. Thus both point groups vanish. Lift the resulting primitive through the finite filtrations and substitute the actual operators. This proves
$$
     S=d_S J_*+Q_*\quad\text{modulo the three exclusions},\qquad
                   [\pi_{11}B J_*]=0\qquad(h\le5),
$$
where $Q_*$ has only the possible triple with eight currents at four vectors. The previously removed scalar matrix is zero after transpose.

## The remaining tenth pair

Replace $J_2$ by $J_2+J_*$. Its equation has only a source in the undifferentiated triple at four vectors, modulo the three exclusions. Lifting away the $f$ cutoff, the remaining error lies in $f\ge7$ modulo low $L$ and intact fourth traces. The error is closed through five, because the differential of the remaining source still has $f=1$ and its image modulo $f\ge7$ vanishes.

At total degree twenty-five the gauge page at fixed spinor order now has $q=23-h$ and $m-l$ odd. Use the [width test](../spin-reduction.md#the-two-filtrations) with exponent ten. The [count](next-projection.py) at $f\ge7,L\ge17$ gives
$$
\begin{array}{c|rrrrrr}
 h&m&l&x&b&c&s\\\hline
 0&7&0&4&3&0&5\\
 0&7&0&5&1&1&5\\
 0&7&0&5&2&0&6\\
 1&8&1&5&3&0&4\\
 2&7&0&5&2&0&5
\end{array}
$$
The only additional numerical possibility before the width test has $h=0,m=9,l=2,x=5,b=4,s=3$. Its four horizontal strips cannot make up the missing fifth-row width. In every retained row the point contraction at determinant ten works with at most five exterior factors, treating the spinor momentum as a summand of a tensor power of covectors. The outgoing test through three is present. Remove the error by a primitive in $f\ge7$, invisible to $B$.

Now the ordinary [singleton comparison with source](../spin-reduction.md#removing-the-spinor-derivatives) leaves precisely
$$
             (h,b,c,s)=(1,0,1,8),(1,1,0,9),(3,1,0,8).
$$
Both one-vector terms are transport closed and removable by the same point contraction with one exterior factor. The three-vector term can contribute to eleven cycles only by pairing its triple with a single additional matrix, giving a symmetric fourth trace. Thus its projection vanishes regardless of the four-vector source.

Finally the [direct second contact](../theta-contact.md#the-projected-order-eight-representatives) through five cannot consume four spinors. On $P$ the trees and one-loop forests preserve a fourth trace and the theta has too many vectors. On $Z$ the only theta marks to test are the single paths at five. The preceding bound with $s\le6$ holds also with a fourth trace: if a trivalent skew flag is needed to cut it, at most four metric spectators and one remaining skew segment occur. This cannot reach eleven. Consequently
$$
    \left[\pi_{11}\big(T^{[0]}(J_0,J_2)+T_2^{[0]}(P,Z)\big)\right]=0
                       \quad\text{through five vectors}.
$$
Every boundary used on the spinor pair changes the projected contact by a boundary. After the closed change at ten, use the [joint lift and trace comparison](../../eleven.md#closing-the-joint-insertion) for the changed tenth pair. Its five-vector correction has zero projection, so the same exactness holds for the closed lift.

Run both the symbol calculation and the independent review counts.
~~~sh
python3 -IB next-projection.py | cmp - next-projection.log
python3 -IB next-projection-review.py | cmp - next-projection-review.log
~~~
