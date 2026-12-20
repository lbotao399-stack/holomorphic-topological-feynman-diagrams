# Simultaneous derivative conditions in the relative problem

Use the [fourth-order equation](README.md) at unit cubic coupling, the strict fields of $E=E(5|10)$, and the linear fields $\mathfrak h=\mathfrak{sl}_5$. The following argument is about the relative complex. Let $S$ consist of special-linear invariant integrated symbols with vector Taylor orders at least two, form Taylor orders at least one and all ten constant-form equations $D_f C=0$. Orders on a form count derivatives after extracting $F=\partial\gamma$. Take total derivatives in the same positive jets. For odd $T=2k-3\ge3$ the five-translation comparison gives
$$
 H^d(E,\mathfrak h)_{5T}\cong H^{d-5}(S)_{5T+10}
 \qquad (d\le T+13).
$$
In particular, at orders three and four this applies in degrees $14,15,16$ and $16,17,18$ respectively. It also gives
$$
 H^{11}(E,\mathfrak h)_{25}=0.
$$

Thus the calibrated nine-input primitive **can** be taken with all of these conditions simultaneously. At the fourth order a relative boundary admits an eleven-input primitive with all the same conditions. An absolute boundary need not be a relative boundary. The distinction in degree seventeen is the image of $[\operatorname{tr}\Omega^2]H^{13}(E,\mathfrak h)_{25}$ for the curvature of the linear projection, by the [linear-field transgressions](README.md#relative-and-absolute-obstructions) and the degree-eleven vanishing below.

## The two filtrations

Write $\tau$ for the five translation letters, $f$ for the ten constant form letters, and call $X_j$ for $j\ge2$ and $F_j$ for $j\ge1$ the positive jets. Filter ordinary relative cochains by at least $m$ positive jets. The linear vector letters are omitted. At fixed $m$ the differential consists of translation transport on positive jets, the linear $f$ action on them, and
$$
 \tfrac12(f\wedge f)^{\sharp i}\partial_{\tau^i}
$$
in the source coordinate frame. The fixed-length part squares to zero even before taking invariants, since the curvature of projection to the linear fields contains a positive jet in both terms $\tau X_2$ and $*(f\wedge F_1)$. The other terms raise $m$ by one. They are the positive bracket and the transport $-\tau^i F_{1,i}$ differentiating the coefficient in $f$. Here $F_{1,i}$ is the first form derivative in coordinate direction $i$. These filtrations are finite in each ordinary degree and principal weight.

First take translation transport by filtering at fixed length by constant-form degree. On the positive slots it is the total-momentum Koszul differential with the exterior degrees reversed. Only the row with five translations survives in our weights. For $m\ge5$ this is the [momentum lemma](../third-order/uniqueness/README.md#a-momentum-vanishing-lemma). Here are the extra details for $m\le4$.

Use the polynomial degree in momenta including one for each positive form to express it in potential coefficients. Each of the two slot modules is truncated at degree two. In positive Koszul homological degree $i$, counting the Koszul labels with internal degree one, the total internal degree of homology is at most $2m+i$. For zero slots the assertion is immediate. For a new untruncated vector, the embedding into exterior degree two by wedging with its momentum and the remaining exterior powers give four successive shifts to the constant module of that momentum. This replaces $i$ by $i+4$ on the previous slots, and increases internal degree by four, from the four momentum multiplications. In particular, a vector homology class of total internal degree $l$ is represented on the previous slots in degree $l+4$. For an untruncated form the sequences
$$
 0\to F\to P^5\xrightarrow{p} (p)\to0,\qquad
 0\to (p)\to P\to\mathbb C\to0
$$
with $P$ the single momentum ring increase homology index by two and internal degree by one. Indeed a free slot kills positive homology, by changing its momentum to total momentum. For either truncation the removed quotient has constant subquotients in degrees zero and one only. Its homology in degree $i+1$ has internal degree at most $2(m-1)+i+1+1$. The long exact sequence proves the bound. Thus the polynomial degree without exterior labels is at most $2m$. If there are $w$ positive forms, positive principal weight is at most $4m-2m-w\le8$. Constant forms and translations can only decrease it. This excludes positive homological degree at every $5T\ge15$.

Let $A_{\rm rel}$ be the integrated invariant symbols on $X_{j\ge2},F_{j\ge0}$, allowing constant forms. Taking the ordered five-translation coefficient modulo total derivatives is a filtered comparison with $A_{\rm rel}$, decreasing degree by five and increasing weight by ten. In fact the top transport at fixed $m$ gives the quotient by total momentum on positive slots with spectator $f$. This is also the associated graded of the integrated quotient. Filter the total-derivative Koszul resolution by $m$. Transport of $f$ raises $m$ and the leading homology is confined to the top row just proved. The same conclusion holds in each exterior degree needed here because the total-derivative Koszul calculation keeps total nontranslation count fixed. Equivalently the projection kills the lower rows and identifies the two top quotients on the first transport page.

The induced integrated differential is that of the strict invariant symbols, up to the common minus from the five ordered odd letters. Contributions from four translations are total derivatives. On invariant symbols, the linear fields act trivially and the translation term integrates to zero by divergence. At fixed $m$ this leaves the polynomial complex with differential $D_f$, now linear in the variable $f$. In constant-form degree zero its kernel is exactly $S$. If such a kernel element has integrated length $m$, its differential has at least $m+1$ positive jets, hence is entirely positive, and its next leading $D_f$ vanishes by the square-zero identity. Thus $S$ is a subcomplex with the induced integrated differential. In computing it one must also integrate by parts any leading term $f D_i H^i$, replacing it by $-F_{1,i}H^i$. Simply setting $f=0$ before this reduction need not induce the differential.

## Localization below the diagonal

Consider the fixed-$m$ differential on the ordinary relative complex. The diagonal in ordinary degree $d$ is $m=d-5$. We will exclude the terms at $m<d-5$. Before passing to invariants its fixed-length complex is free over polynomial functions of $f$ with the differential just given, linear over that ring. At the origin its supported complex uses the all-negative Laurent row in Čech degree ten. With $s$ translations and Laurent degree $-10-b$, $b\ge0$, total degree is
$$
 m+s-b\le m+5.
$$
Hence for $d>m+5$ restriction to the puncture is an isomorphism, even if the whole relative complex is not acyclic on the puncture. Work with sheaves in auxiliary degree ordinary degree plus principal weight and then take the indicated scaling character. At fixed auxiliary degree and $m$ the positive orders are bounded. The six possible translation degrees give bounded filtrations. Linear invariants can be taken after the equivariant cohomology calculation by reductivity.

Here we give the cochain version of the [fixed-length orbit calculation](../third-order/uniqueness/orbit.md). Away from the decomposable cone, contraction by $(f\wedge f)^\sharp/2$ on translations is acyclic. At a nonzero decomposable $f=dp\wedge dq$, split the covectors into its plane $P$ and a three-dimensional complement $N$. In a moving frame the three independent normal quadrics cut out this orbit, and taking the translation contraction first kills the corresponding three exterior letters. Projection to the orbit with the normal translations set to zero is a local quasi-isomorphism. Filter by positive principal cost. At fixed auxiliary degree this cost is the auxiliary degree minus $m$ plus the number of translations. The quadratic contraction, $f$ action and transport increase cost by zero, one and two respectively. Thus the first step is the ordinary regular Koszul calculation, leaving the two planar exterior letters. The next differential, the action of $f$ on positive slots, leaves the duals of
* positive planar Hamiltonian fields, with Hamiltonian polynomial degree at least three,
* first normal form derivatives mapped to $\mathfrak{sl}(N)\oplus U$ by $F_1\mapsto *(f\wedge F_1)$, where $U=\operatorname{Hom}(N,P)$ is the shear radical.

These are the [single-slot calculation](../third-order/uniqueness/orbit.md) with positive cutoffs. Taking planar representatives and linear lifts of the normal fields is stable under the two planar translations because derivatives into discarded orders are zero. Restriction to them computes the remaining differential, planar transport. In a moving frame the local calculation therefore gives complexes constant over the orbit after the regular Koszul projection. In particular the degree-zero section of a homology sheaf is detected by its reduced fiber calculation. The shear action on planar classes is trivial since its corrections are normal fields of order at least two and are exact. On normal letters the test action sends the traceless block into the shear block. At the top translation coefficient these actions give the actual module, up to the exterior line. At lower coefficients one can use the filtration by remaining translation degree.

Let $n$ be planar length, $r$ the total Hamiltonian polynomial degree minus $2n$, $u,c$ the numbers of shear and traceless normal letters, so $m=n+u+c$. Write $2-j$ for the number of planar translations and $a'$ for the degree of shear cohomology, which computes invariant sheaf cohomology on the homogeneous orbit. The auxiliary degree and compensated character give
$$
 m+2r+u+c-(2-j)+a'=d+5T,\qquad
 3(r-2+j)+u+a'=6T .
$$
Indeed compensated weights are $5/2$ per planar weight unit, $-5/2$ per translation, $5/6$ per shear letter and $5/6$ per shear cochain on this primal complex. The traceless block has compensated weight zero. Indeed let $h_t$ scale $P,N$ by $t^{1/2},t^{-1/3}$ respectively. Compose the principal action on cochains with the left action of $h_t^{-1}$. This evaluates on arguments transformed by the principal scale and $h_t$, fixing $f$. The exterior shear variables pull back by $\operatorname{Ad}(h_t)$, giving the indicated positive sign. The last sign also follows by dualizing the chain calculation in orbit.md and using complementary exterior powers.

Put $d=T+11+e$, $\ell=d-4-m\ge2$, $a=6-a'$ and $D=7+e-2\ell-n-j$. Then
$$
 a=3D-2u,\qquad r=2T+D-u-j=T-\ell+c-2j .
$$
Here $0\le a\le6$. By duality for the six-dimensional abelian shear radical, the normal multiplicity can be computed on the **test** module at degree $a$, with the exterior determinant trivial on the special-linear Levi factors. In particular it is precisely the [trace-removal problem](../third-order/uniqueness/weight25/). These equations keep the exterior determinant shift in the character through $a=6-a'$.

For $e\le2$ one has $0\le D\le5-n-j$ and $r\ge2T-D/2-j>1$. Planar transport at $n=0,1$ requires $r=0,1$, respectively, from the two-variable ideal of cubics and its linear relations. At $n\ge2$ the same ideal has two-slot momentum depth two, hence $j=0$. It follows that $2\le n\le5$.

At $n=2$ one has $u\le4$ and $r\ge2T-1$. At total polynomial degree $r+4>6$ the balanced planar module is a subrepresentation of $\operatorname{Sym}^{r+4}P^*$. To see this, multiply the two cubic ideals after eliminating the second momentum. If $z_i=p^{3-i}q^i$ and $z_j$ are their cubic generators, every exchange
$$
 z_i\otimes z_j-z_{i+1}\otimes z_{j-1}
$$
for $i<3,j>0$ is killed by both $p$ and $q$, by the linear relations in each slot. Modulo the exchanges the seven degree-six generators satisfy the consecutive relations of the sixth power of the maximal ideal. Thus the multiplication kernel has degree six only. The largest possible planar highest weight in the normal factor is $u+\min(a,6-a)\le7$, strictly smaller than $r+4\ge9$.

## Short normal calculation

For $n\ge3$ only $D=0,1,2$ remain. The following table uses the [Kostant branching rule](../third-order/uniqueness/weight25/#stabilizer-cohomology-by-trace-removal).

| $D$ | $(u,a)$ | Normal scalar on $SL(N)$ |
|---|---|---|
| 0 | $(0,0)$ | zero |
| 1 | $(0,3),(1,1)$ | zero |
| 2 | $(1,4),(2,2),(3,0)$ | zero |
| 2 | $(0,6)$ | invariant polynomials on the traceless block |

For clarity, the branching for the space with trace uses $\lambda=(\lambda_1,\lambda_2,\lambda_3,0,0)$ of size $u+c$ with nonincreasing entries. Select $i<j$ with $i+j-3=a$ and $\lambda_i+\lambda_j=u$. For the complementary triple $k_1<k_2<k_3$ require the three entries
$$
 \lambda_{k_1}+3-k_1-\lambda_1,\qquad
 \lambda_{k_2}+4-k_2-\lambda_2,\qquad
 \lambda_{k_3}+5-k_3-\lambda_3
$$
to agree. The trace-free multiplicity is bounded by the sum of the two full multiplicities at $(u,c,a)$ and $(u-1,c,a-1)$, by the trace exact sequence.

For $(0,0)$ only the zero partition could pass, while $u+c=T+D+\ell>0$. For $(0,3)$ the pair $(1,5)$ forces the zero partition and $(2,4)$ gives complementary differences $2,1,0$. For $(1,1)$ the pair $(1,3)$ forces size at most three, below the required size, also in the preceding term of the trace sequence. For $(1,4)$ the pair $(2,5)$ gives first difference two and second at most one, and $(3,4)$ gives first two and last minus one. For $(2,2)$ the pair $(1,4)$ forces size at most six, below $T+4$, while $(2,3)$ gives first difference two and second nonpositive. Finally $(3,0)$ forces size at most four. These checks also cover the preceding terms. At $(0,6)$ the primal shear degree is zero. The remaining normal polynomials only use the traceless block and are shear-invariant. Conjugation invariants are generated by the quadratic and cubic traces, as seen on the dense set of diagonalizable matrices.

The last row requires $n=3,e=2,\ell=2$ and
$$
 m=T+7,\qquad c=T+4,\qquad r=2T+2,\qquad a'=0 .
$$
In particular for every $d\le T+12$ there is no off-diagonal entry. At $d=T+13$ every surviving off-diagonal class is detected by the fiber at $dp\wedge dq$ in this last row. Indeed the only contributing sheaf cohomology degree is zero, so the edge map to invariant sections is injective. Evaluation at one orbit point detects such sections. The lower translation entries contribute no invariants at this degree. The local restriction calculation identifies the surviving coefficient with a balanced planar one.

## Signed elimination of the last row

Evaluate the relative jets with $f=dp\wedge dq$, the normal translations zero, the other vector jets planar Hamiltonian, and $F_1$ a linear closed two-form using only normal coordinates and normal covectors. Put all higher form jets to zero. This is a map of the filtered complexes to the planar relative complex with the normal matrix coefficients as spectators. In fact $\tau^i F_{1,i}=0$, $F_1\wedge F_1=0$, the mixed constant and linear form wedge gives a discarded linear field, and planar fields preserve both forms. The operation increasing positive length by one is exactly the positive planar bracket on the planar translation quotient. This evaluation works on ordinary polynomial representatives. No bracket on a localization of the full linear-field quotient is assumed.

For three planar momenta summing to zero write $[ij]$ for their alternating area. The invariant at $r=2T+2$ is a multiple of
$$
 [12]^h,\qquad h=T+4 .
$$
Indeed the three cubic ideals inject into unrestricted balanced polynomials by the two-slot depth on the other factors. The planar invariants on two independent momenta are generated by their determinant. The required degree is $r+6=2h$ and $h$ is odd, giving alternating symmetry. A lift with cubic or higher degree in every slot is $[12]^{h-4}[23]^2[31]^2$, alternated if needed.

For four Hamiltonian exponentials the differential is
$$
 -[12][34]^h+[13][24]^h-[14][23]^h
 -[23][14]^h+[24][13]^h-[34][12]^h.
$$
Each pair bracket contributes its area with the Chevalley–Eilenberg position sign and first-slot insertion. The merged Hamiltonian momentum is minus the sum of the complementary pair, giving the indicated second area. The restriction to positive Taylor orders gives the same expression on balanced waves. The linear vector terms vanish by special-linear invariance of the lift. A translation term differentiates the remaining product, whose momentum is opposite to that of the translation slot and hence killed by its Hamiltonian polarization. The replay also removes every monomial of degree below three in either input of the fused pair before evaluation.

At the four ordered covectors $(1,0),(0,1),(1,2),(-2,-3)$ the answer is
$$
 4\cdot 2^h-3^h-5 <0 .
$$
At $T=3,5$ the values are $-1680,-17640$. Since the independent normal invariant polynomials are spectators, the differential is injective on the entire exceptional source. The filtered map to the planar complex proves injectivity already at the first positive-length differential.

In the positive-length filtration the diagonal at $d$ is the space $S^{d-5}$ at the stated weight, and its first differential is the integrated differential on $S$. A later differential leaving the diagonal would have negative constant-form count. The incoming sources below degree $T+13$ have all been excluded. This proves the comparison in the opening display.

## Degree eleven at weight twenty-five

Here $T=5,d=11$. The diagonal $m=6$ also has zero fixed-length cohomology. For the puncture take $\ell=1$, so $D=-n-j$. The sole possibility $n=j=u=0$ is incompatible with $r=10$. It remains to bound supported cohomology. At the top degree $m+5$ its all-negative Laurent row gives the [endpoint quotient](../third-order/uniqueness/positive.md). At $m=6$ the positive momentum depth already suffices for the five-translation calculation. From the [Euler calculation](../third-order/uniqueness/weight25/rows.log) the alternating sum with positive sign at $b=0$ is $2$. The stabilizer calculation at positive $b$ gives
$$
 (0,0,0,1,17,22,4).
$$
The same calculation applies at length six. The two possible positive residual translation degrees are excluded by $r=5+b-2j+c$, and $b\le7$ follows from $a\le6$. Restriction at every positive $b$ is an isomorphism by the [support bound](../third-order/uniqueness/orbit.md). Higher sheaf differentials within positive $b$ cancel in the alternating sum, and those from zero into $b=1$ can only lower the endpoint bound. Consequently
$$
 0\le\dim H^{11}_{\{f=0\},m=6}\le 2-1+17-22+4=0 .
$$
The support exact sequence and the off-diagonal vanishing prove the degree-eleven assertion.

## Application to the primitive

At arity ten the graph and $\{J,K\}$ are in $S$. Their individual constant-form insertion zeros follow from the field-strength derivative test, and for linear vectors use the [subdivision identity](subdivision.md) or the [five-shape sum](../../collaboration/current_complex/mixed_integration/README.md#the-complete-five-shape-sum-on-one-linear-vector-field), together with the [differentiated Euler derivatives](../third-order/constant-forms/ward.md#2-why-these-equations-imply-the-full-primitive-equation) of $J,K$. To obtain one simultaneous representative from these tests, away from the all-zero momenta eliminate one nonzero slot. In that chart the eliminated slot is a vector bundle and its truncation is immaterial. Each other slot with vanishing momentum uses an independent momentum block. In these blocks the separate cutoffs impose their tensor product, by exactness over the ground field and then localization. The balanced tensor of the truncated modules has depth at least $10-5=5$ at the origin by the momentum bound, so these sections extend uniquely. Indeed before balancing, the external tensor product has depth at least ten at the origin. The five total momenta form a regular sequence and reduce the depth by five. Depth at least two gives both injectivity and surjectivity of restriction away from that point. This works in every length at least seven. The ten equations follow by commuting constant-form insertion with the closed differential.

By the [degree calculation](../third-order/uniqueness/ambiguity.md) the relative and absolute degree-fifteen groups at weight fifteen agree by inclusion. Hence the calibrated right side of the equation for $QB$ is zero also in relative cohomology. The comparison above gives $B\in S$ with the required equation. Both comparisons use the same five-translation coefficient, so exactly this inclusion tests the integrated class in the absolute complex. The componentwise powers restoring the cubic coupling in the [third-order comparison](../third-order/comparison.md) preserve all derivative orders and all these equations. This does not compute a separate cohomology group at zero coupling.

## Replay

Run from this directory.

```sh
python3 -IB strong.py | cmp - strong.log
```

The script uses the established trace branching and Euler receipt. It checks both weight equations, the off-diagonal bounds for odd $T$ from three through thirty-one, the signed planar polarization with the positive slot projections, and the length-six bound. The proof above covers all odd $T\ge3$.

Independent derivation by Codex `bulk_four`, edited and replayed with the graph calculation.
