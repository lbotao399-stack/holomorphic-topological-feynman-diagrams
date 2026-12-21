# Heat faces at finite separation

Use [the separated Gaussian and weights (1)–(3)](separated.md). In the folded graph let $N$ be the number of bulk sites, $L$ the number of probes, $E$ the number of edges, $h=E-N$ and $j=L-1$. With $r$ exterior inputs, trivalence gives
$$
 N=2h+r-1-j,\qquad E+j=3h+r-1.
$$
Use the $E$ positive edge times followed by the $j$ positive gaps in later-left order. There is no quotient by dilation here.

## One-input sign

For $r=1$ put the last probe time at zero and take its ghost component. All preceding probes have the time mask. Put the external ghost at a bulk flag. The free letter is separate. As in [the path orientation](../../sugra-11d-qme/curvature-coupling/fourth-order/planar-bracket/path-heat.md#heat-numerator-and-orientation), a mask is the list of form directions at a flag. If it has parity $d$, the coefficient has parity $1-d$. At a bulk vertex the three disjoint masks fill the ordered directions $t,\bar z,\bar w$.

Let $v$ count vertices with three odd masks. There are $N+2v+j=2(h+v)$ odd masks, paired across the edges. Compare the Wick coefficient sign with the geometric wedge evaluation. For an inversion of two flags the parity difference is one plus the two mask parities. The ones give the ordinary flag permutation $P$, from probes then bulk flags to edge pairs then the input. The remaining contributions are the positions of the odd masks in the two lists, numbering from one.

| Contribution | Exponent modulo two |
|---|---|
| Edge pairs with two odd masks | $h+v$ |
| Probe positions | $\binom L2$ |
| Bulk positions and moving coefficients in front of forms locally | $N(L+1)+3\binom N2+v$ |
| Placing probe columns after bulk columns | $Nj$ |

For the third row, the local move at one triple has exponent $\sum_{i<k\ \text{flags}} d_i(1-d_k)$. Adding its position weights leaves the first position of the triple plus one if all three masks are odd. Thus the table gives $h+\binom L2+\binom N2$.

Equivalently insert $dt$ at the external bulk slot and use time components for all probes. The last column for a probe time can be replaced by common time translation, since the other time columns span the difference. The edge forms kill that column and the final exterior $dt$ gives one. For this calculation the four rows in the table change by $1,L,0,N$, respectively, using the new count $v$ in both occurrences. Their total change is even because $L+N=2h+1$. Integrating the common time with the external test extracts its integral. Passing from preceding probe times to successive gaps has determinant one.

Use one missing-direction column per edge followed by the bulk incidence columns and then the probe variations. The [projection onto cycle rows](../../sugra-11d-qme/curvature-coupling/fourth-order/planar-bracket/interval_four.md#folded-kernel-including-time-order) gives $\chi(-1)^{NE+\binom h2}$, where $\chi=\det[D,R]$ for incidence $D$ and completion $CR=1_h$. Indeed moving $3N$ incidence columns to the front costs $3NE$, projecting the three copies gives $\chi^3$, and grouping the remaining triples by coordinate costs $3\binom h2$.

The $j$ gaps supply $j$ real columns. The remaining $h-j$ real entries supply the negative of the mean part in the [affine Gaussian](../../sugra-11d-qme/curvature-coupling/fourth-order/planar-bracket/interval_all.md#the-common-form), since a time column there gives $-dM\,M^{-1}\beta/2$. Each Wick pair removes two such signs. For the Wilson expansion relative to one free insertion the sign is $(-1)^j$. The exponent beyond $P\chi$ is therefore
$$
 h+\binom L2+\binom N2+NE+\binom h2+h-j+j
 \equiv \binom h2+hj+j+h \pmod2.
$$
The $2h$ missing barred directions give $4^{2h}$ in the [heat convention](kernels.md#normalization-and-a-single-vertex). The scalar normalization, including the Gaussian real factor, is
$$
 \frac{4^{N-E+2h}\hbar^h}{(4\pi)^{5h/2}}
 =\frac{\epsilon_1^h}{(4\pi)^{h/2}},
 \qquad \epsilon_1=\frac{\hbar}{4\pi^2}.
$$
This proves (1). The two-input weight used for Stokes is chosen to give the [ordered two-ghost weight](ordered.md) on the outer face.

## Finite and infinite faces

Order the lengths $\sqrt{t_e}$, the gaps and one fixed unit together. Use successive smaller-over-larger ratios on each side of the unit. Each sector compactifies to a cube. Equality faces cancel between sectors. A ratio tending to zero gives either a short prefix or a long suffix.

For the [minimum spanning tree frame](../../sugra-11d-qme/curvature-coupling/fourth-order/planar-bracket/interval_faces.md#absolute-convergence-on-the-chambers), write $x_i$ for the length of chord $i$. Divide the fundamental rows of $C\operatorname{diag}(\sqrt t)$ by their chord lengths. The resulting matrix has an identity chord block and signed monomials in the ratios elsewhere. Its Gram matrix $G$ has uniformly bounded eigenvalues above and away from zero. The homogeneous source currents extend smoothly by the spanning-tree formula. The real affine equation has a consecutive signed sum of positive gaps on each nonzero right side before division. Its Gaussian kills every pole in those ratios as in the one-line argument.

For the spatial shift a further estimate is needed. For $x_i\le x_l$,
$$
 G_{il},\ (G^{-1})_{il}\quad\text{are divisible by }x_i/x_l
 \quad\text{in smooth functions of the ratios}.
$$
For $G$ every common tree edge has length at most $x_i$. For the inverse, expand the cofactor. Each monomial contains a path of indices from $i$ to $l$. It crosses every intervening ratio at least once. The determinant in the denominator is bounded below by one. The transposed bound holds for $x_l\le x_i$.

Consequently each summand of the shifted current before multiplication by $C^{\mathsf T}/4$,
$$
 \frac{(G^{-1})_{il}}{x_i x_l}(\beta_{\bar w})_l ,
$$
is a smooth function times $(\beta_{\bar w})_l/x_l^2$ in either order. If the latter numerator is zero it contributes nothing. Otherwise at small $x_l$ the spatial Gaussian is bounded by $\exp(-c|(\beta_w)_l|^2/x_l^2)$ for a sector constant $c>0$. Every inverse ratio from differentiating $1/x_l$ is at most $1/x_l$ when $x_l\le1$. For $x_l\ge1$ the reciprocal is already a monomial. This proves smooth extension of the weighted products including all current differentials. The harmonic source exponential at any fixed polynomial order has smooth coefficients. It follows that the pulled-back forms have absolutely integrable coefficients after Gaussian moments, including at corners.

For $r=2$ the degree is $3h$ on a space of dimension $3h+1$. Apply Stokes to the closed form. In both types of limit below, fold all probes to the same incidence root, retaining their prescribed differences on the right sides of the affine equations. Choose the first cycle rows in the shorter edges and complete by lifted rows of the contracted graph. This is possible by extending a spanning forest. A path of shorter edges between probes separated by a longer time gap forces exponential suppression in the real Gaussian. Thus such paths can only join probes in a single run of shorter gaps.

## Short edges and gaps

Scale the short lengths and gaps by $\varepsilon$ with the other variables fixed. A short path between two different positions is suppressed by the spatial Gaussian too. Every unsuppressed short cycle therefore has zero spatial right side. Divide the short real equations by $\varepsilon$ and the short voltage equations by $\varepsilon^2$. The limiting real fiber splits as an ordered product. The outer currents solve the contracted problem with the fixed positions. The inner currents then solve the coincident problem with the incident outer currents as additional inputs. Cross differentials of the latter are killed by the complete outer holomorphic blocks, as in the [single-line factorization](../../sugra-11d-qme/curvature-coupling/fourth-order/planar-bracket/interval_faces.md#one-small-scale). The probe exponential collects at the contracted position by conservation.

If a short run contains probes from several positions, group its probes by connectivity through short edges. Time translation of any one group leaves every short affine difference unchanged. The outer factors are independent of all short gaps at the face. Thus there is a horizontal relative translation in addition to dilation whenever there are short edges. If there are only short gaps, all their directions are horizontal. A nonzero mixed-position face can therefore only be a lone tie, which gives the commutator of letters in different tensor factors and vanishes. This also covers interleaved orders.

Otherwise glue each short run to one line site. Different nontrivial components have independent dilations, so a nonzero face has just one. With $n$ inner cycles it needs $3n+1$ short variables. For an internal collapse this gives $2n+2$ bulk vertices and four remaining flags. Its real Pfaffian requires even $n$. With inner edges and vertices first the outward sign is minus, and the weight relative to the outer diagram is, apart from this common minus,
$$
 (-\epsilon_1)^n(-1)^{n/2}(4\pi)^{-n/2}.
$$
The remaining incidence and flag signs are those of the [bulk curvature](ordered.md#three-ghosts), whose sum is zero.

For a collapse on a line let $k$ be its gap count. Put $m=h-n$, $s=j-k$ and let $t$ be the number of preceding outer sites. Then
$$
 N_{\rm in}=2n+1-k,\qquad N_{\rm out}=2m-s,\qquad E_{\rm out}=3m-s .
$$
There are $k+1+3N_{\rm in}-2(3n+1-k)=2$ free flags. This includes the pure gap. Use inner edges, vertices and cycles first. In addition to the two flag and incidence signs and $(-\epsilon_1)^h$, the sign exponent is
$$
 \begin{aligned}
 &\binom h2+hj+1+nm+k(E_{\rm out}+t)+nN_{\rm out}+N_{\rm in}(s-t)\\
 &\qquad\equiv\binom n2+nk+\binom m2+ms+1+s+t\pmod2 .
 \end{aligned}
$$
The $1$ is the outward sign at zero. The next four terms move the two holomorphic blocks apart, collect the inner gaps, pass the inner completion across the outer incidence and place the inner bulk flags by their probes. The inner sign is exactly the ordered two-ghost sign, independently of the other data of the inner graph. The two free flags can be labelled ghosts or contracted with the outer graph. The sum thus vanishes in the original algebra of that line.

## Long edges and gaps

Scale the long lengths and gaps by $\lambda$ and leave all other variables fixed. At $\lambda=\infty$ only the long variables are projectivized. A finite path between probes in different finite runs is suppressed. In contrast to the short face, a finite path **within** a run can join different positions. Fold each such run, keeping every prescribed difference there.

Put the finite rows first. Divide the long real equations by $\lambda$ and the long voltage equations by $\lambda^2$. In the limit the real matrix and the right sides in the real and $w$ systems are
$$
 \begin{pmatrix}
 C_{\rm in}\operatorname{diag}(\sqrt{t_{\rm in}})&0\\
 0&C_{\rm out}\operatorname{diag}(\sqrt{t_{\rm out}})
 \end{pmatrix},
 \qquad
 \binom{\beta_{\rm in}}{\beta_{\rm out}},\qquad
 \frac14\binom{(\beta_{\bar w})_{\rm in}}0.
$$
Here the outer variables are the positive ratios in the long block. The outer currents again satisfy conservation on the contracted graph. This time their voltage equations are the **coincident** equations. The finite currents solve (2) of [the separated calculation](separated.md) with their incident outer currents as additional inputs. The complete outer chord differentials again kill all the cross differentials. Thus the factors for the finite components include their full spatial exponentials (3) evaluated on these inputs. No spatial exponential remains on the outer graph. This follows directly by partitioning the probes in (3), including the single probes with an exterior or a long flag.

An internal finite component with an edge has its own horizontal dilation, so it cannot contribute to top degree. For each finite run touching the line, include all finite edges reaching it. Its $n$ cycles and $k$ gaps require $3n$ finite variables, since the whole finite domain survives. Hence
$$
 E_{\rm in}=3n-k,\qquad N_{\rm in}=2n-k,\qquad
 k+1+3N_{\rm in}-2E_{\rm in}=1 .
$$
This is exactly a **one-input** operation. For $n=k=0$ it is a free translated letter. In particular the finite components can be nontrivial at several sites. Their gaps are independently integrated and all sites of one run precede all sites of the next. This gives the ordered product in the tensor product algebra. Sorting within the finite variables, including their position relative to the fixed unit, tiles the product of their orthants once. Sorting the long variables tiles the outer projective domain once.

For the sign remove one finite block first. Keep $m,s,t$ as above, counting the rest of the graph before any other finite substitutions have been removed. Now $N_{\rm out}=2m+1-s$ and $E_{\rm out}=3m+1-s$. The positive long radial column passes $3n$ finite columns. With the other permutations as at zero the sign is
$$
 \begin{aligned}
 &\binom h2+hj+n+nm+k(E_{\rm out}+t)+nN_{\rm out}+N_{\rm in}(s-t)\\
 &\qquad\equiv\binom n2+nk+k+\binom m2+ms\pmod2 .
 \end{aligned}
$$
The first three terms on the right are precisely the one-input sign. The two-input sign remains for the rest. Repeat for every finite block, moving the same radial column past each block once. When $h=0$ the single long variable is either the edge at the bulk cubic or the gap between two free sites. These give respectively the negative bulk bracket and the commutator, with the same signs as in [the coincident calculation](ordered.md).

## Substitution and symmetry

Mark the edge and gap set of a face in the ordered graph. Cut each contracted component at its open flags. Retain the labels of those flags and the order of the probes. Substitution is inverse to this cutting, also when two of the cut flags are paired in the outer graph. Changes of the auxiliary order of cut flags change the two permutation signs together. The kernel of the action of a marked graph automorphism on the outer graph is the product of the inner flag-preserving automorphism groups. Its image is the stabilizer of the tuple of labelled substitutions. Summing over the orbit of that tuple therefore gives the product of the symmetry divisors. This accounts both for equivalent choices of the marked set and for the interchange of indistinguishable flags. There is no factorial for the number of finite sites or for shuffling probes on different lines.

Thus the entire boundary at infinity is (1) of [the ordered relation](ordered.md), moved to one side, with the separated one-input operation substituted into each letter. All other faces sum to zero. The identity holds before choosing a representation of the line algebras.
