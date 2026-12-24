# A determinant resolution of the eighth bulk equation

Let $K$ be the [kernel of formal skew trace evaluation](../kernel/) in dimension sixteen, including all products of traces. On integrated positive jets, with $40+h$ derivatives at vector count $h$, the transport and gauge differentials satisfy
$$
                      H^{21}(K,d_X+d_g)=0.
$$
This gives **all** the interior equations at determinant order eight from the [joint solution through seven](../full-seven.md). It also gives a direct test at the first gauge length where pointwise cohomology of the trace kernel can appear. The proof uses the determinant ideal of a Gram matrix, whose homological grading is separate from the determinant order in the wall equation.

## The open paths

Work first at a point without vectors. Let $E$ denote the five-dimensional space of scalar first-derivative symbols. Use ordinary colour before substituting odd positive jets. A product of traces on $q$ skew matrices is a perfect matching of their $2q$ endpoints projected to alternation within each pair. Indeed a cycle gives the ordered trace, reversal giving the sign of the length, and distinct products with these identifications are independent in sufficiently large dimension by [disjoint rotation cycles](../kernel/README.md#the-commuting-part-at-eighteen). Evaluation in dimension sixteen is the corresponding Gram contraction. Its kernel is the projection of the multilinear part of the ideal of seventeen-rowed minors of a generic symmetric matrix. This is the second fundamental theorem for orthogonal invariants, or equivalently the coordinate ring of symmetric matrices of rank at most sixteen.

Use the Józefiak–Pragacz–Weyman minimal resolution of this ideal over the polynomial ring of symmetric entries. For the terms see [Sam, §3.1, (3.1)–(3.2)](https://arxiv.org/abs/1207.3309) with $r=15$ and Weyman, *Cohomology of Vector Bundles and Syzygies*, Theorem 6.3.1(c). For even $s\ge2$ and a partition $\alpha$ of $t$ with at most $s$ parts, the free generator has type
$$
 \lambda=(s+\alpha_1,\ldots,s+\alpha_s,s^{15},\alpha^\top)
$$
and ideal resolution degree $i=\binom{s}{2}-1+t$. Its size is $s(s+15)+2t$. Missing parts of $\alpha$ are zero. We use the resolution of the ideal itself, so its first generators have degree zero.

Take the multilinear part on $2q$ labels and alternate each prescribed pair. Each term is a disjoint union of closed cycles and nonempty paths joining the $|\lambda|$ free generator positions in pairs. The internal edges are the symmetric entries of the polynomial ring. One way to see this is to draw an edge for each skew matrix and join its endpoints to the endpoints paired by the ring monomial. The unpaired ends are precisely the generator positions, with their indicated Young projection. Closed components have length at least two. Taking multidegrees, projecting by finite permutations and substituting jet labels are exact in characteristic zero.

The positive gauge differential replaces a matrix by the ordered product of two matrices, summed over nonempty Taylor splittings. On each path this is the tensor cobar differential, and on each cycle its cyclic version. For the chain map, choose a single ambient label space larger than twice the maximum gauge length at the weight in question. At a skew slot with endpoints $u,v$, introduce two fresh labels $x,y$, multiply by the symmetric entry $(x,y)$, and use the two skew slots $(u,x),(y,v)$. Project, sum over the labelled splittings with the graded signs, and extend linearly. Relabelling and multiplication commute with the resolution differential by equivariance and linearity over the polynomial ring. On a path this just subdivides the corresponding matrix edge. Reversing the matrix recovers the same alternating projection by exchanging the two new odd inputs. Associativity cancels the two subdivisions at a triple. With the usual total complex sign the total degree is $q-i$. First taking the resolution homology recovers $K$ with its actual positive gauge differential.

The resolution differential connects free endpoints, joining paths or closing them into cycles. It never acts on an existing cycle. Filter in descending order by the number of existing cycles when needed. In the component preserving cycle count every such joining is between different paths. We do **not** discard a closed path in the unfiltered complex.

Compute gauge cohomology first. A path of length $k$ contributes $\Lambda^k E$ in derivative weight $k$. Indeed the tensor cobar complex of positive symmetric Taylor labels maps to the exterior algebra by projecting each letter to its first jet. This is the usual Koszul comparison for a polynomial ring, as in the [tensor calculation](../current.md#relative-colour-calculation), and it respects concatenation. Reversal contributes $(-1)^k$ from the skew matrices, together with two equal reversal signs on the odd entries and their exterior product. The latter cancel. For convenience transpose **all endpoint types** by the permutation sign. The reversal at two free ends now acts by $(-1)^{k+1}$. Interchanging two complete pairs of ends has even sign. Thus odd paths have symmetric endpoints, even paths skew endpoints, and the parity of a path as a factor is $k$ modulo two. The [cyclic cohomology](../current.md#relative-colour-calculation) splits a cycle by symmetric Lie degree. Reversal on a symmetrized trace of Lie words acts with sign given by that degree, so only even degrees survive for skew matrices. In five directions this leaves the jets of a closed two-form and of a closed four-form in gauge degrees two and four respectively.

Write $b_2,b_4$ for the numbers of cycles of the two kinds after this calculation and $e$ for the sum of $k-1$ on the paths. Then
$$
                 q-i=8s+1+e+2b_2+4b_4.
$$
Only $s=2$ matters through degree twenty-two. The transposed type is
$$
          (17+\alpha_1,17+\alpha_2,\alpha^\top),
          \qquad i=t,\quad\text{number of paths}=17+t.
$$
All filtrations are finite at fixed derivative weight. The first gauge page gives an upper bound before the joining maps, and taking the first joining map can only lower it.

## Width on five derivative directions

Evaluate the transposed endpoint functor on two even directions $U$ and two odd directions $W$. The required type is in the $(2,2)$ hook. Its leading even and odd types are $(\det U)^{17} S_\alpha U$ and $S_\alpha W$. This computation may be made entirely by tensor permutations. Keep the maximum possible number of even entries in the Young diagram, filling its first two rows with even entries, and transpose the remaining skew entries by the odd sign. Equivalently take vectors killed by the four operations replacing an odd direction by an even one. The [highest-weight comparison](determinant.md#the-two-colour-spaces) gives details.

Call a pair of endpoints even-even, mixed or odd-odd according to the two directions just specified, independently of the parity of the path. The first two rows use $34+t$ endpoints and the tail uses $t$. The number of even-even paths exceeds that of odd-odd paths by seventeen. At most fifteen even-even singletons can occur, since these are exterior variables in $E\otimes\operatorname{Sym}^2 U$. Consequently $e\ge2$, and there is no gauge cohomology of $K$ below nineteen.

Let $\mu$ be a five-direction derivative type occurring before the cycle factors. The mixed singletons are commuting variables on four copies of $E$, so their Schur types have at most four rows by Cauchy. The other singletons give four exterior factors, three even-even and one odd-odd. Each adds at most one box to the fifth row by Pieri. Every longer path can add at most one more. Hence
$$
                         \mu_5\le4+e.
$$
At $e=2$ no odd-odd path can occur, and the bound is $\mu_5\le5$. These are bounds on the full representations, so hold on the subsequent subquotients as well.

In gauge degree twenty-one, without cycles, $e=4$. The only scalar test needed at weight forty has type $(8^5)$. Equality in the bound forces four paths of length two and all others of length one. In particular $t=19$. The [projected differential calculation](determinant.md) gives rank twenty on all twenty remaining candidates. It uses only the joining of two singleton paths to make a doubleton, in the part preserving cycle count. Thus the no-cycle quotient has zero gauge cohomology of this type.

In the subcomplex with at least one cycle, two cycles start at degree twenty-three. Modulo two cycles the resolution is the tensor product of the no-cycle complex and the single-cycle complex. At degree twenty-one the first factor is in degree nineteen and the second is a two-form current. A four-form cycle would require total degree at least twenty-three. Its classes lift uniquely in cohomology to $K$ since the positive-cycle subcomplex begins in cohomology at twenty-one. Their products with the closed current realize the one-cycle classes, by multiplication in the full resolution. It follows by the two exact sequences that every pointwise class of type $(8^5)$ at twenty-one comes from such products. The argument at this point has used no translation on an open path.

## Why integration costs no additional gauge degrees

Let $M$ be any one of the pointwise gauge cohomology spaces of $K$, retaining its derivative grading. It is free over the five total translations. We give the proof since a translation before the endpoint resolution is augmented would have an extra inner action.

On a scalar slot represented by the momentum monomial $p^\beta$ of degree $d\ge1$, the translation $P_i$ multiplies by $p_i$. Give distinct monomials orthogonal norms, with squared norm $(d-1)!\beta!$. The adjoint $K_i$ of $P_i$ acts on degree $d$ by $(d-1)\partial_{p_i}$. This is exactly the scalar jet action of $x^i x^j\partial_j$ fixing the origin, with the coordinate index $j$ contracted. On tensors sum each operator over the slots. They preserve the permutation projections and the formal trace kernel. Translation commutes with $d_g$ there by simultaneous inner invariance. The projective operator commutes with $d_g$ by the Leibniz rule, since it fixes the origin. No divergence condition on this auxiliary test operator is needed. Taking adjoints shows both operators preserve harmonic representatives of gauge cohomology in the finite-dimensional weight spaces.

With $N$ the derivative degree operator and $E_{ij}$ the sum of the matrix units $p_i\partial_{p_j}$, one has
$$
                  [K_j,P_i]=\delta_{ij}N+E_{ij}.
$$
Write $\epsilon_j$ for exterior multiplication and $\iota_i$ for contraction in the translation Koszul complex. For the differential $\sum_i P_i\iota_i$, its Laplacian in exterior degree $l$ is
$$
         \sum_i P_i K_i+lN+\sum_{i,j}E_{ij}\epsilon_j\iota_i .
$$
Here the sums are over the five coordinate directions with their auxiliary orthonormal metric. The last term couples the derivative tensor and an exterior $l$-strip by all cross transpositions. On a strip $\nu/\mu$ it acts by $c(\nu)-c(\mu)+\binom l2$, with $c$ the sum of column minus row over the diagram. It is at least $-4l$. The first term is nonnegative and the derivative degree is at least seventeen. There is no positive Koszul homology. Lifting a homogeneous basis modulo translations gives graded freeness. The same proof applies to each colour cochain space of $K$ before $d_g$.

Tensoring a free translation module with arbitrary spectator slots, with diagonal translations, preserves freeness. Indeed in the free polynomial variables one may shift by the commuting spectator translations. Thus the two filtrations of the translation resolution identify the integrated gauge cohomology with the integrated space of $M$ and the given spectators, including positive vector slots. In particular injections on spectator modules survive this integration.

## The three terms in total degree twenty-one

Filter by vector count after the preceding integration. In degree twenty-one the gauge page has just the following possibilities.

1. **Twenty-one gauge slots.** At weight forty only products of a degree-nineteen class and one current remain by the no-cycle calculation. Move all derivatives of the current onto the other factor. The current belongs to $\Lambda^2 E$, so it raises the fifth row by at most one. The bound is $5+1<8$.
2. **Twenty gauge slots and one vector.** Write the vector as $X^a=\partial_b V^{ba}$ with $V$ an arbitrary skew test potential, and integrate by parts off $V$. This injection is the dual-form Koszul inclusion for the divergence-free vector and remains injective by freeness. The coefficient has derivative degree $42$ and must have type $(\det E)^8\otimes\Lambda^2 E$ by covariance. But its fifth row is at most $4+3=7$.
3. **Nineteen gauge slots and two vectors.** It suffices to kill a $d_X$-closed integrated two-cochain in this gauge cohomology. In the first vector use the same arbitrary skew potential, removing its derivatives by parts. If the second vector has Taylor order $d\le2$, the derivative indices together have degree $43$. They must pair with the two upper potential slots and one upper vector slot after extracting eight determinants. Thus the fifth row must be at least eight. The degree-nineteen bound gives at most $5+d\le7$. The cochain therefore vanishes on insertion of every polynomial divergence-free vector of degree at most two.

For the last step this vanishing propagates to every polynomial field. Indeed on the full polynomial test algebra the contraction and Lie action obey Cartan's formula. If contraction by two fields kills a cocycle, so does contraction by their bracket. The constant, linear and quadratic divergence-free fields generate all polynomial ones. In degree $m$ the divergence kernel in a symmetric power times the defining vector is irreducible under $\mathfrak{sl}_5$ by the one-box rule. Bracketing $x_1^2\partial_2$ with $x_2^m\partial_3$ gives $m x_1^2 x_2^{m-1}\partial_3$, a nonzero element of degree $m+1$. This proves generation by induction.

More explicitly the insertion test is valid on integrated coefficients. Allow polynomial coordinate dependence, with translation acting also on the coordinate polynomial, and substitute the polynomial fields in the cochain identities. The positive integrated complex is a subcomplex of the unrestricted one by the spectator injection. With one arbitrary skew potential left, integration by parts identifies the result with its coefficient at the point, since the potential module is free. Thus zero on all polynomials tests every finite divergence-free Taylor jet of the second vector. This proves vanishing of the original cochain. It completes the gauge-first proof of the stated total vanishing.

## The bulk consequence

Take the wall identity at determinant order eight. Restrict to $\mathfrak{so}_{16}$ and average the reflection. Lift the twenty-input wall cochain to formal traces. As in the [degree-nineteen argument](../kernel/transport.md#consequence-for-the-order-seven-bulk-equation), the error is a total cocycle in $K$, now in degree twenty-one. Subtract the primitive proved above and project to the products of cyclic degree two. The [current comparison](../projection.md#returning-to-the-bulk) solves every bulk equation at this determinant order. This includes the seven-vector component with seven forms. No statement about arbitrary higher-order wall anomalies follows from the lifting step alone.

## One order further

At determinant order nine the [degree-twenty-three kernel also vanishes](nine.md). The calculation uses the [first nonzero point module](nineteen.md), the [degree-twenty bounds](twenty.md), a [quotient by symmetric lowerings](endpoint.md) and [54 frame calculations](frame.md). The cycle factors are included through a Koszul resolution. Thus once the order-eight wall insertion has been removed, the orthogonal trace comparison suffices for the ninth bulk equation.

Run `bash replay.sh` here for the two determinant orders. The point calculations at nineteen and twenty and the original analysis of the symmetric lowerings are by the independent reviewer `mt_orbit_review`.

## The marked eighth-order defect

The [ninth kernel test](nine.md) removes relations on the external gauge arguments. To keep the internal spinor sum, the [Clifford description](clifford.md) gives a second kernel. Its [first family](spin-kernel.md) uses the spinor momentum symbol and its [second family](spin-secondary.md) uses seven additional frame tests. The [formal heat identity](spin-contact.md) and [two filtrations](spin-reduction.md) yield a closed lift of the insertion whose nine-current projection is exact. This proves the [ninth bulk equation through five vectors](fifth.md). The proof needs no solution of the full eighth wall equation.

The [eight-factor test](spin-eight.md) extends the bulk equations through **seven vectors**. The scalar Clifford trace no longer suffices by itself. The [oriented differential-operator hexagon](oriented.md) cancels the Hessian of the fourth trace against the spinor insertion, modulo a total boundary. This step has $(n,h,w,m)=(9,7,8,11)$, where $n$ counts determinants, $h$ vectors, $w$ field strengths and $m$ the auxiliary power. The [seven-factor test](spin-seven.md) solves the physical component $(9,9,7,12)$ by retaining the last singleton sector and the quintuple path. This gives the [sixth-order equation through seven field strengths](../../sixth.md).

Run `bash spin.sh` from this directory for the rank and filtration tests. Use `bash spin.sh --odd` to include the reflection-odd ranks at two primes.

The [three-triple transport calculation](spin-three.md) gives $6099=184+5915$. The [six-factor test](spin-six.md) extends the ninth bulk equation to eleven vectors. The two exterior triples can join through a seventh skew letter. The Pfaffian of the two metric currents turns that letter into a scalar, giving a covariant primitive and a primitive for the change in the projected wheel.

The [reflection-odd calculation at six vectors](odd-six/) and the [remaining Clifford grades](spin-lift.md) remove the cutoff in the two-spinor equation. The [five-current calculation](spin-five-current.md) then gives the ninth bulk equation through **thirteen vectors**. It includes the two different cuts with all spectator four-forms retained. These three calculations are by the independent reviewer `mt_orbit_review`.

## Determinant order ten

In total degree twenty-five the point gauge classes start at nineteen. The [six- and five-vector calculations](vectors/) remove the lowest two entries after integration. At six vectors the commuting quadratic fields give $33192-489-32703=0$. The [four-plane reduction](skew4/) proves the spatial bounds needed to remove the four- and three-vector entries. Run the extra tests with
~~~sh
(cd vectors && bash replay.sh | cmp - replay.log)
~~~
The six-current calculation is by the independent reviewer `mt_orbit_review` and the vector and four-plane calculations are by `mt_scale_review`.

The [two-pole test](higher/low.md) and [rectangular nilradical](higher/kostant.md) exclude all no-cycle terms in the two-vector insertion. In the [resolution with a second copy of the traces](higher/cycles.md) one may move all derivatives off one cycle even for an extension class. This eliminates the remaining products in the scalar and one-vector calculations and all terms with two vectors. The [mixed joining](higher/coupled.md) removes both one-vector rows. The [scalar endpoint calculation](higher/scalar.md) removes all excesses $\ell\ge18$ before integration. The [simultaneous comparison of both odd operators](pair.md) gives [translation on the open-path resolution](higher/translation.md). After integration the three remaining columns fit in an exterior square on eight directions. The [nine resulting systems](higher/integrated.md) remove the scalar no-cycle integral. Thus the full integrated trace kernel has zero cohomology in degree twenty-five. The nilradical and cycle constructions were independently checked by `mt_scale_review`.

## Determinant orders eleven and twelve

At eleven the [degree-twenty-seven calculation](eleven-gluing.md) removes the kernel error through nine vectors in the [joint insertion](../eleven-nine.md). For the two-spinor part of the next equation, [the Clifford calculation](spin-eleven/) by `mt_five_review` takes a degree-twenty-seven kernel error closed through eight to a primitive through seven. It includes the [first three-row term](spin-eleven/third.md) and the [cost-one scalar](spin-eleven/creation.md). This step presupposes the indicated closed lift.

At twelve the [degree-twenty-nine comparison](twelve/) by `mt_five_review` takes a closed kernel error through eight to a primitive through seven. It includes 54 transport positions. The last rectangular test has
$$
               351+4520+131+203+32+1=5238
$$
with the last direction detected by the [creation map](twelve/creation.md). At twelve this comparison still requires a closed formal lift of the joint insertion and the calculation of its projected class.
