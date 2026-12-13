# Quantum meson differential, conjugation and first possible kernel

This is an internal check of the [quantum brane construction](../../explore/twisted-holography-N4/finiteN_k2/quantum-brane/README.md). The inputs are the absolute holomorphic fan with its one-insertion identities and the [classical comparison at fixed letter number](../../explore/twisted-holography-N4/finiteN_k2/determinant-sector/general-flavour-endpoint/recovered_comparison.md#10-exact-onset-all-degree-boundary-case-and-physical-range). The calculations below establish descent and the quantum comparison using those inputs. They do not identify the extension uniquely from invariant boundary data.

## Absolute input and signs

Use Taylor coefficients $X_{p,q,S}$ of the odd matrix superfield with its three odd variables in increasing order to the left of each coefficient. The bare ghost is $c=X_{0,0,\varnothing}$, and $b$ below means $X_{0,0,\{1,2,3\}}$. In particular the component rescalings by $ig$ in the [superfield and derivative formulas](../../sources/LLC_main.tex#L4771) have been made. On a product of physical coefficients the classical differential is the odd derivation specified by $Q_0 C=C^2$.

The [one-insertion identity](../../sources/LLC_main.tex#L2744) applies to a holomorphic polynomial with free matrix indices. The contraction argument uses linearity in this insertion, independently of invariance. Each interaction-only tree term vanishes by the Lie Jacobi identity. In a loop, after imposing the odd-coordinate deltas on any spanning tree there is a remaining delta on two equal odd triples, hence zero. No interaction takes an odd-coordinate derivative. Thus the identity gives $Q^2=0$ for the absolute operation. Restricting at the outset to physical invariant cochains would lose an assumption essential for this construction.

Here is the normalization check. Let $\epsilon(S,S^c)$ be the sign of merging the two sorted subsets. In the [repository Taylor convention](../../explore/twisted-holography-N4/finiteN_k2/threshold-quantum/su2lib.py#L359) the sign of a spoke is
$$
 \epsilon(S,S^c)(-1)^{(1+|S|)(3-|S|)}.
$$
This is the opposite of the displayed component derivative in the source after expressing it on the $X$ letters. For $S=\varnothing,\{1\},\{1,2\},\{1,2,3\}$ the respective signs are $-,+,-,+$ here and $+,-,+,-$ there. The factor $(-1)^{n+1}$ from $n+1$ spokes combines with the [source coefficient](../../sources/LLC_main.tex#L213). In trace-orthonormal generators, the $i^{n+1}$ belongs to the nested matrix commutators. The resulting scalar is $-1/[2(32\pi^2)^n]$ in the source derivative units. Dividing by the $n$th power of the first one gives $(-2)^{n-1}$. Any common rescaling of both spinor derivatives contributes a geometric factor, which cancels in this ratio.

A positive fan differentiates both outputs. Its terms consuming $c$ can only consume it once, since that spoke already uses three odd coordinates. The remaining derivatives in such terms act only on jets of $b$ and the products supplied are two positive jets of the ghost. Thus the operators $F^A$ multiplying the left derivatives $\partial_{c^A}$ are even, independent of endpoints, and commute with one another. We write $q$ for the ghost-independent part without these derivatives and $L_A$ for the action $X\mapsto[t_A,X]$ on physical letters. This gives
$$
 Q=(c^2)^A\partial_{c^A}+c^A L_A+q+F^A\partial_{c^A}.
$$

## A conjugation on every absolute word

The odd endpoints are $\psi,\bar\psi$ and the even endpoints are $u,\bar u$. Use the [original auxiliary Laplacian](../../code/holography/bg_complex_k.py) $\Delta=\sum_r(\partial_{\bar\psi_r}\partial_{u_r}+\partial_{\bar u_r}\partial_{\psi_r})$. For each matrix generator $t_A$ take
$$
 J_A=\sum_r(\bar u_r t_A\psi_r-\bar\psi_r t_Au_r).
$$
We use the same letter for multiplication by this polynomial. The two scalar contractions in $\Delta J_A$ cancel. The graded commutator $[\Delta,J_A]$ acts by $-t_A$ on both columns and by right multiplication by $t_A$ on both rows. This follows by differentiating each endpoint once, including the minus sign when an odd derivative crosses $J_A$. Denote the opposite endpoint action by $L_A^{\rm aux}$. If $[t_A,t_B]=f_{AB}{}^C t_C$, then
$$
 [\Delta,J_A]=-L_A^{\rm aux},\qquad
 [L_A^{\rm aux},J_B]=-f_{AB}{}^C J_C.
$$
In particular the second sign follows from $-t_A t_B+t_B t_A$ between the endpoints.

Multiply by $U=\exp(c^A J_A)$, a finite polynomial at every matrix rank. The exponent is even. The first and second commutators of $Q+\Delta$ with this exponent, always putting the exponent on the right, are
$$
 (c^2)^A J_A+F^AJ_A+c^A L_A^{\rm aux},\qquad
 -c^Ac^Bf_{AB}{}^CJ_C .
$$
All further commutators vanish. Half the second expression cancels the first ghost-square term exactly. Hence
$$
 U^{-1}(Q+\Delta)U
 =Q+\Delta+c^A L_A^{\rm aux}+J_A F^A.
$$
Since the two original odd differentials act on independent variables, their sum squares to zero. In the displayed conjugate the subspace of ghost-independent joint invariants is stable. Indeed the only ghost multiplication there is the joint color derivation, and the remaining terms are equivariant by contraction of dual indices. The resulting differential is $D=q+\Delta+J_A F^A$. This proof also fixes the sign of the first-order correction tested by the [earlier auxiliary contact](../../explore/twisted-holography-N4/quantum_bulk_effects/branes/AUXILIARY_GAUGE_TERM.md).

## Free chains, relative relations and stabilization

The calculation at matrix rank $d$ implies the identities on the free trace and meson algebra with symbolic empty trace. Polarize every letter and each occurrence of an endpoint separately. A contraction then corresponds to a matching of row and column indices. Assign distinct indices to all matched pairs. For $d$ at least their number, the selected matrix-entry monomial identifies the matching. Specializing repeated labels takes signed permutation orbits with precisely the graded cyclic and product relations. Equivalently one can recover the specialization by averaging the polarization in characteristic zero. The remaining coefficients are polynomials in $d$ from empty traces. Vanishing at every sufficiently large $d$ proves their vanishing identically. This reasoning precedes specialization at the character rank $N$ and precedes the empty-mode quotient.

For an empty one- or two-antifield generator $\beta$, the commutator $[D,\beta]$ is $[\Delta,\beta]$, since no physical derivative hits $\beta$ and the new multiplier graded-commutes with it. The commutator includes its scalar contraction. Thus on a diagonal one-antifield generator it includes $N$, exactly the character shift. The relative relations are generated linearly by the images of multiplication by these $\beta$ and the images of $[\Delta,\beta]$. Applying $D$ to the first type gives a sum of both types, while $[D,[\Delta,\beta]]=0$ on joint invariants follows from $D^2=0$. Therefore the quotient is stable. The integral over all odd endpoints after setting the antifields to zero kills $J_A F^A$ by its antifield and kills $\Delta$ by odd differentiation. Its action on the physical terms gives precisely the physical differential $q$.

For a new flavour let $m=\bar\psi\psi$ and $R=\bar u u$ in that flavour. Write $J_A^{\rm new}$ for its contribution. The defect of multiplying by $m^N$ in the corrected differential is
$$
 m^N J_A^{\rm new}F^A v
 =[\Delta,R]\bigl(m^N\bar\psi t_A\psi F^A v\bigr)
 -N m^{N-1}(\bar u\psi-\bar\psi u)\bar\psi t_A\psi F^A v .
$$
At $N=0$ omit the second term. The first is an empty action, the second consists of removed empty products. The formula follows from $[\Delta,R] (\bar\psi t_A\psi)=J_A^{\rm new}$ and the absence of new endpoints in $F^A v$. It proves chain compatibility in coinvariants. The defect can be nonzero before quotienting.

## Quantum comparison and the threshold lift

Let $w_i$ count occurrences of the $i$th odd coordinate and $p_1,p_2$ the total derivative bidegree. Order $n$ in either positive correction lowers each $w_i$ by $n$ and raises each $p_j$ by $n$. The consumed constant ghost in $F^A$ has zero weight. A sector taken together with these shifts has fixed level $2\sum_i w_i+3(p_1+p_2)$. Use the increasing filtration by $\sum_i w_i$. It is finite, and on the associated graded the comparison map is the classical one. Each relative charge space is finite at fixed level since nonempty words have bounded length, all one- and two-antifield mesons have nonempty words, and the total two-odd-endpoint meson count differs from the two-antifield count by $kN$.

If the maximum possible physical length is strictly less than $(k+1)(N+k+1)$, the classical result therefore gives the quantum quasi-isomorphism over $\mathbb Q[\hbar]$ and also after specializing $\hbar$. The Berezin map is surjective already on chains. A trace representative of a physical cochain can be multiplied by the product of all $k$ diagonal empty mesons to their $N$th powers and divided by $(N!)^k$. It follows that its kernel complex is acyclic in this range. A specified physical cocycle has a lift with exactly that integral, since the differential of an arbitrary preimage can be removed by a primitive in this kernel. Starting with a prescribed classical lift, corrections can be made in the kernel successively at each new weight. Each residual is classically closed by the square-zero identity. No infinite sum is needed because the odd-coordinate count decreases.

For the [rank-two quantum threshold representative](../../explore/twisted-holography-N4/finiteN_k2/threshold-quantum/REPORT.md) the five charges have $w_i=4-r$ and $p_j=r$, $0\le r\le4$. Their lengths are at most $12-r$. At $k=2$ the bound is $15$, and it increases thereafter. The lift therefore terminates through order four for every $k\ge2$, with the prescribed four boundary coefficients. Its leading cohomology class survives since a positive-order term cannot produce its zero derivative degree. This argument does not settle a one-flavour lift.

## The sharp physical level

Put $L=(k+1)(N+k+1)$ and write $V_\lambda$ for the symmetric-group representation of the rectangle in [the auxiliary onset formula](../../explore/twisted-holography-N4/finiteN_k2/determinant-sector/general-flavour-endpoint/recovered_comparison.md#10-exact-onset-all-degree-boundary-case-and-physical-range). In its tensor square one may transpose both rectangles since the two sign characters cancel. Use $\lambda=((N+k+1)^{k+1})$ for this reason.

At level $2L$ the cohomology of the **kernel complex** of Berezin integration is
$$
 W=\bigl(V_\lambda\otimes V_\lambda\otimes
 (\mathbb C^3)^{\otimes L}\bigr)^{S_L}
 \quad\text{in ghost degree } 1-(k+1)^2.
$$
Indeed, at maximum length $L$ the only possible letters are the three undifferentiated scalar coefficients. Both $Q_0$ and the positive fans vanish on this sector, as do the operators $F^A$. This gives a subcomplex. The quotient of the kernel complex by this top-length part is acyclic. First filter by odd-coordinate count as above, then at each classical weight filter by length, with $Q_0$ increasing it and $\Delta$ preserving it. Each remaining auxiliary comparison below $L$ is an isomorphism on cohomology. Chain surjectivity holds separately at each length, hence all these kernel pieces are acyclic. The asserted formula follows by taking the signed letter substitutions on the top part, here with only even letters.

A connecting map from physical cohomology can still kill part of $W$ on passage to the kernel **on cohomology**. Its top contribution must have no derivatives, since lower odd-coordinate count has acyclic kernel. The incoming ghost degree is $-(k+1)^2$, and a derivative-free word at level $2L$ has ghost degree its length minus $L$. Hence the required length is $L-(k+1)^2=(k+1)N$, and no individual odd-coordinate count can exceed this. All summands of $W$ of highest weight $\nu$ with $\nu_1>(k+1)N$ therefore survive. The highest weight survives by charge and its full representation by determinant-one flavour symmetry. In particular the symmetric power of degree $L$ occurs once by the self-duality of $V_\lambda$. This proves that **the first physical level of a nonzero quantum kernel is exactly $2L$**.

If $k\ge2N$, even the total count $L$ exceeds three times the possible incoming length, so all of $W$ survives. At $k=2N-1$ with $N>0$ the incoming words would consist solely of $b$. A classically closed polynomial in $b$ has differential zero along every traceless matrix direction. Indeed $Q_0 b$ is the sum of scalar–fermion commutators, and their coefficients span the traceless matrices. Hence the polynomial only depends on $\operatorname{tr} b$. Such polynomials lift freely, since a central spoke vanishes in each commutator contraction and the trace of a commutator is zero. Subtracting these lifts leaves only lower odd-coordinate count. All of $W$ survives here too.

For the two rank-two controls in the receipt, evaluate the multiplicity of a partition $\nu$ of length at most three as
$$
 \sum_{\pi\vdash L}\frac{\chi_\lambda(\pi)^2\chi_\nu(\pi)}
 {\prod_j j^{m_j}m_j!},
$$
where $m_j$ is the number of parts $j$ in $\pi$ and $\chi$ is the permutation character of the indicated irreducible representation. The script extracts the characters by multiplying the power sums of the parts by the Vandermonde determinant in three variables and taking the coefficient of the shape shifted by $(2,1,0)$. A separate sum with $3^{\sum_jm_j}$ in place of $\chi_\nu$ checks the total dimension.

| $N$ | $k$ | Level | $\dim W$ | Guaranteed by the bound | Highest weights still requiring an incoming check by this argument |
|---:|---:|---:|---:|---:|---|
| 2 | 1 | 16 | 126 | 105 | $(4,4,0),(4,2,2)$ |
| 2 | 2 | 30 | 2288 | 2267 | two $(6,6,3)$ and one $(5,5,5)$ |

## Independent finite-rank checks

Run `python -B 2026-12-13-quantum-brane.py` here. The [program](2026-12-13-quantum-brane.py) uses matrix units and their transposes in the trace pairing. It imports no repository differential. It evaluates odd spoke derivatives by replacing each selected slot in its original position with the complementary ordered odd product, then moves the remaining odd coordinates through the physical and auxiliary variables. For one-loop input jets it assigns each displacement to either output and integrates the resulting powers over the unit triangle directly. At two loops all required outer input jets have degree zero and the moment is $1/24$ before the relative weight $-2$.

For the following rank-two tests write $X=X_{0,0,\{1\}}$, with mesons $M_W=\bar\psi W\psi$, $R_W=\bar u W u$, $P_W=\bar\psi W u$, $MM_W=\bar u W\psi$. Counts are nonzero matrix-entry monomials. Every corrected square is exactly zero.

| Input | Order | Terms in $q^2$ | Terms in individual corrected compositions, inner order increasing |
|---|---:|---:|---|
| $M_{bbX}$ | 1 | 180 | 2766, 2766 |
| $M_{bbX}$ | 2 | 54 | 0, 504, 504 |
| $M_{bX}$ with different flavours | 1 | 70 | 70, 70 |
| $R_{bX}$ | 1 | 70 | 70, 70 |
| $P_X MM_b$ | 1 | 144 | 378, 378 |

The conjugation identity $(Q+\Delta)Uv=UDv$ retains $288,402,90$ monomials at orders $0,1,2$ for $M_b,M_{bX},M_{bb}$ respectively. The empty-action test uses all twelve one- and two-antifield generators for two flavours. In matrix rank three, adjoining one empty meson to $M_b,M_{bb}$ produces stabilization defects of $1512,2808$ terms at orders one and two. Both satisfy the displayed decomposition with both summands nonzero. These are evaluations before imposing any character. In rank two with the actual one-flavour charge two, the integral of $D(M_{bbX X_{0,0,\{2\}}}M_{\varnothing})$ gives $212,472,72$ terms at orders zero through two, identical coefficientwise to acting after integration.

There is also a nonzero relative defect without $J_A F^A$. On $M_{bX}$ at one flavour, consider the ordered monomial
$$
 X_{11}\,(X_{0,1,\varnothing})_{11}\,(X_{1,0,\varnothing})_{12}
 \,\bar\psi_1\psi_2 ,
$$
using one-based matrix indices. Its first-order $q^2$ coefficient is $-1$ in both matrix dimensions two and three. Its dependence on the empty trace is at most affine. In $-F^A L_A$ the $b$ derivative is the only physical derivative, leaving precisely one generator and its trace dual to contract. This can form at most one empty trace, by $\sum_A t_A Y t^A=\operatorname{tr}(Y)I$. After that contraction a fixed matrix-entry monomial of the remaining nonempty lines has rank-independent coefficient at all ranks containing its indices. Thus the **free** trace and meson expression is still nonzero at the formal empty trace $N=1$, detected by keeping the two external indices distinct after setting the formal coefficient. At $k=N=1$ this has the correct two charges and contains no antifield. A two-antifield empty action raises antifield count, and both diagonal shifted actions vanish at these charges. There is no off-diagonal action. The term survives in coinvariants before evaluating at physical rank one.

The [exact receipt](2026-12-13-quantum-brane.json) records first witnesses with zero-based indices. Each physical tuple gives kind zero, two Taylor orders, subset bit mask and two matrix indices. The other kinds are respectively $\bar\psi,\psi,\bar u,u$, with flavour in the second entry and color in the fifth.
