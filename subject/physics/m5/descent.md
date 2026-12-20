# Simplicity at arbitrary common divisor

Take $N=gn\le M=gm$, $g=\gcd(N,M)$, $q=n+m$ and $t=k+N=n/q$ as in the [affine presentation](simple.md). For every such pair the [rank-exchange quotient](rank.md) is simple. For $n>1$ the [membrane](chain.md) generates the whole maximal ideal at weight $M+1$. For $n=1$ the ordinary algebra is simple. For $g>1,n>1$ the input is [Jin, Theorem 1.1](https://arxiv.org/abs/2612.08670v1), a recent affine presentation. The coprime proof does not require this input. When $N=1$ this is the single Heisenberg algebra at nonzero level, with trivial relative factor. Take $N\ge2$ below.

The new issue beyond the [two-row calculation](twist.md) is the sorting of arbitrarily many overlapping rows. The proof below uses only the rank-one statements at the start of that calculation and its factorization of plus reduction. It does not use the two-row recursion.

## Lower terms vanish

As in [the integral factorization](twist.md#the-integral-part-of-plus-reduction), use the affine permutation model of the integral Weyl group $W_\chi$. The position $i+jN$ has key $i+jq$, with $0\le i<N$ and $j\in\mathbb Z$. Let $u$ be the periodic permutation stably sorting these keys, so $u$ takes input positions to output positions. It can be obtained by swapping adjacent inverted keys periodically, each step reducing the finite number of inversion classes by one. Let $B(x)$ be the key at sorted position $x$. Thus $B$ is nondecreasing, $B(x+N)=B(x)+q$ and $B(ui)=i$ in the first row. Let $J$ consist of the adjacent reflections at ties in the sorted list.

For any $v<u$ in integral Bruhat order, two of the $N$ integers
$$
 b_i=B(vi),\qquad 0\le i<N,
$$
are equal. Indeed descend from $u$ to $v$ by right reflections decreasing length. Each exchanges inputs $i<j+kN$ and their translates, where $0\le i,j<N$, $k\ge0$ and $vi>vj+kN$ for the current permutation $v$. Thus $b_i\ge b_j+kq$ and
$$
 (b_i,b_j)\longmapsto(b_j+kq,b_i-kq),\qquad
 \Delta(b_i^2+b_j^2)=-2kq(b_i-b_j-kq)\le0.
$$
At the first step $k>0$ since $u$ preserves the order within each original row. The inequality of keys is strict by stable sorting. The sum of the integers stays fixed, while their sum of squares strictly decreases from its initial value. This is impossible for $N$ distinct integers, since their pairwise gaps in increasing order are bounded below by the gaps of $0,\ldots,N-1$.

Write $T_{v,*}$ and $T_{v,!}$ for costandard and standard convolution, respectively. Let $X$ be finite-horizontal integrable and $Q_J$ the Serre projection killing integrables at any member of $J$ as in [the rank-one calculation](twist.md#a-local-calculation-with-two-adjacent-roots). We claim
$$
 Q_J H^i T_{v,*}X=0\qquad(v<u,\ i\in\mathbb Z).
$$
Strip left descents in $J$ and right descents in the finite simple system, giving a length-additive expression $v=a d c$ with $a\in W_J$ and $c\in W_f$. The duplicate persists since these operations preserve or permute the $b_i$. Now $d$ is increasing on the first row and $d^{-1}$ is increasing on each tied block. Thus two consecutive inputs in the first row are sent to consecutive positions in the same tied block. For their simple reflections $s,b$, respectively,
$$
 b d=d s,\qquad b\in J,\qquad s\in W_f,\qquad
 \ell(bd)=\ell(d)+1.
$$
The reduced-word rule yields $T_{b,*}T_{d,*}X=T_{d,*}T_{s,*}X=T_{d,*}X[1]$. The rank-one shift test kills all cohomology after $Q_J$. The right factor $T_{c,*}$ only shifts $X$, and $Q_J T_{a,*}=Q_J$ on cohomology, proving the claim.

In a reduced word for $u$ compare standard and costandard factors one at a time. At a single letter the cone of the comparison is built from shifts of the identity kernel. Hence the total cone is built from proper subwords, initially with either kind of factor. Replace any remaining standard factors by costandards using the same triangle. A costandard subword product has a filtration by shifts of costandards indexed by products of subexpressions. Indeed when adding $s$ on the left of $v$, an ascent gives $T_{sv,*}$. For a descent the same comparison triangle and $T_{s,!}T_{v,*}=T_{sv,*}$ give terms at $sv$ and $v$. Every resulting label lies below $u$ by the subword criterion, strictly by length. Therefore
$$
 Q_J H^i T_{u,!} X\longrightarrow Q_J H^i T_{u,*}X
$$
is an isomorphism for every $i$. The clean equivalence $T_{w_-,*}=T_{w_-,!}$ followed by minus reduction $\Psi^-$ is exact and kills the kernel of $Q_J$ by [the integral factorization](twist.md#the-integral-part-of-plus-reduction). Here $w_-=fwu^{-1}$ includes the finite left sort.

## Transpose duality for the zeroth twists

We need only abelian duality. For a finitely generated object $A$ in the Iwahori-equivariant heart write $A^*$ for restricted transpose duality as in [Arakawa, Section 6.1, (287)](https://arxiv.org/abs/math/0506056v4). We use the semisimple part of the negative Sugawara energy for the loop grading. Indeed a finite-dimensional Iwahori-stable generating space gives a finite filtration by highest-weight quotients by taking a weight flag and generating successive submodules. Sugawara energy is locally finite with this filtration, and its semisimple part has the requisite commutators with the currents. The joint spaces for this grading and the finite Cartan are finite dimensional. Each horizontal grade has finite length over the finite Lie algebra by [Arakawa, Lemma 7.1.1](https://arxiv.org/abs/math/0506056v4).

For an ordinary affine simple reflection $s$ we will use
$$
 \big(H^0 T_{s,*}A\big)^*=H^0 T_{s,!}(A^*).
$$
Here are the details, including the identification of the twist used in this formula.

Let $F$ be the opposite simple root vector, $K$ the prounipotent radical of the minimal parahoric, and $U^-$ the one-dimensional root subgroup of $F$. Write $A_F$ for localization inverting $F$. The enveloping algebra $U$ of the polynomial loop central extension at fixed level admits this localization since $\operatorname{ad}F$ is locally nilpotent. The localization is smooth and $K$-equivariant. In fact commuting a product of $K$ Lie algebra elements past $F^{-p}$ produces powers $F^{-p-j}$ followed by products of the same length, with the letters replaced by iterated commutators with $F$. These stay in the Lie algebra of $K$, with uniformly bounded commutator order on individual current letters. Sufficiently long products thus annihilate each vector by unipotence, and sufficiently deep loop powers do so by smoothness. The same argument with positive powers shows that the $F$-power torsion is a submodule.

After forgetting the torus character, the costandard convolution is star averaging from $K$ to $K\rtimes U^-$, shifted by one, followed by reflection. Indeed the open orbit of $s$ in the rank-one flag line is parametrized by $\dot s U^-$, with the shifted constant kernel along this affine line. This is [Dhillon (5.6) and the proof of Theorem 5.5.1](https://arxiv.org/abs/2109.12698v1). The extra $K$-equivariance is retained because $U^-$ normalizes $K$. The two groups $K$ and $K\rtimes U^-$ are compact open in the loop group. For their averaging adjunction and hearts use Dhillon, Section 3.7.3 and [Campbell–Dhillon, Sections 2.4.3, 2.5.2](https://arxiv.org/abs/2108.02806v1).

Write $R$ for this unshifted right adjoint to forgetting the extra equivariance. Its zeroth cohomology takes $F$-power torsion, since this is exactly the maximal submodule integrating the extra unipotent action. Also
$$
 H^0 R A_F=H^1 R A_F=0.
$$
For the second identity test by any object $Y$ of the $K\rtimes U^-$ heart. By the first identity and left exactness, maps from $Y$ into $H^1 R A_F$ are extensions of the underlying $Y$ by $A_F$ in the $K$ heart. Each such extension splits. A vector killed by $F^p$ has a unique torsion lift by subtracting $F^{-p}$ applied to the $F^p$ of an arbitrary lift. The torsion lifts form a submodule by local nilpotence of $\operatorname{ad}F$, hence a $K$-stable splitting.

The torsion of $A$ itself is integrable at $s$ since both root operators act locally nilpotently. If nonzero it implies integral pairing, and its star twist is just shift by one by [Dhillon (5.11)–(5.12)](https://arxiv.org/abs/2109.12698v1). Thus its positive $R$ cohomology vanishes. Apply $R$ first to the torsion sequence and then to the inclusion of the torsion-free quotient into $A_F$. The localization cokernel is all torsion. Consequently
$$
 H^0 T_{s,*} A={}^{r_s}\!\operatorname{coker}(A\longrightarrow A_F)
 =B_s\otimes_U A,\qquad B_s={}^{r_s}(U_F/U),
$$
with the left action twisted by conjugation $r_s$ by a representative of $s$. This is an isomorphism of underlying current modules, which determines the action in the target heart.

Zeroth star twists preserve finite generation. By right exactness and the highest-weight filtration it suffices to check this on Vermas. The restriction to the rank-one Levi of the inducing Verma has the basis $F^j v$ for $j\ge0$. In the localization cokernel it is replaced by $F^{-j}v$ for $j\ge1$. After reflection the new lowering operator acts on that basis with coefficient $-j(l+j+1)$ from $[E,F^p]v=p(l-p+1)F^{p-1}v$, where $E$ is the raising operator and $l$ the highest weight. At most one step vanishes. The full result follows by parabolic induction as in [Dhillon (5.5)](https://arxiv.org/abs/2109.12698v1). Equivalently move all opposite parabolic radical letters to the left of the localization powers by the same finite commutator formula. Reflection preserves that radical.

Choose the loop permutation representative squaring to the identity, with reciprocal powers of the loop parameter at the affine node. For the transpose $\tau$ sending a matrix current to its transpose at inverse loop parameter and fixing the central element, $r_s\tau=\tau r_s$. This follows from $\dot s(z^{-1})^{\mathsf T}=\dot s(z)^{-1}$ and uniqueness of the lift on the perfect loop central extension. Thus $J_s=r_s\tau$ fixes $F$ and preserves $U_F/U$. It exchanges the actions on the twisted bimodule by
$$
 J_s\big(r_s(x)b y\big)=r_s(\tau y) J_s(b)\tau x .
$$
For a finitely generated test object $P$ in the reflected heart we obtain
$$
 \operatorname{Hom}(B_s\otimes_U P,A^*)=
 \operatorname{Hom}(P,(B_s\otimes_U A)^*)
$$
by sending a pairing at $(b,P,A)$ to the transposed pairing at $(J_s(b),A,P)$. It takes values in restricted duals because current-equivariant pairings match finite Cartan weights and generalized Sugawara energies. The Sugawara operator is transpose invariant, with its normally ordered sum finite on each smooth vector. Since $T_{s,*}$ is right exact with inverse $T_{s,!}$ left exact in the reverse direction, the left-hand Hom is $\operatorname{Hom}(P,H^0 T_{s,!}(A^*))$. Every heart object is a filtered union of finitely generated ones. This proves the duality formula.

Length-zero rotations also commute with transpose by the loop permutation identity. Integral simple twists can be factored through ordinary simple twists and clean moves by [Dhillon, Lemmas 5.4.3–4](https://arxiv.org/abs/2109.12698v1). Clean moves themselves factor into ordinary clean letters and rotations by Proposition 5.3.1 and its proof. Zeroth cohomology composes on the star side by right exactness and on the shriek side by left exactness, so the formula iterates in the same word order.

## The reduced affine vacuum

Let $L$ be the simple affine vacuum, which satisfies $L^*=L$. Set
$$
 Z=H^0(T_{w_-,*}T_{u,*} L).
$$
This is finitely generated. By [Dhillon, Corollary 4.6.1](https://arxiv.org/abs/2109.12698v1), exactness of minus reduction, the comparison above for $X=L$ and transpose duality,
$$
 H^0_+(L)=\Psi^- Z
 =\Psi^- H^0(T_{w_-,!}T_{u,!} L)=\Psi^-(Z^*).
$$
This is an isomorphism of $\mathcal W$ modules. The left side is a quotient of the universal principal algebra by exactness on the finite-horizontal category. It is nonzero by the [adjoint calculation](adjoint.md) for $g>1,n>1$ and by affine simplicity for $n=1$. For $g=1$ the [coprime argument](zhu.md) already suffices, so take $g>1$ here.

We give the last step explicitly since affine modules need not have finite length. On subquotients $A$ of $Z$, vanishing of $\Psi^- A$ is equivalent to vanishing of $\Psi^-(A^*)$. Indeed fix a loop grade and consider the finitely many grades at or above it in the same integer progression. By [Arakawa, Sections 7.1–7.2 and 7.6](https://arxiv.org/abs/math/0506056v4) their horizontal slices have finite length, minus reduction is exact and modules missing these grades contribute nothing there. A finite filtration suffices to compute the reduced grade. Take a horizontal highest vector in the top slice, which is also affine highest. In the submodule it generates take the simple head. Both the kernel and the remaining quotient decrease the sum of horizontal lengths, so iteration leaves only simple factors and terms missing the specified grades. Dualizing the filtration leaves simple labels unchanged and preserves missing grades. This proves the assertion grade by grade.

The one-dimensional conformal weight-zero space of $\Psi^- Z$ is the vacuum line and generates. It lies in a single loop grade since the conformal zero mode preserves the loop grading. In the finite filtration for this grade choose the simple affine subquotient $Y/Y'$ of $Z$ whose reduction carries that line. Exactness implies $\Psi^-Y$ contains the vacuum, hence equals $\Psi^- Z$. Thus $\Psi^- (Z/Y)=0$, and the preceding argument gives $\Psi^-((Z/Y)^*)=0$. Dualizing now gives
$$
 0\ne \Psi^-((Y/Y')^*)\ \hookrightarrow\
 \Psi^-(Y^*)=\Psi^-(Z^*).
$$
The left side is the same simple module as $\Psi^-(Y/Y')$ by [Arakawa, Theorem 7.6.3](https://arxiv.org/abs/math/0506056v4). It contains a vector of conformal weight zero. Its image therefore contains the vacuum and generates the entire right side. This proves simplicity.

By the [adjoint calculation](adjoint.md) the kernel for $g>1,n>1$ is cyclic with at most one first line at $M+1$. The nonzero membrane lies in the maximal ideal in exactly this weight, hence furnishes that generator. The other cases follow from the coprime calculation or affine simplicity as above. Restoring the free centre preserves simplicity by the [oscillator argument](zhu.md).

## Spectrum of the simple algebra

With the centre removed, the [common-divisor calculation](common.md) now applies to the simple algebra itself. Its reduced $C_2$ spectrum is affine space of dimension $g-1$. The bracket is zero. Indeed the vacuum $C_2$ algebra before quotient is the coordinate algebra of the principal Slodowy slice by [Arakawa, Section 10](https://arxiv.org/abs/1211.7124v3). It is generated by restrictions of adjoint-invariant polynomials, which Poisson commute. The bracket descends to the quotient. Thus for $g>1$ the simple algebra is neither lisse nor quasi-lisse. The spectrum has positive dimension and each point is its own symplectic leaf. At $g=1$ the support is the single origin.

## Checks

Run `python3 -IB descent.py | cmp - descent.log`. [The replay](descent.py) constructs the sorted window independently from residue classes modulo $q$ and from adjacent swaps. Across six pairs it enumerates 592,998 distinct strict lower elements, testing the square drop and the duplicate for each. For 8,094 of them it explicitly strips both parabolics and finds a common simple reflection. At $(12,18)$ the length is $22$, the number of strict lower elements is $396{,}543$, and the smallest square drop is $10$.

The [log](descent.log) also checks 345 rank pairs beyond the two-row range, including 202 nonintegral ratios, verifying the first descents, the finite left sort and the shifted weight pairings. These finite calculations test the permutation and weight formulas.

Independent AI calculation by Codex `m5_sign_audit`, reviewed by `tensor_transfer`, 2026-12-20.
