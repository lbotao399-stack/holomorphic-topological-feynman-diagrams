# Integral reflections in the membrane reduction

Retain $N=gn\le M=gm$, $g=\gcd(N,M)$, $q=n+m$ and $t=k+N=n/q$ from the [affine presentation](simple.md). The following argument treats
$$
 q+2\le N\le 2q+1.
$$
In this range the single membrane relation still generates the maximal vacuum ideal when $n>1$. When $n=1$ the ordinary algebra is simple. Together with the [clean case](simple.md), this includes all $g\le4$.

We use [Dhillon, Sections 3.5 and 4–5](https://arxiv.org/abs/2109.12698v1) for the plus-reduction factorization, the clean equivalences and the braid action, and [Arakawa, Section 7](https://arxiv.org/abs/math/0506056v4) for exact minus reduction. The argument below is on integral root systems. No assumption of dominance of the affine vacuum is made.

## A local calculation with two adjacent roots

For an integral simple reflection $s$ write $T_s$ for convolution by the costandard kernel, so $T_s^{-1}$ is convolution by the standard kernel. Use the full Iwahori-equivariant heart of Dhillon, Sections 3.5.4 and 3.7.3, on the fixed coset. We apply the functors to bounded complexes. Write $\mathcal I_s$ for the Serre subcategory of modules integrable at $s$. At an ordinary simple root this means locally finite for its $\mathfrak{sl}_2$. This is parahoric equivariance after untwisting. Indeed the enveloping algebra of the rank-one parahoric is spanned by products from its $\mathfrak{sl}_2$ and the Iwahori algebra, in that order, so every vector has finite-dimensional parahoric span. The torus weights are integral after the character twist is removed. At an integral simple root use the clean equivalence of Dhillon, Lemmas 5.4.3–4 and Proposition 5.3.1, moving $s$ to an ordinary simple root. This equivalence preserves Verma and simple labels with the dot action. In particular a simple with shifted pairing positive at $s$ belongs to $\mathcal I_s$, and a negative pairing excludes it.

For a set $R$ of integral simple reflections, write $Q_R$ for the Serre quotient killing the subcategories $\mathcal I_j$, $j\in R$. Its kernel consists of finite successive extensions of objects in these Serre subcategories. Write $Q_s$ when $R=\{s\}$. On a bounded complex we use $Q_R$ only on its cohomology groups with their long exact sequences. We record the rank-one facts used below.

* $T_s$ is right exact in the derived sense, with amplitude $[-1,0]$ by the proof of Dhillon, Theorem 5.5.1. Its inverse is left exact. The functor $T_s$ acts by $[1]$ on $\mathcal I_s$ by the parahoric calculation (5.11)–(5.12) in Dhillon.
* $Q_sT_s=Q_s$ and $Q_sT_s^{-1}=Q_s$. Indeed on the rank-one flag line the triangle from the constant sheaf shifted by one to the star extension on the open cell has remaining term the identity kernel at the closed point. Convolution by the shifted constant sheaf factors through parahoric averaging. The shriek triangle gives the other identity. For this rank-one calculation see [Campbell–Dhillon (4.6)](https://arxiv.org/abs/2108.02806v1) on the finite Levi. After the clean move to an ordinary simple root one may rotate the affine node to a finite node by a length-zero rotation in the extended affine Weyl group. Choose a lift of the torus twist of pairing zero at that root by adding an integral multiple of an adjacent root. The remaining character is central on the Levi and can be untwisted. Thus for a bounded complex $X$, $T_s X=X[1]$ implies that all its cohomology belongs to $\mathcal I_s$, since $Q_s X=Q_s X[1]$. By truncation, $T_s$ and its inverse take complexes with integrable cohomology to complexes with integrable cohomology.
* The map $T_s^{-1}X\to T_s X$ has cone built from shifts of $X$. The two extensions agree on the open cell, and the cone on the closed cell is built from the identity kernel. These rank-one statements pass through the clean equivalence for integral reflections.

Take adjacent $b,s$. On complexes with $b$-integrable cohomology the functors $Q_b T_s^{-1}$ and $Q_b T_s$ thus agree. On this subcategory $Q_b T_s$ is exact on hearts since it has both one-sided bounds. It sends $s$-integrable objects there to zero.

More precisely, the functor on hearts gives an equivalence
$$
 \mathcal I_b/(\mathcal I_b\cap\mathcal I_s)
 \longrightarrow \mathcal I_s/(\mathcal I_b\cap\mathcal I_s).
$$
To see this take $F=T_b T_s$ with inverse $G=T_s^{-1}T_b^{-1}$. The braid relation $T_sF=FT_b$ implies $F$ sends a $b$-integrable module to a complex with $s$-integrable cohomology. By truncation it does so for all bounded complexes with $b$-integrable cohomology. The reverse assertion holds for $G$. Both preserve complexes with cohomology in the intersection. Then $Q_bF=Q_b T_s$ is exact as above, and $Q_sG=Q_s T_b^{-1}$ is exact on $s$-integrables. Taking zeroth cohomology modulo the intersection gives inverse functors by $FG=GF=1$ and truncation. The induced functor from the quotient of a Serre subcategory to the full quotient is fully faithful, with image closed under subobjects and quotients. Representatives of maps between its objects use only subobjects and quotients of these objects. A subobject of a projected object lifts by taking the preimage of the image of a representative in a quotient of that object. This suffices to test simplicity.

Suppose $b=s-1$ in the cyclic numbering, $b\in R$ and $s\notin R$. Put
$$
 R'=(R\setminus\{s-1,s+1\})\cup\{s\}.
$$
On $\mathcal I_b$ the exact functor $Q_R T_s$ factors through $Q_{R'}$. Indeed all remaining required reflections commute with $s$, so $T_s$ preserves their integrability by the braid action and the preceding shift test. A filtration by objects killed by $Q_{R'}$ can be taken inside $\mathcal I_b$ since that category is Serre. Moreover $Q_R T_s$ sends a simple in this input quotient to a simple or zero. In the displayed equivalence the further subcategory killed on the input side maps into that killed on the output side, and further Serre localization sends simples to simples or zero. Equivalently, first use the equivalence, then quotient by the image of the input kernel and finally by the rest of the output kernel.

## The generator follows the same reflection

Let $\lambda$ be an affine weight, with $\lambda+\rho$ denoting its shifted finite coordinates. Suppose that its shifted pairing at $b$ is positive, and that the pairings of $\lambda$ and $b\cdot\lambda$ at $s$ are both strictly negative. For the maximal $b$-integrable quotient $M_\lambda^b$ of a Verma module $M_\lambda$ there is a surjection
$$
 Q_b M_{s\cdot\lambda}\longrightarrow Q_b H^0 T_s M_\lambda^b.
$$

Here is the rank-one calculation. At negative shifted pairing the canonical map $H^0 T_s M_\lambda\to M_\lambda$ is onto, with kernel a quotient of $M_{s\cdot\lambda}$. Reduce to an ordinary simple reflection and use equivariance of parabolic induction as in the proof of Dhillon (5.5)–(5.6), using Campbell–Dhillon, Section 2.5.2, Lemma 2.5.5 and Corollary 2.5.6. Keep the Levi centre fixed. On the rank-one Levi let $L=M_l$ be the simple Verma of unshifted highest weight $l\le-2$ and let $E_h$ be the simple finite-dimensional module of highest weight $h\ge0$.

The map $T_s L\to L$ has integrable cone by the flag-line triangle. Hence $H^{-1} T_s L$ is integrable. Any inclusion of $E_h$ into it would induce a nonzero map $E_h[1]\to T_s L$, hence a nonzero map $E_h\to L$ by the shift on integrables. This is impossible. Thus $T_s L$ is concentrated in degree zero and maps onto $L$ since its cokernel is integrable. The integrable kernel $K$ satisfies
$$
 \operatorname{Hom}(E_h,K)=\operatorname{Hom}(E_h,T_s L)
 =\operatorname{Ext}^1(E_h,L).
$$
In an extension of $E_h$ by $L$, lift the highest vector to a weight-$h$ vector $v$. The raising operator kills $v$ by weights, and for the lowering operator $f$, the vector $f^{h+1}v$ is highest in $L$ of weight $-h-2$. Its vanishing is equivalent to splitting. The only possible nonzero case is $l=-h-2$, with a single extension line realized by the Verma $M_h$. Complete reducibility of integrable Levi modules now gives $K=E_{-l-2}$. Inducing gives the asserted kernel bound.

Apply this to both terms in $M_{b\cdot\lambda}\to M_\lambda\to M_\lambda^b\to0$. The left vertical map to the untwisted presentation is onto as well. Right exactness and the kernel-cokernel sequence give the desired surjection after killing the $b$-integrable quotient.

Consequently if $X$ is $b$-integrable and $Q_{R'}X$ is a quotient of $Q_{R'}M_\lambda$, with $L_\lambda$ surviving $Q_{R'}$, then $Q_R H^0T_s X$ is a quotient of $Q_R M_{s\cdot\lambda}$. Indeed the given epimorphism in the source quotient is represented by a map $M_\lambda\to X/X'$ with $Q_{R'}X'=0$. No proper subobject of $M_\lambda$ has killed cokernel, since any nonzero quotient has head $L_\lambda$. This map factors through $M_\lambda^b$. Now use the exact quotient functor of the preceding section and the displayed surjection. For a complex with $b$-integrable cohomology the same assertion applies to its zeroth cohomology by exactness modulo $Q_b$.

## The integral part of plus reduction

Use zero-based positions. For a position $i+jN$ with $0\le i<N$ and $j\in\mathbb Z$ the shifted coordinate of a weight $\lambda$ is
$$
 (\lambda+\rho)_i-jn.
$$
The entries indexed by $i$ here are ordinary sheet coordinates. The integral simple reflection at position $s$ swaps the entries in positions $s,s+1$ and all their translates by $N$. In particular at $N-1$ it is the reflection in $q\delta-\theta$.

The coset factorization of $w=w_0 e^{\check\rho}$ is obtained by sorting the positions by the integers $i+jq$, preserving their order at equality. Indeed the positive integral root for two positions in increasing order maps under $w$ to a root whose loop power is the difference of these integers, in the same order. This follows from the root formula in [the clean calculation](simple.md). At equality the image of the positive root is finite positive. Thus the sorting permutation $u$ crosses precisely the inverted integral roots. The factor $z=wu^{-1}$ preserves positivity of all integral roots. Choose $f\in W_f$ so $w_-=fz$ has minimal length in $W_f z$. This extra finite factor matters for nonintegral roots. It preserves the sign of every finite positive root $\gamma$ with $z^{-1}\gamma>0$. Otherwise $-f\gamma$ is a finite positive root with negative preimage under $w_-$. Hence the positive finite images of integral roots remain positive. The other positive images have positive loop power, unchanged by $f$. Thus $w_-$ is the minimal double-coset element by the same argument as in the clean case. Its conjugated intersection with the finite Weyl group is parabolic by Dhillon, Lemma 4.5.1. The simple generators are exactly the adjacent ties, whose preimages under $u$ are positive by stable sorting. This is the shortest-coset condition of (4.9). The finite factor $f$ leaves the final Harish-Chandra orbit unchanged. By Dhillon, Corollary 4.6.1, the reduction is the integral twist $T_u$, followed by the clean equivalence for $w_-$, then minus reduction.

In the sorted positions take $R$ to be every adjacent equality of the integers. The last two functors are exact and kill $\mathcal I_j$ for every $j\in R$. Indeed those integral simple roots become finite positive roots, so the corresponding simples fail finite antidominance in the minus theorem. To pass from simples to modules first transport the Serre subcategory through the clean equivalence. In the Iwahori heart every object is the filtered union of its finitely generated submodules. Each such submodule has a finite filtration by highest-weight quotients. Indeed one may take a finite-dimensional Iwahori-stable space of generators and a flag with one-dimensional quotients, then generate successive submodules. The convolution functors commute with filtered colimits by Dhillon, Section 3.6, so it suffices to check the vanishing on highest-weight quotients in the transported Serre subcategory.

For one such quotient the noncritical Sugawara operator supplies the loop grading $D$ with grades bounded above. Each horizontal slice has finite length in the finite Lie algebra category $\mathcal O$ by [Arakawa, Section 7.1](https://arxiv.org/abs/math/0506056v4). For a fixed grade $d$, induct on the sum of these lengths in grades at least $d$. If the sum is zero the reduced grade vanishes by Lemma 7.2.1. Otherwise take a horizontal highest vector in the top slice. It is affine highest. Remove the submodule it generates and take that submodule's simple head. This head reduces to zero by the minus theorem. Both the kernel of the map onto the head and the quotient by the cyclic submodule have strictly smaller sums, so exactness gives the assertion. This works for each $d$ and uses no uniform grade bound on intertwining functors.

## The sorting word and the required projections

Set $r=N-q$, so $2\le r\le q+1$. At one boundary the last $r$ entries of a row and first $r$ of the next have original positions
$$
 A_j=q+j,\qquad B_i=N+i,\qquad 0\le i,j<r.
$$
Insert $B_i$ after $A_i$ in increasing order $0\le i\le r-2$, crossing $A_j$ for $j=r-1,\ldots,i+1$ in decreasing order. Do this periodically. The adjacent swap at each crossing is
$$
 s=q+i+j\pmod N .
$$
Its three input positions at $s-1,s,s+1$ carry $A_{j-1},A_j,B_i$. This follows by counting the $i$ previously inserted entries. At $r=q+1$ the repeated windows meet in one endpoint. The last $A$ and the first $B$ in each repeated boundary can be used in the same count since the first $A$ and last $B$ are never moved there. There are no inversions two periods apart since $N-1\le2q$. All crossed pairs are inverted, giving a reduced word of length $r(r-1)/2$.

Before each crossing the incoming complex has integrable cohomology at $b=s-1$. Indeed the two entries there are consecutive in the original finite row and have retained their order. If $u_0$ is the preceding product of swaps, $b u_0=u_0 b_0$ for their original finite simple reflection $b_0$, and both expressions add one to the length. Then $T_b T_{u_0}=T_{u_0}T_{b_0}$ by the reduced-word rule. Both starting modules used below are integrable at every original finite simple reflection. The shift test therefore applies.

Read the required set backwards from the final adjacent ties
$$
 R_{\rm final}=\{q+2i\pmod N:0\le i<r\}.
$$
Just after the swap $(i,j)$ the required set in this backwards recursion is
$$
 R=\{q+2k:0\le k<i\}\cup\{s-1,q+i+r\}\pmod N.
$$
It contains $b=s-1$ and omits $s$. Removing $s\pm1$ and inserting $s$ gives exactly the set before that swap, by increasing $j$ by one in the reverse word, or passing to the preceding $i$ when $j=r-1$. The initial set is $\{N-1\}$. These statements hold also for the three-entry tie at $N=2q+1$.

Take the input weight to be zero or $\theta$. The shifted coordinates strictly decrease in any finite row, by at least one each step. For $A_{j-1},A_j,B_i$ the value at $B_i$ exceeds even the value at $A_{j-1}$ since $q+j-1-i\ge q>n$. Thus the shifted pairing at $b$ is positive and those at $s$ for the weight and its $b$-reflection are strictly negative. The required reflections at every stage pair negatively with the moving weight. Initially the last-to-first jump is upward since $N-1>n$. At each swap the non-neighboring requirements stay unchanged and each newly required neighbor is the comparison of entries in successive rows whose first-row index exceeds the second by at least $q$. This proves the claim by induction, including the right neighbor when $j=r-1$.

## The reduced vacuum and the kernel

Start first with the simple affine vacuum $L_k$. The initial quotient keeps its simple highest weight. Apply the two local results in order at every swap. At the final quotient the cohomology is concentrated in degree zero and the object is simple or zero, with an epimorphism from the projected Verma at the moved label. If nonzero it must be the projected simple at that label, since its Verma head survives. Thus the final clean equivalence and minus reduction give a simple or zero. For $n=1$ the affine vacuum is already universal and reduction is nonzero.

For $n>1$ start next with the affine maximal ideal. By [the affine presentation](simple.md) it is a quotient of $M_\theta$, and is integrable at the original finite simple roots as a submodule of the vacuum. Apply the generator calculation at every step. After the final clean equivalence and minus reduction the result is a quotient of the $\mathcal W$ Verma with shifted label represented by $(t-1)\rho-\theta$. The ordinary Drinfeld–Sokolov reduction is exact on the finite-horizontal category by [Arakawa, Theorem 7.1](https://arxiv.org/abs/1211.7124v3). The reduced ideal has no weight below $M+1$ by the [weight calculation](simple.md). Hence the reduced simple affine vacuum retains the vacuum vector and is nonzero. This proves that the reduced ideal is precisely the maximal ideal. The nonzero membrane relation lies in this same line and therefore generates it.

Run `python3 -IB twist.py | cmp - twist.log`. [The replay](twist.py) checks all crossing triples, every reverse set update, both moving highest weights, all final ties, the finite left factor on every simple root and the translated multisets of weights. The [log](twist.log) contains 8,573 swaps at 204 rank pairs. The proof here uses two overlapping rows. More distant rows begin crossing at $N=2q+2$. [The general argument](descent.md) handles those crossings by eliminating all strict lower terms simultaneously.

Independent AI calculation by Codex m5_sign_audit, 2026-12-20.
