# One $E_8$ wall with divergence-free bulk fields

Use the positive gauge complex of [the positive-jet calculation](../../../type-i/exceptional/columns.md) with one simple algebra. Its odd field $A$ has gauge differential $d_g A=A^2$. Take invariants of constant gauge transformations and use strictly positive gauge jets. The spectator fields are $h$ divergence-free vectors $X$, with arbitrary jets. The kinetic form and current are
$$
 B=\operatorname{Tr}_{\rm ad}/30,\qquad
 j=\tfrac12 B(A,\partial A),\qquad
 D=\partial j=\tfrac12 B(\partial A\wedge\partial A).
$$
Here $\partial$ is the holomorphic exterior derivative in coefficient-first notation. Invariance gives $d_gD=0$. In the integrated complex quotient by the five total derivatives. A gauge field has length one and $D$ has length two.

For order $n\ge2$ use derivative count $5n+h$ on $h$ vectors and any number of gauge fields. The following conclusions hold in each permitted invariant projection.

1. Through gauge length fourteen, the free closed $D$ jets with the same vector spectators compute the integrated $d_g$ cohomology. Consequently every closed anomaly of length $h+q=2n+4$ through $n=5$ is a current polynomial modulo a gauge boundary. Here $q$ counts gauge fields.
2. At length $h+q=2n+5$ the current map is injective through $n=6$. This second conclusion needs only the Cartan and holds even for detecting boundaries from unrestricted gauge cochains.
3. The conclusions survive requiring vector jets of orders at least one, or at least two. These restrictions on the anomaly must be justified separately. An invariant cochain on unrestricted gauge fields need not be a relative cochain.

## Integration and gradient shifts

Write $P$ for a single-slot polynomial momentum ring in five directions and $S_r$ for the image of the Koszul contraction from exterior degree $r$ to $r-1$, with $S_0=\mathbb C$. Give momentum and exterior generators weight one. A closed $r$-form coefficient with all its derivatives is $S_r$. Positive gauge jets give $S_1$. Represent $X$ by the closed four-form $\iota_X\Omega$ for the fixed volume $\Omega$. Thus the total weight is
$$
 W=5n+h+4h=5(n+h).
$$
Take tensors over the ground field, with the translation operator given by the sum of momenta. Any free slot makes such a tensor free over total momentum, by eliminating its individual momentum. By the sequences
$$
 0\longrightarrow S_r\longrightarrow P\otimes\Lambda^{r-1}
       \longrightarrow S_{r-1}\longrightarrow0
$$
the homology in positive translation Koszul degree $\ell$ on a tensor of syzygies of total order $s$ is supported at weight $s+\ell\le5$.

For a vector slot of minimum derivative order $m=1$ or $2$ instead use the truncated submodule of $S_4$. Its quotient has a finite filtration by constant modules in weights $4,\ldots,3+m$. A tensor with $k$ such truncated slots has positive homology only at weights $\le 5+(3+m)k$. Indeed truncate one slot at a time. For each successive quotient remove the constant slot, add its bounded weight and use the long exact sequence. The same bound applies to the quotient by the last truncation. Hence at $W=5(n+h)>5+5h$ the integrated submodule embeds and identifies with the kernel of the jet restriction. These arguments also work for $S_1\subset P$ with quotient of weight zero. Process slots successively. Each restriction on the remaining slots survives the preceding injections, since the same bounds hold with a restricted slot left as a quotient. This proves simultaneous positivity from individual vanishing tests. Finite permutation projections are exact.

A potential $Y$ modulo gradients is treated by
$$
 0\longrightarrow S_2\longrightarrow P\otimes\Lambda^1
          \longrightarrow S_1\longrightarrow0,\qquad
 0\longrightarrow S_1\longrightarrow P\longrightarrow S_0\longrightarrow0.
$$
The middle map in the first sequence evaluates the potential on $\partial\lambda$. Because both right-hand modules have vanishing first translation homology at the required weight, the integrated gradient kernel consists precisely of polynomials in $F=\partial Y$ subject to $\partial F=0$ and integration by parts. This holds simultaneously for multiple potential slots, by the same iteration. In particular substituting $j$ for $Y$ sends each $F$ to $D$ with the displayed coefficient. A fixed gravitational shift of $j$ gives the same leading term in the filtration by number of $X$ slots whenever the shift contains $X$. This reasoning does not apply to the exceptional weight-five Chern–Simons case.

## Relative colour calculation

The finite inputs are the ordinary permutation-module comparisons of [fourth order](../../../type-i/exceptional/fourth.md) and [fifth order](../../../type-i/exceptional/fifth.md), including the two-row checks and [the second two-row generator](../../../type-i/exceptional/pair104.md). For the free graded Lie algebra $L$ on positive jet labels, the colour model is the symmetric algebra on the four diagonal coinvariants $C_q=(\operatorname{Sym}^q L)_L$ for $q=2,8,12,14$, and the two Schur coinvariants $(S_{(6,6)}L)_L,(S_{(10,4)}L)_L$. In this paragraph $S_\lambda$ with partition subscript denotes a Schur functor. Evaluation on $E_8$ is an isomorphism on lengths through fourteen and injective at fifteen. Each comparison splits on the ordinary slot permutation modules. Substituting the jet signs, tensoring spectator slots and imposing total translations preserve these statements. Thus it suffices to compute cohomology through fourteen on the full model. No bound on the gauge length in a translation resolution is inferred from a truncated point comparison.

For arbitrary derivative shapes the cyclic calculation of [three columns](../../../type-i/exceptional/three.md) is unchanged. At each fixed weight transpose the derivative labels on a purely odd space $E$ of dimension at least the weight. The tensor cobar complex on positive skew blocks resolves $\operatorname{Sym}E$. The decreasing-block filtration gives an augmented simplex for every word with a descent. By Poincaré–Birkhoff–Witt, positive cyclic words split as the $C_q$. In excess $j$ and positive weight $w>j$, the reduced cyclic homology of the polynomial algebra is
$$
 (\Omega^j/\partial\Omega^{j-1})_w=S_{(w-j,1^j)}E.
$$
The single hook at $w=q+j$ belongs to $C_q$. Apply $j$ distinct odd total derivatives to the $q$th power of the first jet in direction one. The inner derivation commutator with the cobar differential vanishes on cyclic words. After abelianization the term with all derivatives on one letter has coefficient $\pm q$ and boundaries vanish. Transposing back gives shape $(j+1,1^{q-1})$, of height $q$. Thus all $q>5$ give zero in every ordinary five-dimensional derivative shape. The $q=2$ hooks are exactly the jets of one closed two-form. Equivalently the positive stable single-trace calculation in [the stable calculation](../../../taxonomy/10d-order-three/exchange/primary/modules.md) gives representatives $\operatorname{tr}((\partial A)^q)$ and their derivatives. Wedge signs and odd coefficient signs place these in the graded symmetric cyclic piece of power $q$.

Consequently the cyclic sector alone gives the free current algebra before and after integration. Use the translation resolution on this entire sector. Its higher homology vanishes at $W$ by the bound above on both sides. Every fixed colour piece is a permutation summand of a tensor of positive gauge jets. At length fourteen the $(10,4)$ sector starts by a split injection into $C_{10}\otimes C_4$ before and after taking total derivatives. Its target is acyclic and has no lower term, so the outgoing differential is injective. At length twelve the identical argument using $C_6\otimes C_6$ handles $(6,6)$ and suffices by itself through fourth order.

For lengths thirteen and fourteen in the $(6,6)$ sector use the chain resolution in the final section of [fifth order](../../../type-i/exceptional/fifth.md). Resolve diagonal Lie coinvariants first by Lie homology, correcting each translation $T_i$ by insertion of the suspended first jet with a minus sign as there. The spectator translations commute with this correction. In the filtration computing the jet differential first, $H(L)$ consists only of the five odd first jets, by the same tensor cobar calculation. The factor $S_{(6,6)}H(L)=0$ because transposition gives six rows in ordinary dimension five. Thus the resolved complex is acyclic. In the opposite filtration, fixed letter length gives only ordinary integrated Lie homology since positive translation homology vanishes. The free Lie algebra has homological dimension one and the degree-one action kernel vanishes through letter length sixteen by the action minors of [fifth order](../../../type-i/exceptional/fifth.md). Hence the kernel of the augmentation to integrated coinvariants has no cohomology below degree $17-1=16$. The long exact sequence gives vanishing through degree fourteen for the latter. Other cyclic factors add nonnegative length. All filtrations are bounded at fixed weight.

At degree fifteen the ordinary colour cokernel has shape $(5,5,5)$ in colour labels, of dimension 6006. There is an actual positive point class at derivative determinant cube. The argument makes no general surjectivity assertion in this range.

## Independent injectivity

For $w\le8$ closed current slots restrict the gauge letters to $w$ mutually orthogonal nonisotropic directions in a Cartan of $E_8$. Every gauge boundary restricts to zero, also if its primitive is unrestricted. Take the component with two gauge letters of each colour. Up to the nonzero polarization factor and the diagonal pairings, it is the symmetrized free current evaluated on the corresponding $w$ labelled pairs. With pair momenta $p_1,p_2$ and total $P'=p_1+p_2$, each curvature symbol is
$$
 p_1\wedge p_2=P'\wedge p_2.
$$
The relative momenta $p_2$ of the pairs are independent after imposing total translation. Thus this evaluation is exactly the free-potential test for each current. The integrated gradient injection above proves faithfulness. For the Bianchi image $2w=2n+5-h$ any nonzero current term has odd $h\ge1$, whence $w\le n+2$. This gives injectivity through $n=6$. At $n=6$ the anomaly itself can have fifteen or sixteen gauge slots and its surjectivity requires a separate argument.

### Ninth current at order seven

The only remaining Bianchi case at $n=7$ is $h=1,w=9$. Map the vector to a potential by writing the dual four-form as $P_X\wedge t_X$, with vector momentum $P_X$ and independent three-form $t_X$. Its faithfulness follows from the same sequence $0\to S_4\to P\otimes\Lambda^3\to S_3\to0$. Write the nine closed two-forms as $P_i\wedge t_i$, where $P_i$ is the momentum of current $i$ and $t_i$ its potential.

Take the Cartan test with seven colours occurring twice each and the eighth colour occurring four times. After fixing the seven separate pairs, the value on the last four momenta $p,q,r,s$ is the sum of their three signed pairings. In their sum keep $K=p+q+r+s$ fixed and use independent coordinates
$$
 u=p+q,\qquad v=p+r,\qquad z=p+s,\qquad p=(u+v+z-K)/2.
$$
In the $v$-pairing the momenta of the two currents are $v,K-v$, independent of $u$, and the two potentials are affine in $u$. Thus its degree in $u$ is at most two. The same holds in the $z$-pairing. If the test vanishes identically, the remaining pairing has degree at most two in $u$ too. Its two forms are
$$
 p\wedge q=\tfrac12(v+z-K)\wedge u,\qquad
 r\wedge s=\tfrac12(v-z)\wedge(K-u).
$$
The two potential arguments are independent as $v,z$ vary. Hence with total momentum of an arbitrary pair fixed, the polarized current symbol has degree at most two in the relative momentum. This applies to each pair $(P_i,P_9)$ with $1\le i\le8$, keeping $P_X$ fixed and eliminating $P_9$ by conservation.

The total momentum degree after the potential substitutions is
$$
       5n+h-w+h=35+1-9+1=28.
$$
At most $2\cdot8=16$ occurrences can belong to $P_1,\ldots,P_8$. At least twelve must be $P_X$, but the determinant power after dualizing $X$ is $n+h=8$. Each factor of a five-dimensional determinant can contain $P_X$ at most once. Equivalently, the symmetric twelfth power is outside the rectangle of width eight. There is no such symbol, proving injectivity also through $n=7$.
