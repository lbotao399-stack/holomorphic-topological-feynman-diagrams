# The first three-row Clifford term

Use [the generator filtration](../spin-ten/comparison.md#the-generator-filtration) at gauge degree $25-h$ after two spinors, with $55+h$ spatial derivatives and $h$ positive vector inputs. Let $2m$ be Clifford degree and $l$ relative momentum order. Keep $m-l$ odd and at most five.

For three positive sign choices in the [modification rule](../spin-kernel.md#resolving-the-covariants), write $\alpha=(a,b,c)$, $a\ge b\ge c\ge0$, $t=a+b+c$. Put $r=16-2m$. The transposed diagram, full homological degree and effective degree on the kernel resolution are
$$
 \begin{aligned}
  \lambda_r^\top&=(19+a,19+b,19+c,3+r,3^c,2^{b-c},1^{a-b}),\\
  k_{\rm full}&=6+t,\qquad q=33-m+e+q_c ,
 \end{aligned}
$$
where $e$ counts excess length over one letter per open path and $q_c$ counts closed current degrees. Thus only $m=8,h=e=q_c=0$ occurs here. There are $30+t$ singletons, so $t+l=25$. The spinor strip has $3\le l\le11$. We prove that the first-jet insertion to $m=7$ alone is injective on this entire position after taking splitting cohomology.

## The genuine map

Use the [Koszul proof for two full columns](../spin-secondary.md#the-unique-koszul-summand) with three full columns. For $r=0,2$, let $\sigma$ be the partition from the $k_{\rm full}$th exterior power of the symmetric square of the auxiliary labels, and $\theta$ the Cauchy partition of the remaining $48+r$ labels at orthogonal type $\Lambda^{16-r}V$, $\dim V=16$.

Each of the first three transposed rows of $\sigma$ must have length at least $3+\alpha_i$ by the tensor product bounds and $\theta_1^\top\le16$. Thus the diagonal rank is at least three. By the Frobenius rule the sum of these three lengths is at most $k_{\rm full}+3$, with equality only at rank three. Equality is forced. The same bounds on the first three rows of the product require three full columns of $\theta$. Removing their determinant cube leaves orthogonal type $\Lambda^r V$ in degree $r$, so the remaining partition is one column. Consequently
$$
 \theta^\top=(16,16,16,r),\qquad
 \sigma^\top=(3+a,3+b,3+c,3^{c+1},2^{b-c},1^{a-b}).
$$
The Littlewood–Richardson filling of the four consecutive skew rows is unique by their lengths $16,16,16,r$ and the lattice condition. This unique copy survives by the modification rule.

At $r=0$ contraction of the orthogonal volume by a fresh skew pair is the exterior two-minor after identifying $\Lambda^{14}V$ with $\det V\otimes\Lambda^2 V$. Multiplying the determinant cube by a highest two-minor has nonzero projection on the indicated Cauchy type. For the coupling with $\sigma$ use the [same seminormal argument](../spin-secondary.md#wedging-on-homology). In the sign-transposed skew diagram the row-by-row tableau is cyclic under permutations. Its projection onto $(16,16,16,2)$ is nonzero and retains symmetry on the three sixteen-box blocks and the final pair. The type of the first 48 labels in this projection has at most three rows, each at most sixteen, so must be $(16,16,16)$. Projecting first onto that type leaves the final projection unchanged and preserves the intermediate $\lambda_0^\top$ branch. This proves nonzero contraction on the stated generator line. At unchanged $k_{\rm full}$, adding two boxes within this family can only increase the fourth row, since the first three have fixed sum.

## Singleton insertion

Use ordinary head colours $U$ of dimension three, one even line $Z$ and three odd colours $W$, in the order $U,Z,W$. Write $M$ for the algebra of singleton paths, with the [endpoint signs](../determinant.md#the-two-colour-spaces). Each singleton is a graded-symmetric pair of colours with one spatial label in the five-dimensional first-derivative space $E$. Its parity is one plus the sum of the two colour parities, modulo two. Thus the $Z,Z$ singletons $X_{ZZ,i}$ are exterior variables. Write $\zeta$ for the relative momentum.

Select ordinary $U$ type $\mu=(19+a,19+b,19+c)$ and $W$ type $\alpha$. On the two indicated highest lines the insertion is multiplication and differentiation
$$
 D=\sum_{\substack{i\in\{1,\ldots,5\}\\\text{spatial directions}}}
                         X_{ZZ,i}\partial_{\zeta_i}
$$
followed by highest projection. The order $U,Z,W$ has $Z$ counts three and five on these lines. On unspecialized endpoint tensors this is an equivariant map with two fresh positions. By Pieri multiplicity one it is a scalar multiple of the genuine nonzero generator arrow, separately at each $\alpha$. Consequently the injection proved below suffices even without assuming any lower bound for this comparison scalar. No two $\alpha$ have the same target diagram.

## The auxiliary complex

Write $K=\operatorname{Hom}(U,Z)$ and $P=\operatorname{Hom}(W,Z)$ for the even and odd replacements. They commute in the graded sense, and $D$ commutes in the same sense with both since neither changes a $Z$. Use $K$ coinvariants, represented by the joint kernel of $Z\to U$ on ordinary tensor powers. The initial true highest space maps into $P$ invariants in these coinvariants. Moreover a true highest vector taken by $D$ and then projected off the $K$ images is again true highest. Indeed before projection the result is killed by $W\to U$ and $W\to Z$. Their joint kernel is preserved by the whole ordinary algebra on $U\oplus Z$, hence by the projection. Thus vanishing of the projected insertion implies vanishing in $K$ coinvariants.

Extend the insertion index $k$ to all integers, using zero for negative label counts or momentum degrees. At index $k$ the momentum degree is $l-k$. Use cochains of $P$ in degree $j\ge0$ and chains of $K$ in degree $0\le n\le3$. The term has factors
$$
        M\otimes\operatorname{Sym}^{l-k}E\otimes
         \operatorname{Sym}^{j}P^*\otimes\Lambda^n K,
 \qquad z=3+2k+j-n,\qquad d=k+j-n .
$$
Here $z$ is the physical $Z$ count and $d$ the total cohomological degree. Keep the indicated $U,W$ types and spatial determinant power eleven throughout. Use the total signs on the three commuting complexes. All terms at the required weights form a finite complex since each momentum degree and singleton count is bounded by 55, and $j\le t$.

First take $D$. Its homotopy replaces a $Z,Z$ singleton by a momentum and its anticommutator with $D$ is the sum of their degrees. Thus only $k=l$ without any $Z,Z$ singleton remains. The other two operations descend to this quotient. At $d=0$ the only possibility is $k=l=3$, $j=0$, $n=3$, $z=6$. Even there the leading $K$ chain differential has zero kernel.

Indeed the three-chain has a single exterior coefficient $f$, of physical $U$ count $60+t$. Give each singleton its induced unitary tensor norm, with the ordinary even pair normalized in the symmetric square, and use the induced symmetric or exterior product norm. Let $A_i$ replace the $i$th head by $Z$. Its adjoint performs the reverse replacement. For a cycle every $A_i f$ lies in the ideal of $Z,Z$ singletons. Since $f$ has none, the only contributing substitutions are $(i,Z)\mapsto\sqrt2(Z,Z)$. The exterior multiplication outputs for different spatial labels are orthogonal. Thus
$$
 \begin{aligned}
 \sum_{\substack{i\in\{1,2,3\}\\\text{head labels}}}\|A_i f\|^2
 &\le 2z\|f\|^2=12\|f\|^2 ,\\
 \sum_{\substack{i\in\{1,2,3\}\\\text{head labels}}}
         \big(\|A_i f\|^2-\|A_i^\dagger f\|^2\big)
 &=(60+t-3z)\|f\|^2\ge42\|f\|^2 .
 \end{aligned}
$$
The second equality is the ordinary matrix-unit commutator. Hence $f=0$. This proves vanishing in degree zero of the extended total complex.

Taking $K$ chains first gives a surjection from this degree-zero cohomology to degree zero of the extended $P,D$ complex on $K$ coinvariants. Indeed at $d=0,1$ the total last weight is $3+k+d+n\le11$, whereas positive $K$ homology requires at least $\mu_3+2\ge21$ by the shifted ordinary four-row permutation. Equivalently, lift a coinvariant cocycle in chain degree zero and remove its successive positive-chain errors in degree one. Therefore the degree-zero cohomology in coinvariants vanishes.

## The two possible incoming terms

View a true highest vector killed by the projected insertion as a degree-zero cocycle in the extended $P,D$ complex on coinvariants, concentrated at $k=j=0$. A primitive can have only
$$
               (k,j,z)=(-2,1,0),\qquad(-1,0,1)
$$
since $z=2+k$ in degree minus one.

In the first position the coefficient must be $P$ closed. Use the [separated lower block](../spin-nine/second.md#two-elementary-facts-on-the-colour-representations) with three heads and three tails. On a fixed transposed endpoint diagram, the fourth row has length at most $z+3$, hence lies fully below the first three head rows. In the $U$ highest skew diagram the upper remainders therefore occupy columns disjoint from the lower diagram. In $K$ coinvariants they contain only $W$ labels. The $P$ action is the action on the lower block alone, as seen by its adjoints $Z\to W$ on the joint kernel of $Z\to U$. The upper remainders contain at most nine entries by odd row strictness.

At $z=0$ in the lower block, every tensor slot carries $W$. The degree-one $P$ cochain has an additional $W$ factor. Closure means antisymmetry of that additional factor with every lower slot. To see this before projecting the permutation tensor, take the coefficient where just the specified slot becomes $Z$. The cochain differential symmetrizes its former entry with the additional factor. The permutation summand embeds into this tensor test equivariantly. Thus closure requires complete alternation. There are at least $t-1-9\ge4$ lower slots even without the additional factor, more than the dimension three. This term vanishes.

The second position is now $P$ closed. Only endpoint diagrams with first three rows exactly $\mu$ can contribute by $D$ to the prescribed $\lambda_0^\top$. Indeed they must contain $\mu$ and fit inside $\lambda_0^\top$ by Pieri. There is consequently no upper skew remainder. In the lower block the true $Z,W$ highest vector has $z=1$, so the lower diagram has width one and its remaining odd type is a single row. Thus $b=c=0$. With only one odd label in use there are six exterior head-head singleton columns and no odd-odd singleton. The one physical $Z$ contributes at most one more column. The three commuting head-odd columns and the momentum give at most four horizontal strips. A width of at most seven cannot reach eleven in all five rows with only four such strips. This excludes the second term and proves injectivity.

Finally, a linear arrow from the second family cannot reach the tested third-family generator: the third transposed row there would have to grow from at most eighteen to at least nineteen, even under a deletion. A constant insertion from that family to the third would require growth from sixteen to nineteen when $m=7$ goes to eight, or a fourth row growing from at most two to five in the reverse direction. Hence the injection applies in the quotient by the earlier families.
