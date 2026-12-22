# Virtual colours at the one-wall rank bound

Take the [single-wall equations](../heat.md) with precisely the [initial couplings](../initial.md). Here are three distinctions relevant to the eighth and ninth determinant orders.

* The initial hexagon fixes the ordinary gauge algebra. Genuine commuting colours give a metric of rank at most eight.
* A linear functional on colour tensors that kills each individual bracket substitution can nevertheless distinguish all metric pairings through eleven currents. This proves injectivity in gauge cohomology on the **free currents** in these orders.
* A projection of **all** reflection-even orthogonal colours to nine cyclic degree-two factors commuting with Lie substitution is impossible. The obstruction already occurs on nineteen letters. This does not rule out a projection on the smaller space obtained from actual exceptional tensors or one involving the momentum variables.

## The hexagon

Let $B$ be the nondegenerate invariant kinetic form, also used in $j$, and $a=B(U,U)/2$. Let $d$ be the dimension and $C_k=\operatorname{Tr}_{\rm ad}((\operatorname{ad}U)^k)$. Write $p,u,v$ for the tangent traces of powers two, four and six. Suppress the common labelled determinant and prefactor in the [wheel calculation](../../../../type-i/gravity/README.md#integrating-the-currents). With half the closed wheel, the necessary identity is
$$
\begin{aligned}
 &\frac{C_6}2-\frac58 C_4 p+C_2\left(\frac{u}{16}+\frac{5p^2}{32}\right)
 +\frac{248-d}{504}v
 -\left(\frac{d}{192}+\frac7{12}\right)pu
 +\left(\frac5{36}-\frac{5d}{1152}\right)p^3\\
 &\qquad =15\left((a-p/2)^3-(a-p/2)(p^2-2u)/8\right).
\end{aligned}
$$
The [six conserved waves](../../../../type-i/gravity/README.md#six-conserved-waves) isolate $v$. Next use two gauge letters and the four-vector cycle in [the second wave test](../../../../type-i/gravity/classification.md#two-tests-insensitive-to-the-quintic), then four gauge letters and two reciprocal vector rows, then six gauge letters. Thus
$$
 d=248,\qquad C_2=60a,\qquad C_4=36a^2,\qquad C_6=30a^3 .
$$
These tests apply on conserved transverse momenta. Polarization gives the identities on the algebra. The first gauge equality makes the Killing form nondegenerate. Two orthogonal simple summands would give zero mixed quartic on the left and a nonzero mixed quartic on the right. Only one summand is possible. Among complex simple Lie algebras of dimension $248$, the classical candidates require $249$ or $1+8\cdot248=1985$ to be a square. The exceptional dimensions select $E_8$.

The same argument applies to a finite-dimensional complex metric Lie superalgebra with even nondegenerate pairing, the standard supertrace wheel, and the equation required on all superpoints. Dimension and traces become superdimension and supertraces. The Killing form then has no radical. An abelian graded ideal would lie in its radical since an adjoint in that ideal sends everything into the ideal and kills it. For a minimal nonzero graded ideal, intersection with its orthogonal is either zero or the entire ideal. The second case makes the ideal abelian by invariance. The first splits the algebra orthogonally, since the orthogonal is an ideal. Induction and the mixed quartic leave one simple summand. In the finite-dimensional simple Lie superalgebra classification, the nondegenerate Killing possibilities outside the ordinary algebras are the special linear and orthosymplectic families and the small exceptional cases. Special linear superdimension is a square minus one, orthosymplectic superdimension is $b(b-1)/2$ for the superdimension $b$ of its defining module. The small exceptional algebras have total dimension below 248. The zero-Killing, odd-form and Cartan-type cases do not give a nondegenerate Killing form. This argument does not address extra matter with separate kinetic terms.

For an ordinary commuting tuple in $E_8$, use the commuting semisimple and nilpotent parts of the adjoints. The nilpotent parts are strictly triangular in a simultaneous triangularization and do not contribute to the pair traces. The semisimple parts belong to a common Cartan. Hence a single tuple has metric rank at most eight. Even arbitrary linear combinations of these evaluations miss the polarized determinant of nine pairings between two groups of nine slots.

## Virtual tests

Write $K_q$ for the kernel of evaluating formal skew vector trace products on $\mathfrak{so}_{16}$. The reflection-even restriction to this algebra is allowed on all polarized $E_8$ colour tensors. Restriction and the reflection average commute with the bracket and fix the metric up to its prescribed nonzero vector-trace multiple.

For a partition $\lambda$ write $b(\lambda)=\sum_{i>3}\lambda_i$. The [matching description](../kernel/README.md#the-commuting-part-at-eighteen) implies
$$
                    \lambda\subset K_q
                 \quad\Longrightarrow\quad
                    b(\lambda)\le 2(q-17)
$$
where inclusion means occurrence of an ordinary letter type. Indeed twist the perfect matching representation on $2q$ slots by the permutation sign, converting alternation within each skew pair to symmetry. Permuting pairs preserves the sign. The lost shapes $\rho$ on the $2q$ slots have paired rows with $\rho_1=\rho_2\ge17$. By Schur–Weyl duality a surviving type $\lambda$ of the $q$ labels requires $S_\rho V$ to occur in $S_\lambda(\operatorname{Sym}^2 V)$ in a sufficiently large auxiliary space. Split $V=U\oplus W$, $\dim U=2$. A highest vector of weight $\rho$ has at most $2(q-17)$ occurrences from $W$. In each column of $\lambda$ at most three entries can be wholly in $\operatorname{Sym}^2 U$. Every remaining entry uses at least one $W$. This proves the bound. It also separates the descendants of the type $(2^9)$ from $K_{18+j}$ for $0\le j\le3$. Each bracket substitution deletes one box and adds a vertical two-strip, lowering $b$ by at most one, and $12-j>2(1+j)$ there.

At $q=2w$ let the pairing module have one basis vector for every perfect matching on the $2w$ gauge labels. Map it to the invariant tensors of $E_8$ by inserting one $B$ per pair, then quotient by the span of all single bracket substitutions into arbitrary invariant tensors on $2w-1$ letters. **This map is injective for $w\le11$.**

The pairing module has the even-row types, each once. Those with at most eight rows are detected on a Cartan by the ordinary Gram decomposition. Every single bracket substitution vanishes there. On a type with at least nine rows, $b(\lambda)\ge12$ whereas $2(q-17)\le10$. Thus on restriction to reflection-even $\mathfrak{so}_{16}$ any putative relation with bracket substitutions holds in the formal trace algebra, by the bound. To see this, lift each lower invariant to formal traces by orthogonal invariant theory, apply the bracket there and project to the given letter type. A formal trace product containing a bracket has zero evaluation on commuting skew matrices in any dimension. On $w$ disjoint planes in dimension $2w$ the metric matchings are independent, by using exactly two occurrences of each rotation. This excludes the relation.

Dualizing gives tests selecting each individual matching while killing all bracket insertions, with no claim that these tests are actual commuting tuples. Equivalently the dual tensors can be taken invariant and killed by every pairwise bracket. Indeed a bracket on such an invariant tensor is invariant, and the invariant dual separates it by complete reducibility. The tests also kill brackets of arbitrary gauge primitives by averaging the primitive first.

All statements split on ordinary permutation modules. Substitute the odd scalar jets, tensor arbitrary vector spectators and take total translations. Testing a given pairing on two gauge waves of momenta $p_i,q_i$ gives their current symbol $(p_i+q_i)\wedge q_i$. The $q_i$ are independent after fixing the sums. Thus the [integrated gradient comparison](../current.md#integration-and-gradient-shifts) gives faithful detection of free closed currents modulo gauge boundaries at $n=8,9$, since $w=(2n+5-h)/2\le11$ for every nonzero current term of the bulk defect. Surjectivity onto the needed wall cohomology would be a further assertion.

## Nine cyclic factors before the gauge differential

For the formal cyclic factors $C_2=(\operatorname{Sym}^2 L)_L$ with $L$ free Lie, evaluation of $\operatorname{Sym}^9 C_2$ on $\mathfrak{so}_{16}$ is injective through $q=23$. This is stronger than independence of metric products as cochains. It does not provide a chain retraction.

For $q=18+j$ call the $k$ blocks of length $b\ge3$ active. Their total length is $2k+j$. The other $9-k$ blocks are pairs. Fix a prescribed active grouping of the labels. For $k\le3$ assign each active block its own $b$ coordinate axes and take consecutive elementary rotations around that cycle, in every order. Each cyclic factor expands into single vector traces. A nonzero trace on those rotations uses the entire cycle, since every axis is incident to exactly two edges. Hence these tests pick out precisely the prescribed active cycles and their individual cyclic word coefficients, by varying the orders. The embedding of $C_2$ in cyclic words is the cyclic PBW splitting. The remaining factors are all pairs since there are exactly $2(9-k)$ remaining labels. Evaluate those on arbitrary skew matrices on the unused axes. Their vector space has dimension
$$
                      \binom{16-2k-j}{2}\ge 9-k
                      \qquad(k\le3,\ j\le5).
$$
Thus every remaining matching can be isolated by orthogonal nonisotropic choices.

For $k=4,5$ there are only triples except for at most one four-cycle. Use one $\mathfrak{so}_4$ block for that cycle if present. Use commuting copies of $\mathfrak{sl}_2$, two per $\mathfrak{so}_4$ block, for the triples. Each factor is a single metric on Lie words, so mixing distinct orthogonal commuting summands gives zero even for the two ideals on the same four axes. No triple splits into shorter factors since each factor needs at least two arguments. Its invariant alternating three-tensor is nonzero. At most three four-axis blocks are used. The unused fourth block has dimension six, sufficient for at most five remaining pairs. This proves the claim for every grouping. To justify that cycles isolate the desired terms even if an alternative block assignment splits an active group, on rotations the single-trace expansion forbids a split and on a triple the length forbids it. Once the active groups are fixed, no splitting of the remaining $2(9-k)$ arguments into $9-k$ factors of size greater than two is possible.

## Why this does not give a strict nine-current projection

Consider a permutation-equivariant map from the reflection-even $\mathfrak{so}_{16}$ invariants to $\operatorname{Sym}^9 C_2$, intertwining every single Lie substitution through output length nineteen. It is necessarily **zero in length eighteen**. Thus the simplest projection after restriction cannot work for this sector. The assertion concerns this whole orthogonal module. An equivariant map on a smaller submodule need not extend to it compatibly with substitution.

The target is zero below length eighteen. Pull the map back to formal skew trace products. It kills every expression with a bracket at length eighteen, so every trace can be symmetrized. Odd lengths vanish by reversal. At nineteen a term with two brackets, nested or disjoint, also goes to zero. The completely symmetrized part of each product vanishes because some trace has odd length. The remaining terms are determined by the map at eighteen. Here the target at eighteen has independent metric pairings and at nineteen one oriented triple and eight unordered pairs. In the latter each triple is the invariant metric applied to a bracket and a singleton.

At eighteen write a product of symmetrized traces of lengths $2m_1,\ldots,2m_l$ with $\sum_i m_i=9$. Its image can only contain matchings internal to each trace. Indeed act on just one trace by an extra letter $z$ in the adjoint and sum over its slots. This is zero in the source. In the target internal pairs cancel, while a crossing pair gives a triple containing $z$. The triple and the remaining pairs recover the original matching uniquely. Thus the coefficient of every crossing matching vanishes. All internal matchings have a common coefficient $c_\mu$ for the partition $\mu=(m_1,\ldots,m_l)$ of nine. This argument requires the outgoing bracket map.

At nineteen, modulo double brackets an ordered product of letters in one trace equals its fully symmetrized product plus one half times the sum over $i<j$ of the symmetrized product with $[x_i,x_j]$ replacing those positions. This follows by averaging adjacent swaps over all orderings, since each pair is reversed in half of them. A fixed target triple contributes only from one odd trace of length $2m+1$, the remaining traces all even. For a cyclic order of its three marked positions the three choices of bracket have signs $+,+,-$, giving in total the coefficient $c_\mu/2$ with the sign of their cyclic orientation.

### Testing that the linear functional descends

Fix the output triple and pairs. A functional on formal skew traces that descends to dimension sixteen must annihilate $K_{19}$. Apply the [skew matching test](../kernel/README.md#the-commuting-part-at-eighteen) to the vector representing this functional in the orthonormal matching space. Explicitly put
$$
 J=\begin{pmatrix}0&1\\-1&0\end{pmatrix},\qquad
 \omega(t)=J\oplus tJ\oplus tJ,\qquad A_i=Y_i\omega(t),
$$
where each $Y_i$ is an arbitrary symmetric six by six matrix. A matching cycle evaluates, after the sign twist, to minus the trace of the corresponding product of $A_i$. For repeated spinors this is the product of successive skew pairings times the sign of the cyclic shift of the original $2r$ indices on an $r$-cycle, hence one minus sign per cycle. Polarization gives arbitrary $Y_i$. A functional annihilating the lost types has zero coefficients through $t^2$ in this test. Indeed every surviving paired-row shape on the 38 slots has first row at most sixteen. The product of highest Pfaffians has order at least $19-16=3$ since a Pfaffian of size $2r$ costs at least $r-1$ powers of $t$. The same bound holds after polarization.

For precision, each original matching receives the value of the functional on its skew-projected diagram. The two indices at each matrix may be interchanged, changing that value by the sign of the swap. This sign is cancelled by the sign twist on the matching. To sum over all matchings in a cycle of length $r$, sum over all $r!$ ordered lists of the vertices and multiply by $2^{r-1}/r$. Indeed each choice of incoming and outgoing flags contributes once before division by $2r$ for base point and orientation. For $r=2$ this gives the two matchings between two labels. Reversing an odd cycle changes both the trace and the sign of the output triple.

Consequently, after replacing each $c_\mu$ by the nonzero diagonal rescaling
$$
               c'_\mu=c_\mu\prod_{m\in\mu}
                       \big(-2^{2m-1}(2m-1)!\big),
$$
the test is the following. Group the eight pairs and the distinguished triple as nine objects. For each set partition of these objects into blocks, use its partition $\mu$ of nine. For an ordinary block of size $m$ use the mean trace on the $(2m)!$ orders of its labels. For the distinguished block use the trace averaged over all $(2m+1)!$ orders with the sign of the three marked labels and multiply by $2m$. This multiplier is
$$
       \frac{2^{2m}(2m)!}{2\cdot 2^{2m-1}(2m-1)!}=2m .
$$
Multiply the block values, weight by $c'_\mu$ and sum. The coefficient of $t^2$ must vanish for every choice of the symmetric matrices.

The [integer replay](virtual.py) takes thirty choices and all thirty partitions. The two matrices in each spectator pair are equal. Five independent matrix choices are used on those pairs with respective multiplicities $2,2,2,1,1$. Cyclicity fixes the first triple label at the end of the distinguished trace. The other two are alternated by their order. For each multiset, form the normalized ordered sum by appending the last label with weight its multiplicity divided by the total size. On appending the earlier of the two alternating labels when the later is present, include a minus sign. For the set partition sum choose the block containing the least remaining object, then recurse on its complement. The calculation uses $t^3=0$. All denominators are units modulo $1009$. The resulting coefficient matrix has
$$
                      \det=889\pmod {1009}.
$$
It follows that every $c'_\mu$ vanishes over characteristic zero. Each matrix multiplication in the replay has six entries per dot product bounded before multiplication by $1008$, the largest symmetrization has eighteen labels, and each partition recursion at most $256$ choices with three terms per coefficient. Signed 64-bit integers suffice. Run
~~~sh
python3 -IB virtual.py | cmp - virtual.log
~~~
