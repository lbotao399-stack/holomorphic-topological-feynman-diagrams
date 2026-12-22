# Seven simple factors detect the seven-form equation

At determinant order seven the bulk equation with five vectors and seven field strengths can be solved on arbitrary jets. The proof uses the full exceptional wall through determinant order six, then only its consistency identity. At order seven it is enough to restrict to seven commuting root algebras inside that one wall. All arguments take place before inverting a field strength.

## Completing determinant order six

Write $R_h,H_h$ for the bulk and wall defects at the given determinant order, with $h$ vector slots. Use the [local identity](heat.md#solving-the-equations-in-the-order-detected-at-the-wall) at unit cubic coupling. At order six the zero-vector equation is $d_g H_0=0$, with $d_g A=A^2$ on the gauge field. The one-vector equation expresses the scalar transport of $H_0$ as a gauge boundary plus the substitution of the quadratic gauge current into $R_1$. These are precisely the hypotheses of the [sixteen-letter comparison](sixteen/sixteen.md). Thus $H_0$ is a gauge boundary plus a polynomial in eight closed currents. Remove both parts by a wall and a bulk change. The [fifteen-letter comparison](sixteen/) at one vector and [shorter comparisons](current.md) at higher vector counts allow the same induction. Detection of each $R_h$ uses at most eight independent pairs. Consequently one can take **both** defects to be zero through determinant order six. The earlier [formal trace projection](projection.md) is an independent route to its bulk part.

## The equation seen on seven factors

At determinant order seven write $d_X$ for vector variation, acting by the negative Lie derivative on two-forms and by negative scalar transport on gauge fields. In the bulk this is $d_0$ at fixed form count. The wall differential is $d_X+d_g$ with the [insertion signs](heat.md#the-two-identities). The two summands anticommute by the product rule. They preserve the positive jets modulo integration by parts. All terms have $35+h$ derivatives in the gauge variables and vector variables together, counting two derivatives for every curvature current. For bulk field strengths count their two covariant slots and all additional derivatives, so substitution by a current preserves this weight.

First solve $R_1=R_3=0$. At this determinant order each component is $d_0$-closed by interior consistency, since only the vector cubic has order zero. In ordinary cochains the data are
$$
\begin{array}{c|ccc}
h & \text{vector degree including translations} & \text{form count} & \text{principal weight}\\
1 & 6 & 9 & 15\\
3 & 8 & 8 & 20\\
5 & 10 & 7 & 25
\end{array}
$$
The [extension lemma](extension.md) and [translation comparison](branch.md#translation-comparison-at-fixed-count) solve the first two. The remaining equation uses a new wall test.

Restrict to seven of the [eight orthogonal roots](projection.md#the-first-bulk-change). The corresponding copies of $\mathfrak{sl}_2$ commute and the invariant metrics agree under identification. In particular the restricted current is the sum of the seven currents, with the original restriction of $B=\operatorname{Tr}_{\rm ad}/30$ on each factor. Keep exactly the summands in which every factor occurs. Average over permutations of factors. This projection commutes with $d_X+d_g$ because a bracket is internal to a single factor. It requires no permutation symmetry of the embedding itself.

A factor that occurs has at least two letters by invariance under its constant algebra. The wall defect has total length $18$, counting both gauge and vector slots. Its differential has length $19$. There is room for at most seven current pairs once $h\ge5$, since $h+2w=19$ on the bulk defect with $w$ forms. At $h=5$ only the term with no gravitational substitutions can use all seven factors. For $h<5$ the possible bulk terms have already been killed. Thus the polarization of $R_5$ in seven independent currents is a boundary for $d_X+d_g$ on this projected complex. In the convention of a symmetric seven-linear form evaluated on the diagonal the coefficient is $7!\,t^7$, up to the common insertion sign. All terms in this identity carry the same nonzero power of $t$ after including the bulk coefficient. We show that being such a boundary implies being a boundary on seven free closed two-forms.

## The one-factor comparison

For a single factor let $C_2$ be the space of cyclic degree two from the [free Lie calculation](current.md#relative-colour-calculation) and $G$ the constant-gauge invariants on its positive jets, keeping only nonempty products. The map $C_2\to G$ evaluates a metric on two Lie words. It intertwines gauge differential, vector transport and translations. At gauge length $q$ its ranks are
$$
\begin{array}{c|rrrr}
q&2&3&4&5\\
\dim C_2 &1&1&2&6\\
\dim G\ \text{on colour labels} &1&1&3&6\\
\operatorname{rank}&1&1&2&6 .
\end{array}
$$
Here every entry refers to multilinear colour modules before substituting jets. Move the last input outside by invariance of the metric. Jacobi gives a spanning set of $(q-2)!$ right-nested brackets with the penultimate input innermost. In the three-dimensional orthogonal model of $\mathfrak{sl}_2$ the bracket is the cross product up to a common nonzero scalar. At four letters the two independent differences of the three metric pairings give the image. At five the [six nested brackets](small.py) give a minor of determinant $2$ in cross-product units. The full dimensions follow by tensoring spin one successively, with spin $j$ giving spins $|j-1|$ through $j+1$ in unit steps. Thus the kernel first becomes possible at six, and the quotient by the image first occurs at four and is zero at five.

Below the tensor products are over separate factors with their jet signs. The vector slots and total translation quotient are applied **once** to the entire product. Every image, kernel and filtration quotient in the colour argument splits at fixed lengths by permutation equivariance over characteristic zero. The same statements therefore hold with the other slots, total translations, special-linear invariants and the factor permutation average.

## The kernel and the cokernel

Use the map $C_2^{\otimes 7}\to G^{\otimes 7}$. We need the following two vanishings in total length, with factor permutations imposed,
$$
 H^{18}(\operatorname{coker})=0,\qquad H^{19}(\ker)=0 .
$$
Here the differential is $d_X+d_g$. In the cokernel filter by at most $b$ factors outside the one-factor image. In the kernel filter by at least $b$ factors in the single-factor kernel. The associated pieces have $b\ge1$ marked factors, each a single cokernel or a single kernel respectively. Every other factor is the one-factor image. Choose a marked subset and take invariants under the permutations preserving it. This computes the full average over its orbit.

Filter next by a lower bound on the total length $r$ of the marked factors. Their gauge differential increases $r$, so the preserving complex treats their $r$ entries as labelled positive scalar jets with the appropriate colour permutation projection. Filter this complex by vector degree and take the gauge differential of the unmarked factors first.

In the cokernel the marked factors each need at least four letters. At total length $18$ the remaining excess above two per unmarked factor is at most $18-4b-2(7-b)=4-2b$. In the kernel at total length $19$ it is at most $19-6b-2(7-b)=5-4b$. These bounds include all vector slots. In particular the unmarked gauge lengths needed through the outgoing gauge map are at most five per factor. They agree with $C_2$ there. Use the **full** cyclic complex to compute this cohomology, then compare the three neighboring terms in the given lengths. The [cyclic and translation proof](current.md) includes the positive scalar spectators. The total translation weight is $5(7+h)$ after writing each vector as a closed four-form. Thus positive translation homology vanishes before and after the gauge calculation. The result is exactly one free closed current per unmarked factor at its minimum length. This inclusion commutes with $d_X$. The currents are even, so the $7-b$ current slots are symmetric.

The only possible entries in the two total degrees are consequently as follows.

| Quotient or kernel | Marked gauge lengths | Symmetric currents | Vector degree | Vanishing |
|---|---|---:|---:|---|
| Cokernel | 4 | 6 | 2 | [Two-vector calculation](isotropy.md) |
| Cokernel | 6 | 6 | 0 | [Darboux calculation](darboux.md) |
| Cokernel | 4, 4 | 5 | 0 | [Darboux calculation](darboux.md) |
| Kernel | 6 | 6 | 1 | [One-vector calculation](isotropy7.md) |
| Kernel | 7 | 6 | 0 | [Darboux calculation](darboux.md) |

Each cited calculation uses the required vector degree and **arbitrary** marked scalar arguments, before imposing their colour projections. This proves both vanishings. All filtrations are finite at fixed total length and derivative weight.

## Return to the bulk

The exact sequence of the image inside the target gives injectivity in degree nineteen using the cokernel vanishing. The exact sequence of the kernel inside the source gives injectivity in the same degree using the kernel vanishing. On the source, taking gauge cohomology first now leaves exactly the symmetric free-current complex in gauge length fourteen in every vector degree. The resulting identification with vector cohomology is induced by the current inclusion. The polarized $R_5$ therefore has a $d_0$ primitive in four vector and seven form slots. Set the seven arguments equal, removing the polarization factor. No Cartan restriction remains on the resulting polynomial identity.

Together with the two initial changes this solves the bulk equations at $(n,h)=(7,1),(7,3),(7,5)$ in the notation of the [wall grading](heat.md#solving-the-equations-in-the-order-detected-at-the-wall). The projection proves no vanishing of the entire seventh-order wall defect. The [return to the physical branch](../fourth.md) needs exactly these three components at determinant order seven.
