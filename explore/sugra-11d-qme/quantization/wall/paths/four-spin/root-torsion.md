# Torsion on a single momentum axis

At a root of the binary insertion use the [local single-axis complex](axis-local.md). Write $q$ for the number of open letters, $\ell$ for the residual momentum order and $p$ for the number of nonempty paths. The closed currents carry all their jets independently. In the physical permutation sign **there is no root torsion at any even $q$ or at $q<7$**. This includes $\ell=0$ and applies with arbitrary currents.

## Truncating the path count

Take the [exterior first-jet projection](lattice.md#from-the-open-calculation-to-principal-parts) at a root of axis $i$, in its eigenline frame with local parameter $t$. On the resulting words the differential is
$$
               (H_i-2tX_i)\cdot\partial_P .
$$
Here $X_i$ creates a singleton on axis $i$ and $H_i$ joins one fresh letter to an old word. Both terms increase $q$ by one and decrease $\ell$ by one. The grading $p-j$ on the coefficient of $t^j$ is preserved. Work in a fixed spatial degree and complete at the root, where the finite torsion is unchanged. The decomposition by this grading is coefficientwise. Each complex at grade $w$ is finite and obtained by setting $t=1$ and retaining just $p\ge w$. Indeed the coefficient of a word of path count $p$ is then the coefficient of $t^{p-w}$.

At $t=1$ the full complex is exact in positive momentum order by [the singleton contraction](local.md#local-calculation) with the path filtration. In degree $\ell=0$ it has the generic first-jet quotient. Multiplication by $t$ in the original complex is the inclusion of the truncation $p\ge w$ in $p\ge w-1$. At $w\le0$ these are the identity on the full complex. Thus torsion at grade $w$ is the kernel of the map from the cohomology of $p\ge w$ to that of the full complex. By the long exact sequence this is precisely the cohomology of the **quotient** $p<w$ in degree $q-1$, momentum order $\ell+1$. The preceding full cohomology vanishes since $\ell+1>0$.

## Filling the empty factors

In the [unit join rule](lattice.md#colour-coefficients) the odd words in the two species directions perpendicular to axis $i$ have zero join with the fresh letter. Freeze these factors, say $k_3$ triples and $k_5$ quintuples, and write $k=k_3+k_5$. The other words have one species in each length from one through five. A fresh letter on this part acts by exterior multiplication on each word, with the graded permutation sign. There is also the singleton creation term.

Set $b=w-1-k$. For $b<0$ there are no terms. For $b\ge0$ fill the unused places with even empty factors. With $E$ the five-dimensional spatial derivative space, the remaining word complex as a vector space becomes
$$
           \operatorname{Sym}_{\rm gr}^{b}(\Lambda^\bullet E)
                        \otimes\operatorname{Sym} E ,
$$
where the last factor records the momentum $P$ and the graded permutation on the first $b$ factors uses exterior degree modulo two. On $a$ nonempty places the operation of wedging on each of the $b$ factors has exactly the given join action and a creation coefficient $b-a$. Rescale the identification in degree $a$ by $c_a$ with $c_0=1$, $-2c_{a+1}=(b-a)c_a$ for $a<b$. This intertwines the original differential with the sum of the wedge operations followed by momentum differentiation. At $a=b$ the quotient already discards creation.

For $b>0$ pass first to ordered factors. They give $\Lambda^\bullet(E^{\oplus b})$ with wedge by the diagonal copy of $E$. Take the projection back to $E$ by averaging the $b$ components. Contraction by its dual, multiplied by $P$, has anticommutator with the differential equal to the momentum degree plus the exterior degree in the diagonal copy. Divide on each positive eigenspace. This contraction is permutation equivariant and in particular proves exactness at momentum order $\ell+1$. It works also at the two ends of the exterior range.

For $b=0$ the quotient contains just the frozen words times a momentum polynomial. Consequently the only torsion is
$$
          w=k+1,\qquad q=1+3k_3+5k_5,\qquad
          \operatorname{Sym}^{\ell+1}E
$$
tensored with the frozen perpendicular words. It is killed by one power of $t$, because the next lower grade has $b<0$. Explicitly the connecting map takes the momentum derivative of the polynomial contracted with the active singleton, up to the factor $-2$. The series decomposition creates no extra torsion, since the lower grades have already stabilized and the path count is bounded.

## Permutation sign

Use a quarter turn in an equal-sign pair avoiding the eliminated momentum, as in [the root calculation](sections-pair.md#one-or-three-open-letters-at-a-root). It leaves the active momentum and singleton fixed. The first rotation on the torsion, now represented at $p=w=k+1$ modulo $t$, has eigenvalue $\exp(\pm\mathrm i(p-9)\pi/2)$. The second rotation moves the perpendicular species by a quarter turn. A pure quaternionic half turn about $i$ on the second rotation has permutation sign $+1$, preserves the momentum and acts on the perpendicular words by $(-1)^k$. This requires $k$ even. Equivalently compare the two equal-sign quarter turns with opposite second rotations. In applying a permutation changing the eliminated slot one may first pass to the open spatial filtration and the exterior first-jet projection. A total derivative on a closed factor lowers the open degree. On an open word it gives a higher jet and projects to zero. Thus these momentum comparisons do not alter the indicated graded sign calculation.

For $k=0$ the first multiplier is one and the required transposition sign is absent. Hence $k\ge2$ is even, proving the assertion. In particular at $q=7$ the only torsion before the remaining projections is two perpendicular exterior triples with the single symmetric factor displayed above. Each perpendicular species has only one exterior quintuple since the spatial dimension is five and each such word is odd. The only possible open counts through nineteen are therefore
$$
                     q=7,9,11,13,15,17,19 .
$$
The argument is local over the parameter ring and uses the actual root differential. Specializing $t$ to zero before cohomology would discard the creation relations used in the truncation.
