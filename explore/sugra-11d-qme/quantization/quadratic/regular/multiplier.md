# The degree-five generator through the first curvature variation

On the [regular frame](frame.md#the-two-even-substitutions), the [closed degree-five generator](cube.md#exactness-after-the-curvature-substitution) extends through first order in $\epsilon$ for the [varied scalar differential](lower.md#both-terms-of-the-degree-five-coefficient). The correction is a polynomial multiplier. In particular it acts on the Laurent module with support in $f=Y_{0,1}$.

## The regular scalar group

Use the [scalar differential](../../odd/regular.md#the-scalar-differential) with both translations, omitting $A_{1,0}$. For multipliers keep all nonnegative powers of $f$, with no support shift. At $T=2$ and ordinary degree $d=8$ the principal weight is ten and the excess is $e=10-d=2$. The scalar cohomology vanishes in this degree.

Indeed, use the [letter weights](../../odd/regular.md#the-triplet) and the [index sums](pairs.md#weight-bounds-and-filtrations). Let $n$ count exterior factors, $b$ those of species $D$, and $L$ the commuting factors $Y$. Write $V$ for the sum of first indices, $m$ for the sum of exterior second indices and $W_0$ for the sum of commuting second indices. At total weights $(e,S,P)=(e,10,0)$,
$$
  2V=3n-2b+e-8,\qquad V+W_0=n+2,\qquad 4(m-L)=n+e-4.
$$
At $e=2$ this gives $n=2\bmod 4$. Since $L\le W_0$,
$$
 \sum_{\substack{(i,j)\ {\rm exterior\ letters}\\{\rm both\ species}}}
 (i+2j-\mathbf1_D)\le V+2m-b\le n+6 ,
$$
where $\mathbf1_D$ equals one on species $D$ and zero on $A$. The ten smallest costs of distinct letters are $-1,0,0,1,1,2,2,2,2,3$, of sum twelve. Every later cost is at least three. For $n\ge14$ we have $12+3(n-10)>n+6$.

For the incoming and outgoing spaces use $(n-1,e+1)$ and $(n+1,e-1)$ respectively. Order exterior letters first by species and then by the two indices. The [calculation](multiplier.py) uses the [full action on each letter](../../odd/regular.py) and the graded product rule, with regular powers retained throughout. Its ranks modulo $1009$ are
$$
\begin{array}{c|rrr|rr}
 n&\text{source}&\text{middle}&\text{target}&\text{incoming}&\text{outgoing}\\ \hline
  2&0&7&39&0&7\\
  6&1073&1016&595&592&424\\
 10&291&31&1&30&1
\end{array}
$$
The denominators from the lift recursion are units at this prime by the index bounds. The two maps compose to zero on torus invariants, also checked on every source column. Each sum of rank lower bounds exhausts the middle dimension over the rationals. The undeformed differential after the two substitutions has this scalar action as its exterior-count-one increment. Its other terms strictly increase the count further. Subtracting full differentials of the successive primitives proves the assertion after both substitutions.

## Applying the vanishing

Keep $e'_5$ with its varied differential $\Omega_{\sigma}(\epsilon)^3$ after the two substitutions, varying the root as well. Apply the varied differential to the [undeformed corrected generator (2)](cube.md#exactness-after-the-curvature-substitution), modulo $\epsilon^2$. The constant term vanishes. The coefficient of $\epsilon$ is a regular scalar, closed for the undeformed substituted differential by the square-zero identity. Its weight and degree are ten and eight, since $\epsilon$ has weight $-10$ and degree $-2$. The calculation above supplies a scalar primitive of degree seven. Subtract $\epsilon$ times this primitive from the generator. The result is closed modulo $\epsilon^2$ and has the same pure degree-five group coefficient. This uses the regular scalar algebra before it acts on supported coefficients.

Run `python3 -IB multiplier.py | cmp - multiplier.log` in this directory for the [rank check](multiplier.log).
