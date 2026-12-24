# The marked equation at generic transverse weights

For Hamiltonians $L$ on the formal plane modulo constants, including translations, and $E=-pq$, at weight 74 we obtain
$$
                          \dim H^{13}(L,E)_{74}\le3520 .
$$
In the [simultaneous two-center problem](../plane-thirteen-glue/) the remaining upper bound drops from 199 to 68. The key step is to apply the **full** marked differential on a localization that still admits its transverse bracket. Only after that step can the test be reduced to insertion of a Witt field.

## Localizing the two-transverse bracket

Let $Z$ be the last homogeneous six-transverse term of degree thirteen at four tails. Its $5+1$ projection is zero. The [marked map](../plane-thirteen-six/#insertion-and-marking) $J$ takes the transverse differential, restricts the extra argument to a quadratic and retains five tails. Its image on $Z$ must be exact. The term fusing two transverse arguments lowers active degree by one. For a two-center class this term cannot be discarded on the original complex.

Before imposing the moments use the six variables $u_i$ dual to vertical powers. In the source invert all sums
$$
                      \sum_{i\in I}u_i,\qquad 2\le |I|\le4 .
$$
In the target invert all nonempty proper subset sums. The total trace is not inverted. Use graded localizations, taking the required Euler component after localization. The active differential and the preserving Witt differential extend by multiplication and the quotient rule.

To see that $J$ extends from this source to this target, write a transverse argument as $f(p)q^{j+2}/(j+2)!$. For input indices $j,k$ the output index is $r=j+k+1$. The Poisson bracket coefficients on $f'g$ and $fg'$ are respectively
$$
                     \binom{r+2}{j+2},\qquad -\binom{r+2}{k+2}.
$$
Write $s,t$ for the input weights in this paragraph. On an old generating coefficient $H(U)$ put $F(U)=U^2H(U)$. Summing the first coefficient on $s^j t^k$ gives
$$
                 \frac{F(s+t)-F(s)-F(t)-sF'(t)}{s^2t}.           \tag{1}
$$
Indeed on $H=U^r$ the three removed terms have exponents $r+2,0,1$ of $s$. The other coefficient is minus (1) with $s,t$ exchanged.

When both inputs are unmarked, one old slot is occupied by the mark and its weight is zero. The other old weights are four unchanged ones and one of $s+t,s,t$. When the mark itself is fused, set $t=0$ by taking the constant coefficient. The two expressions before the relative minus sign become
$$
                  \frac{F'(s)-2sH(0)}{s^2},\qquad
                  \frac{F''(s)/2-H(0)}{s}.
$$
Here the old weights consist of five unchanged ones and $s$ or zero. For the horizontal bracket they are the original weights or five unchanged ones with a zero in the remaining slot. In all cases a sum of two to four old weights is a sum of one to five distinct target weights. Thus every old denominator is invertible on the target. Horizontal differentiation of position and tail factors leaves these substitutions unchanged.

The cochain identities continue to hold. Before imposing the Euler constraint, each identity at a fixed input uses only finitely many derivatives of the coefficient at finitely many substitutions. This includes differentiation of the substituted weights by the Witt action. At a generic target point a polynomial can match these finite jets of a rational coefficient by the Chinese remainder theorem, including the points permuted by alternation. Apply the polynomial identity there. This proves the rational identity, also for the tail filtration and after imposing the relative condition. The Euler grading is preserved because (1) lowers weight degree by one and the other operations are homogeneous. In particular an exact image in the original target is still exact in the localized target.

## Why the direct insertion suffices here

In the source localization the only proper split that survives on the trace-zero moment ring is $5+1$. Indeed a split into two nonsingletons forces a forbidden subset sum to vanish, as does any split with two singleton blocks. For each choice of the singleton the parent five-label moment ring now has only the full collision. A further singleton would make a two-label sum zero. The ideals of two different singleton restrictions are comaximal since $u_i+u_j$ is invertible. Hence restriction to the sum of these splits is surjective, with kernel the full collision module by the [moment-ring comparison](../plane-thirteen-six/#positions-and-restrictions). These assertions hold for the nonreduced rings by exactness of localization, and the Chinese remainder map is homogeneous.

Apply the corresponding exact sequence of Čech and Witt complexes. Since $Z$ has zero projection on every $5+1$ system, its localized class lifts from the full collision. The active cohomology of that module is concentrated in degree one. Consequently it has a representative through active degree one, by the [active truncation](../plane-thirteen-six/#detecting-a-class-on-at-most-two-centers). In the target localization the entire moment ring is supported on the full collision. Its active cohomology likewise occurs only in degree one. The two-transverse bracket now drops out of the induced map, since its image on this representative has active degree zero. The exchange part of the horizontal bracket vanishes by the [active determinant](../plane-witt-pair.md#the-leading-map-on-active-cohomology). On the target it contains
$$
                     \prod_{j\ne i}(x_i-x_j),
$$
whose product with the unit $u_i$ is zero by the moments. Only the direct insertion remains.

Now invert the singleton sums in the ordinary source as well. In the [relative Čech representation](../plane-thirteen-glue/#a-relative-čech-complex) all punctured terms vanish, leaving the polynomial 1-cochain $A_0$ on the generic collision. Its cohomology class agrees there with the localized lift above. The direct insertion is weight-linear and kills ordinary boundaries in this degree by the [centered insertion calculation](../plane-thirteen-collision/#centered-differential). The proof uses precisely the moment identities and the invertibility of each $u_i$. The marked target at total degree fourteen has positive Witt degree zero after translation, with no preceding cochain. Thus the necessary equations on the **generic** restriction of $A_0$ are
$$
                         \mathrm d A_0=0,\qquad J_{\rm direct} A_0=0 .
$$
This argument makes no identification of the marked differential on the original two-center Čech complex with direct insertion.

## Joint rank

Use the same boundary coordinates as in the [Laurent recurrence](../plane-thirteen-glue/#laurent-recurrence), now through centered degree four. The four free coordinates $G_d$, $d=1,2,3,4$, have weight degree 41. Enlarge each to the full invariant moment quotient in its degree. Their total dimension is
$$
                       1159+2439+3951+5349=12898 .
$$
Keep the same 534 Laurent parameters $b_\pi$ after the negative-power conditions. Impose simultaneously
$$
         G_d|_{51}=0,\qquad G_d|_\pi=R_{\pi,d} b_\pi\quad(\pi=42,33).
$$
Use 210, 330 and 250 weight samples for the three shapes respectively, retaining all internal orders in the restriction. Here the products of six weights are kept on the Laurent sides. The sign of all Laurent columns may be reversed together.

On the same $G_d$ impose the [generic compatibility equations](../plane-thirteen-collision/#four-compatibility-equations) after elimination. The marked rows list the extra exponent first, the ordinary rows give the Witt tuple. The number of weight samples is for each row separately.
$$
\begin{array}{r|c|c|r|r}
d&\text{mark or Witt}&\text{tails}&\text{samples}&\text{rows per sample}\\\hline
7&0&(0,1,2,3,6)&120&15\\
8&0&(0,1,2,3,7)&102&9\\
8&0&(0,1,2,4,6)&102&9\\
9&(2,5)&(1,2,3,6)&90&4\\
9&0&(0,1,2,3,8)&90&4\\
10&(2,5)&(1,2,3,7)&55&1
\end{array}
$$
The [same complete intersection test](../plane-thirteen-collision/#testing-the-free-coefficients) applies through order ten. In the degree-ten rows the powers of centered positions use repeated modular multiplication. The integer sums for ordered subsequences have at most $2^9$ terms with factors at most 250 after reduction, and the final contractions have at most 286 such terms. All chosen minors used to solve for cochain coordinates and represent the moment quotients lift from the test prime 251. In particular the normalized coordinates $G_d$ agree before and after localization, because their defining minors use only the increment-zero scalar matrices.

The [replay](check.py) constructs a matrix with 24841 rows and $29637+534$ tested columns. The [rank](check.log) modulo 251 is at least 13364. The invariant columns need only give a lower bound on rank, since the ambient domain has dimension at most $12898+534=13432$. If the four actual coefficients and the Laurent tuple vanish, the two-center projections vanish by the Laurent recurrence and the remaining class vanishes by the [pure collision result](../plane-thirteen-collision/). Thus the contribution of this step is at most $13432-13364=68$. With the other [successive bounds](../plane-thirteen-three/),
$$
                         (23+792)+(14+96+203)+2324+68=3520 .
$$
This is an upper bound on the full plane group. It does not show that any of these 68 dimensions survive.

Run with Python, NumPy, python-flint and a C++20 compiler.
~~~sh
python3 -IB check.py | cmp - check.log
~~~
