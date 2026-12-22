# Eight hard slots suffice in the full fourth-order equation

Use the [strict relative convention](../STRONG.md) at unit coupling. Let $Q=Q_g$ at $g=1$, let $C\in S^{11}_{35}$, and set $Z=R_4-QC$. Here $S$ imposes the ten integrated constant-form equations and the simultaneous Taylor cutoffs $X_{j\ge2},F_{j\ge1}$. In particular $Z$ is closed. The [closure calculation](../README.md#the-fourth-coefficient) uses the sum of the three contributions to $R_4$.

**Theorem.** $QC=R_4$ on the whole space if and only if the following three multilinear tests vanish identically. The four displayed slots are Taylor coefficients at the minimum allowed orders. In the remaining eight use unrestricted conserving momenta with arbitrary transverse vectors and closed forms.

| First slot | Next three | Hard vectors | Hard forms | Total form count |
|---|---|---:|---:|---:|
| $F_1$ | $X_2,X_2,X_2$ | 8 | 0 | 1 |
| $F_1$ | $X_2,X_2,X_2$ | 6 | 2 | 3 |
| $F_1$ | $X_2,X_2,X_2$ | 4 | 4 | 5 |

The first slot can always be fixed to $z_1\,dz_1\wedge dz_2$. Each of the three vector slots can be tested on $(p\cdot z)^2u$ with $p(u)=0$, varying $p,u$ independently in those slots. Alternatively one can use **only the five-form equation**, with the following four types.

| Soft $F_1$ | Soft $X_2$ | Hard vectors | Hard forms |
|---:|---:|---:|---:|
| 1 | 3 | 4 | 4 |
| 2 | 2 | 5 | 3 |
| 3 | 1 | 6 | 2 |
| 4 | 0 | 7 | 1 |

All tests are polynomial identities. A soft slot means insertion of the homogeneous polynomial field, or equivalently the leading wave coefficient specified below. No plane restriction is imposed on the momenta. This is an injective restriction on closed differences. Existence of $C$ remains to be decided.

## Insertion and simultaneous cutoffs

In balanced symbols take the quotient by the five total derivatives. Raising any collection of slot cutoffs simultaneously is legitimate at length at least seven if the corresponding lowest coefficients vanish individually. Here is why the [cutoff argument](../STRONG.md#application-to-the-primitive) works more than once.

Each restricted slot module is a graded truncation of a single polynomial-momentum module. For vectors take covectors modulo the momentum line, which embed by wedging with momentum. For forms use the submodule of potential coefficients annihilated by contraction with momentum. Both are torsion-free and locally free away from zero. Any finite further jet cutoff keeps these properties. Before balance the tensor product over the ground field at the common origin has depth at least the number of slots, by tensoring one nonzero-divisor per independent block. Off that origin, at a balanced point eliminate a nonzero momentum in a locally free block. Change its five coordinates to total momentum. Thus the five equations are regular there. At the origin depth is at least five, so the grade of the balance ideal is five as well, by the depth criterion at primes over that ideal. Its five generators are regular. Depth after balance is at least length minus five.

Off the common origin a cutoff at a zero momentum is an independent block condition in that chart. Projection to the lowest homogeneous part in that block amounts to setting the other momenta in balance and inserting the corresponding polynomial field. The coefficient is independent of recoil in the eliminated slot. The intersection of the separate kernels is the tensor product of the raised blocks by exactness over the ground field followed by localization. The old and raised balanced modules both have depth at least two at the common origin. Sections on its complement extend uniquely in both modules. This proves the assertion, including detection by generic hard waves. Each chart embeds the other independent blocks in free modules and has no torsion along any zero-momentum locus. Apply slot symmetries and special-linear projection after raising the cutoffs if needed.

The same regularity excludes a spurious zero from polynomial dependence on the base point. Suppose a constant-coefficient expression in the remaining slots is a divergence with polynomial coefficients in $z$. At the highest strictly positive $z$ degree the five primitives form a first Koszul cycle for total momentum. Write it as the boundary of a two-index skew tensor, then subtract its **full** divergence, including derivatives on $z$. This lowers the maximum degree without changing the original divergence. Repeating gives a constant-coefficient primitive. One may first use the untruncated hard modules and then the injection of their balanced truncations just proved. This detail is needed when evaluating a closed cochain on two polynomial fields.

## One first jet detects a closed defect at every order

For $k\ge2$ consider a closed invariant integrated cochain with the given positive cutoffs, length $m=4+2k$, weight $10k-5=5m-25$. Assume its closure holds in the full integrated complex. For fixed $A=z_1\,dz_1\wedge dz_2$, vanishing of the single insertion $\iota_A Z$ on **all** remaining inputs implies $Z=0$. This step needs no extra Ward hypothesis.

The special-linear orbit of $A$ spans $F_1$. Indeed the closed forms of order $j\ge1$ are the irreducible kernel of exterior derivative on $\operatorname{Sym}^j V^*\otimes\Lambda^2 V^*$, with diagram $(j+1,1)$, where $V$ is the coordinate vector space. The two summands in the exterior Pieri decomposition are distinguished by the derivative, nonzero on $(j,1,1)$. The divergence-free vectors of degree $j$ are likewise the single traceless summand of $\operatorname{Sym}^j V^*\otimes V$. The finite span checks for $F_1$ and $X_2$ are also in [check.py](check.py).

Raise the form cutoff to two. Evaluate the full integrated identity $QZ=0$ on two linear form fields and arbitrary other slots. In every term except their mutual bracket at least one linear form is unmerged, so that term vanishes identically. The surviving insertion is a quadratic vector, giving a constant-coefficient expression in the other slots. The polynomial-divergence argument above proves that this insertion is zero in balanced symbols. The bracket spans $X_2$ by equivariance and the nonzero example
$$
 [(z_1 dz_1\wedge dz_2),(z_3 dz_3\wedge dz_4)]
   = z_1 z_3\,\partial_{z_5}
$$
in the volume frame, up to the common bracket sign. Raise the vector cutoff to three. Now both $F_1$ and $X_2$ are individually killed. The same closure identity gives zero insertion of $[X_2,F_1]$, which spans $F_2$ since
$$
 \mathcal L_{z_3^2\partial_{z_1}}(z_1 dz_1\wedge dz_2)
 =d(z_1z_3^2)\wedge dz_2\ne0 .
$$
Raise the form cutoff to three. The bracket $[F_1,F_2]$ spans $X_3$, witnessed by replacing the coefficient $z_3$ by $z_3^2$ in the second form of the first example. Raise the vector cutoff to four. At each step closure is used on the actual fields modulo divergences, without requiring the new cutoffs to define a subcomplex.

The remaining letters have minimum weights $2\cdot3-1=5$ and $2\cdot4-2=6$. Their total weight is at least $5m>5m-25$. This proves injectivity. At fourth order even $F_{j\ge2},X_{j\ge3}$ suffice, since $3\cdot12=36>35$.

## After the first slot, four more forms suffice

At order four, the eleven-slot insertion $\iota_A Z$ satisfies the ten hard Ward equations. The commutator term inserts $(f\wedge A)^\sharp$, a traceless linear vector killed by the cutoff. The positive integrated identity $D_f Z=0$ may be evaluated on $A$ because its derivatives of order one are constant. Equivalently use the polynomial-divergence argument. No invariance of the remaining slots under changes of frame is assumed.

Suppose the four-form component of $\iota_A Z$ is zero. The [forward systems](../../third-order/constant-forms/README.md#reduction-to-finite-dimensional-tests) determine successively the components with six, eight and ten forms. The active sizes are $6,4,2$. At six, fix the five vector positions and use three choices among the six form positions. The other three form slots allow arbitrary momentum balance. Thus the previously certified joint minor with $73\,728$ columns applies. In reverse, the [wedge systems](../../third-order/constant-forms/reverse.md#reverse-equations) for two and zero forms have three and one active positions. At independent coordinate covectors their exact ranks are $192$ out of $192$ and $4$ out of $4$, as computed in [check.log](check.log). In both directions generic balance is enough. These are all possible counts, since the initial defect has odd form count. The preceding all-order result now applies.

## Four leading slots

At five forms and seven vectors the minimum weight is $5+2\cdot7=19$. The excess is $(35-19)/2=8$ derivative steps. With the first $F_1$ fixed, suppose all the entries of the second table vanish. Freeze a total of three minimum slots including the first. In the remaining nine every possible minimum insertion is zero by hypothesis. Raise all nine cutoffs simultaneously. This would require weight at least $19+2\cdot9=37$. Thus every such three-slot insertion vanishes. Repeating at two and one frozen slots gives the lower bounds $39$ and $41$. This proves vanishing on four hard forms after the first insertion, as required. Counting minimum letters in a particular density alone would not establish this statement modulo total derivatives.

## Why the three tests with identical soft field types suffice

For a rank-four constant two-form $f$ the input action
$$
 X_2\longmapsto -d\,\iota_{X_2} f
$$
surjects onto $F_1$. In coordinates with kernel the fifth direction, choose a quadratic one-form primitive of a given closed linear form and remove its fifth component by subtracting the differential of a cubic obtained by integration in that direction. Invert contraction on the first four coordinates and choose the fifth component by integrating the negative of the partial divergence. The resulting vector is divergence-free. The exact rank is $40$ in dimension $70$.

Any generic pair of pure quadratic vectors $(p\cdot z)^2u,(q\cdot z)^2v$ with $p(u)=q(v)=0$ is killed by a common such $f$. Take $p(v)q(u)\ne0$ and
$$
 f=p\wedge q+\alpha\wedge\beta,
 \qquad \alpha,\beta\in\operatorname{Ann}(u,v)
$$
with independent $\alpha,\beta$. The restrictions of $p,q$ to the span of $u,v$ are independent, so $f$ has rank four. The contractions with $u,v$ are multiples of $p,q$, respectively. The derivatives of the corresponding one-forms vanish. This works with fewer than two prescribed vectors by completing a generic pair. These pure vectors span $X_2$, and the pairwise generic condition can be removed by polynomial continuation.

Use the Ward identity with one vector to be replaced by a form and at most two other soft vectors. Choose $f$ as above to kill those other vectors. Every soft form gives a linear vector and hence zero. The designated vector can give any desired linear form by surjectivity. The only other terms act on one of the hard slots, changing the number of hard forms by one. Thus zero for given hard counts in one row implies zero in the following row whenever both adjacent counts in the preceding row vanish. At zero hard forms only count one is needed.

| Soft forms | Soft vectors | Hard form counts forced zero |
|---:|---:|---|
| 1 | 3 | $0,2,4$ by hypothesis |
| 2 | 2 | $1,3$ |
| 3 | 1 | $0,2$ |
| 4 | 0 | $1$ |

This includes the four entries of the second test. Conversely each restriction vanishes if the full equation holds.

## Coefficient extraction

Use one independent scalar $t_i$ per soft leg. In a vector slot use $u_i\exp(t_i p_i\cdot z)$ with $p_i(u_i)=0$, and in a form slot use $t_i p_i\wedge\alpha_i\exp(t_i p_i\cdot z)$. Recoil the total soft momentum against one generic hard slot with analytic transverse polarization, or against a hard form with fixed potential. Read the coefficient of $t_1^2t_2^2t_3^2t_4^2$ in the **balanced** expression. Each slot already costs two powers, so recoil and changes in hard polarizations do not affect this coefficient. For a vector this gives $(p_i\cdot z)^2u_i/2$ and for a form $(p_i\cdot z)p_i\wedge\alpha_i$. Multiply by two per vector when comparing with the unscaled polynomial fields. Take the coefficient on the full expression when its individual summands do not obey the minimum cutoffs.

With potential polarizations and transverse vectors, the original polynomial degree in momenta is $(35+24+w)/2$ at total form count $w$. The hard degrees in the first table are $22,23,24$. The [exact replay](check.py) uses only Python's standard library.

~~~sh
python3 -IB check.py | cmp - check.log
~~~

These tests apply equally after the [four-plane and puncture subtraction](../rank-four/kernel.md). They still require evaluation of the physical right side and comparison with the image of the differential.
