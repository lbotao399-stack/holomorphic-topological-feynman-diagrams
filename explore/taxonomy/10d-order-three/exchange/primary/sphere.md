# The cubic fixed by the two-primary disk

Use the flat, divergence-free primary sector in five complex dimensions. The open ghost is $c$, with $Q_0 c=-c^2$ as in the [bare calculation](../../ce/README.md). The annulus sign is the measured [two-disk exchange](../README.md#the-two-disk-vertex). We use the odd polyvector variables $\eta_i$ of [the primary disk calculation](../../../../../subject/physics/d8/exchange/disk.md#linear-disk), now in five directions, with coefficients on the left. The following computation keeps the disk factors explicit. In particular it does not extract an absolute sign for a single disk from the product of two disks.

## Currents and the annulus sign

Let $\mu_k$ be a primary polyvector of rank $k$, with coefficient parity $k$ so the whole polyvector is even. Use $\operatorname{Tr}$ for integration and extraction of $\eta_1\cdots\eta_5$, and $\operatorname{tr}$ for the defining matrix trace or supertrace. The divergence is $\partial_\Omega=\partial_i\partial_{\eta_i}$ with left odd derivative in the dual slot. Write $\theta_i=\partial_i c$. For increasing coordinate subsets $I$, use $\theta_{[I]}$ for the antisymmetrized product with averaging factorial and $\epsilon(I,I^c)$ for the orientation sign. The first disks are $d_k\operatorname{Tr}(\mu_k J_k)$, where
$$
 J_k=\frac{(-1)^k}{k+1}
 \sum_{\substack{I\subseteq\{1,\ldots,5\}\\ |I|=k\ \text{coordinate subsets}}}
 \epsilon(I,I^c)\operatorname{tr}(c\,\theta_{[I]})\eta_{I^c}.
$$
This means $d_k\operatorname{tr}(c\,\mu_k^I\theta_{[I]})/(k+1)$ on a single ordered component. The factor $1/(k+1)$ is the cyclic tensor to Hamiltonian map of [Costello–Li, (†) preceding Lemma 2.1.2](https://arxiv.org/pdf/1505.06703#page=25). The simplex and the alternating operation are those of their Definition 3.1.3. The rank factors $d_k$ include the conversion to the stripped annulus units.

For $1\le r\le5$,
$$
 \partial_\Omega J_{r-1}=\Phi_r=
 (-1)^r\sum_{\substack{I\subseteq\{1,\ldots,5\}\\ |I|=r\ \text{coordinate subsets}}}
 \epsilon(I,I^c)\operatorname{tr}(\theta_{[I]})\eta_{I^c},
 \qquad \partial_\Omega J_5=0 .
$$
The left derivative passes $r$ odd coefficients. Terms containing second derivatives cancel by antisymmetry, and the $r$ placements of the new first derivative cancel the cyclic denominator. On one diagonal colour the complete list of $\Phi_r$ is the positive-derivative part of $\prod_{i=1}^5(\eta_i-\theta_i)$ in increasing order. Top extraction after multiplication by this product evaluates an even polyvector at $\eta=\theta$.

Denote the closed bracket multiplier by $\sigma$ in the convention that its value on two Hamiltonians with even polyvector currents $A,B$ is $\sigma\operatorname{Tr}(A\,\partial_\Omega B)$. This records the common kernel and the sign of reducing to these jets. For the ordered split $r+s=6$ of six odd open waves, the polarized top coefficient of $J_{r-1}\Phi_s$ is
$$
 \frac{(-1)^{r-1}}{r}
 \sum_{\substack{1\le j\le r\\\text{spectator choices}}}
 (-1)^{j-1}
 \det(p_1,\ldots,\widehat p_j,\ldots,p_6)
 =(-1)^r\det(p_1,\ldots,p_5).
$$
Indeed the first current has $s$ odd polyvector variables, so moving the second trace through it gives $(-1)^s$ and cancels the explicit sign of $\Phi_s$. The complementary orientations give the determinant in the displayed order. Conservation gives sign $(-1)^{6-j}$ for the omitted column. The reverse ordered split has the same polarized value after exchanging blocks with its exterior sign, canceling the factor $1/2$ in the half-bracket.

The required coefficients per unordered colour split are $+1,-1,+1$ for $r=1,2,3$. Therefore in these conventions
$$
                      \sigma d_i d_{4-i}=-1,\qquad 0\le i\le4.               \tag{1}
$$

## Projecting the two-primary equation

Write the symmetric sphere coefficients as $g_{ijk}$ in
$$
 \frac1{3!}\sum_{\substack{i+j+k=5\\\text{ordered polyvector ranks}}}
     g_{ijk}\operatorname{Tr}(\mu_i\mu_j\mu_k).
$$
These are all allowed sphere cubics. The primary scaling and field grading give total rank five and no derivatives. Special-linear invariance then gives the volume pairing on the three exterior powers. This is the primary restriction of the argument in [Costello–Li, §8](https://arxiv.org/pdf/1505.06703#page=85).

Take two independently labelled divergence-free primaries $\mu_i,\nu_j$ with $1\le i+j\le5$, so $k=5-i-j\le4$. Evaluate the one-trace equation on a single even diagonal projector. The variation of a first disk in an open slot is $d_i\mu_i(\theta)$ there. Integrating by parts a varied derivative gives the same expression as varying the spectator, since derivatives of the polyvector give its divergence and second derivatives of $c$ cancel. Thus all $i+1$ contributions coincide. The open sewing of two first disks has the minus sign fixed by $\operatorname{tr}(c^3)/3$ acting as $-c^2$. The closed sewing of the cubic with the first disk uses $\Phi_{i+j}$, with the preceding top-extraction identity. The sum on this projector is exactly
$$
 \big(-d_i d_j+\sigma g_{ijk}d_{4-k}\big)\mu_i(\theta)\nu_j(\theta).
$$
The unknown second disk contributes a classical open boundary, zero on these commuting inputs. The test is nonzero on the coefficient being compared. Use the first $i+j$ coordinate momenta for the open waves. Take $\mu_i$ on the first $i$ coordinate vectors and $\nu_j$ on the next $j$ vectors. Give each primary the negative sum of the other block's momenta. This enforces conservation and both divergence constraints and gives unit exterior coefficient. When a block is empty the construction still works, including a rank-five field at zero momentum. For two scalars the trace of the identity instead occurs and vanishes on the balanced stack.

Combining with (1) now gives, for every unordered triple,
$$
 \boxed{\quad \sigma g_{ijk} d_{4-k}=d_i d_j,\qquad
           g_{ijk}=-d_i d_j d_k .\quad}                                  \tag{2}
$$
The first equality uses $k\le4$, always obtainable by permuting the triple. The pair $(0,5)$ tests $(0,0,5)$. The disk with rank five has no internal closed divergence of its own, but its external coupling enters this test.

Equivalently the resulting Hamiltonian is the source $+\operatorname{Tr}(\alpha_0^3)/3!$ with each component $\alpha_0^i=-d_i\mu_i$ in the above stripped, left-coefficient convention. Under this identification the bracket multiplier on every paired rank is $-1$ by (1), and the first disks have multiplier $-1$. This identity specifies the conversion using the given disks. It does not choose a square root of the annulus coupling. Reversing the entire closed field reverses both the cubic and each one-primary disk.

## Higher tree disks with the same cubic

For the classical primary sphere and disk equations one may set the higher spheres to zero. On divergence-free primaries the closed vector field is the divergence of the product, or the suspended Schouten bracket. The cubic obeys the closed master equation directly. For example the possible integrated quartic is a multiple of $\operatorname{Tr}(\alpha_0^2\partial_\Omega(\alpha_0^2))$, which equals $\operatorname{Tr}(\partial_\Omega(\alpha_0^4))/6=0$ since $\partial_\Omega$ has order two and $\partial_\Omega\alpha_0=0$. Also the source genus-zero condition on descendants is $\sum_{\substack{i=1,\ldots,n\\\text{bulk marks}}} k_i=n-3$, leaving only the cubic when all descendant levels vanish.

Here is a sign check of the compatible higher disks. Use [Willwacher, Theorem 3, equation (2), Definitions 13–18 and Proposition 27](https://arxiv.org/abs/0806.4095) with constant volume. The graph relations are polynomial identities of finite jets for each Taylor arity and fixed ranks. They complexify and apply to holomorphic jets with the same constant volume. Every tadpole evaluates a divergence, and the powers of the descendant parameter are zero. Thus the ordinary graph weights remain. Tensoring the ordered open output with the ordered matrix product preserves all insertion identities by associativity.

For $m$ labelled primary inputs $x_i$ of ranks $k_i$ let $U_m$ denote the source Taylor map. Its ordered open operation has $n=2+\sum_{\substack{i=1,\ldots,m\\\text{primary inputs}}}(k_i-2)$ arguments before adding the spectator. For $m=1$ its coefficient relative to alternating multiderivation with the averaging factorial is $(-1)^{k(k-1)/2}$. Indeed with the interior point at the centre and boundary reference fixed, the edge differentials occur in order $d\phi_1\cdots d\phi_k$, whereas Definition 15 orients the remaining simplex by $d\phi_k\cdots d\phi_1$. The overall one-vertex sign is fixed by $U_1$ on a vector field in Proposition 27. The simplex volume gives $1/k!$ for the ordered tensor, with the star orderings and component convention of Remark 14.

Accordingly use the Taylor multiplier
$$
 \prod_{\substack{1\le j\le m\\\text{input labels}}} a_{k_j},
 \qquad a_k=(-1)^{k(k-1)/2}d_k .
$$
For the signs take independent parameters $\lambda_i$ of parity $k_i$ before their ordinary polyvectors $x_i$. Place the product of these parameters to the left of the open operation, and place the spectator $c$ to the left of that product inside the trace. Divide the cyclic Hamiltonian by $n+1$, and use the Taylor factorial $m!$ before polarization. Include $U_0$ as ordinary multiplication. Write $F(c)$ for the sum of the resulting open operations before adding the spectator, so the open vector field is $-F(c)$.

The signed insertion of the operation on a block $J$ into the one on $I$ has overall sign $-(-1)^{\sum_{\substack{i\in I\\\text{outer inputs}}}k_i}$ in the variation of $F$, besides the Koszul permutation of the primary parameters. Indeed crossing the earlier odd open fields and then moving the inserted parameters past them gives the Gerstenhaber position sign $(-1)^{(l-1)(n_J-1)}$ at position $l$. This is minus the right side of Willwacher's (2). For the other side use the product $x_i\bullet x_j$ of his §2.1, the contraction of one vector of the first polyvector against the derivative of the second. On a pair of inputs,
$$
 \partial_\Omega(\lambda_i x_i\lambda_j x_j)
 =(-1)^{k_i k_j+k_i+k_j}\lambda_i\lambda_j
    \big(x_i\bullet x_j+(-1)^{k_i k_j}x_j\bullet x_i\big).
$$
The signs come from moving $\lambda_j$ past $x_i$ and the left odd derivative past both parameters. For $1\le i+j\le5$, now using $i,j$ as ranks, (2) gives
$$
 \sigma g_{i,j,5-i-j}(-1)^{ij+i+j} a_{i+j-1}=-a_i a_j .
$$
This is exactly the minus sign of the ordered bullet term on the left of the source equation (2). For total rank zero the bullet is zero. Above five the paired bullet sum is zero by divergence of the zero product. Thus the two variations of $F$ cancel. Passing back to the cyclic Hamiltonian gives the one-boundary equation, since a term with open slots is recovered by the spectator formula. Terms from open sewing with no surviving open slot have an empty trace and vanish at superdimension zero.

## Positivity of the tree disks

For $m\ge2$ and $n\ge1$, a non-spectator open slot with zero momentum kills the vertex. Any graph having an incoming edge at that boundary point evaluates to zero. Otherwise its weight form omits that point, so cannot have top degree. Cyclicity gives the same assertion for the spectator.

For $n=0$ the single open slot is the angular reference point itself. A zero momentum at that slot makes the bulk momenta sum to zero. At each bulk vertex change the angular reference to another **interior** point. By the angle formula (6) this subtracts a common one-form from all the outgoing edge one-forms there. After summing the destinations of the outgoing edge, this change contracts the bulk input with the sum of the other bulk momenta. That is minus its own momentum, giving zero by divergence-freeness. In this argument repeated destinations can be included because they vanish by antisymmetry, and the missing self-destination also vanishes by divergence. Equivalently at each source sum all outgoing momenta tensored with their angle one-forms before taking the alternating product. The summed form after the replacement is pulled back from the configuration of interior points alone. There are at least two such points, so the quotient by disk automorphisms has dimension $2m-3$. The required form degree is $2m-2$, proving zero also in this case.

These are identities modulo conservation and the closed constraints. The same argument on jets uses integration by parts to replace the total bulk momentum and then uses divergence. To impose all the open ideals simultaneously, the total syzygy order is the number of open slots plus the sum of the complementary closed degrees. It is $3+3m$ for these disks. Each open slot contributes one, and the closed coefficient of rank $k$ contributes $5-k$. This includes a rank-five coefficient with order zero. For $m\ge2$ the positive Koszul homology needed to replace open ideals and impose the next zero-slot condition vanishes by the [positive-ideal argument](../zeta.md#which-closed-terms-can-survive). Thus the disks have representatives with all open slots differentiated.

This constructs a classical sphere and one-boundary solution in the primary theory. Extending an arbitrarily prescribed one-boundary solution to higher boundary number requires a separate obstruction test.

Independent AI derivation by Codex m5_sign_audit, 2026-12-21.

Run `python3 -IB sphere.py | cmp - sphere.log` with SymPy. The replay checks the graded current derivatives, the ordered annulus signs, all 242 nonempty ordered complementary choices of two coordinate subsets, and the graph grading and insertion signs through five interior inputs.
