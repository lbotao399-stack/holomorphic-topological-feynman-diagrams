# The ground-state algebra at arbitrary common divisor

For the [rank exchange](rank.md) with the centre removed, use the [zero-mode equations and directed cycles](zhu.md). Put $g=\gcd(N,M)$, $n=N/g$, $m=M/g$. The number of primitive cyclic words is $L=\binom{n+m}{n}/(n+m)$.

**The Zhu algebra is reduced at every pair of ranks. Its associated graded in conformal weight is the entire $C_2$ algebra.** Each is finite free of rank $L^g$ over the polynomial ring on the first $g-1$ noncentral Miura coefficients, or their symbols for $C_2$. The $C_2$ algebra is reduced exactly when one of $N,M$ divides the other. The result is for the indicated vacuum quotient before any further simple quotient.

## Freeness on the symbol side

In $C_2$ let $e_j$ be the elementary symmetric functions of the monic sheet currents with $e_1=0$. Set
$$
 E(t)=1+\sum_{\substack{2\le j\le N\\\mathrm{symmetric\ degrees}}}e_j t^j,
 \qquad D(t)=E(t)^{m/n}.
$$
The equations are $[t^j]D(t)=0$ for $M<j<M+N$. By $ED'=(m/n)E'D$ they force $D$ to be a polynomial of degree at most $M$ over any complex coefficient algebra.

We use [Etingof, Gorsky and Losev, arXiv:1304.3412v3](https://arxiv.org/abs/1304.3412v3), with their $(n,m,d,n_0,m_0)$ equal to $(N,M,g,n,m)$ here. In the proof of Theorem 8.2 precisely these coefficients occur in the invariant Koszul complex of the degree-$M$ singular polynomials on the reflection representation of $S_N$. In degree zero this identifies the displayed quotient with
$$
 L_{M/N}((N))^{S_N}.
$$
Here $L_{M/N}((N))$ is the polynomial representation of the rational Cherednik algebra divided by the singular polynomials, as in Theorem 6.3(ii). The action of the coefficient ring agrees under this identification. Indeed in the source $E(t)=\prod_i(1-t x_i)$, where the $x_i$ are the reflection coordinates with zero sum, and the changes of generators of the ideal are triangular. Proposition 3.10 gives freeness of the full module over the power sums of degrees $2,\ldots,g$. By Newton identities this ring is precisely $\mathbb C[e_2,\ldots,e_g]$. The averaging projector onto $S_N$ invariants gives a graded direct summand. Such a summand is graded free here. Lift a homogeneous basis modulo $(e_2,\ldots,e_g)$. Induction in degree gives a surjection from the free module on these lifts. It splits by projectivity, so the kernel is zero modulo the same ideal and hence zero by degree induction. When $n=1$ the original equations already vanish and freeness is immediate.

## Rank of the symbol algebra

Reverse $E,D$ by writing $X(z)=z^N E(1/z)$ and $Y(z)=z^M D(1/z)$. Equivalently the equations are
$$
 X(z)^m=Y(z)^n
$$
for monic $X,Y$ of degrees $N,M$ with vanishing next coefficients. This equivalence holds over rings with nilpotents by uniqueness of the formal $n$th root with constant term one before reversal. At a complex point, $X$ is the $n$th power of a monic polynomial of degree $g$ with zero sum of roots. Its coefficients through degree $g$ from the top recover that polynomial by successive division by $n$. Hence over a generic specified $e_2,\ldots,e_g$ there is a single point, with
$$
 X(z)=\prod_{\substack{1\le i\le g\\\mathrm{distinct\ roots}}}(z-t_i)^n,
 \qquad Y(z)=\prod_{\substack{1\le i\le g\\\mathrm{distinct\ roots}}}(z-t_i)^m.
$$

Calculate its full local length. Over a local Artinian test ring with complex residue field, the relatively prime factors at the distinct $t_i$ lift uniquely to monic factors $X_i,Y_i$ of degrees $n,m$. Indeed at each square-zero step the differential of multiplication is invertible by reduction modulo each original factor. Applying uniqueness to the common product gives $X_i^m=Y_i^n$. The means of the roots of $X_i$ and $Y_i$ must agree by the next coefficient. Translate each factor by that mean. The remaining centred equations give $g$ independent copies of the coprime $C_2$ algebra of length $L$.

The means are determined uniquely by the fixed first $g$ coefficients of $X$, including the zero linear symmetric function. At the point with centred factors $z^n$, the Jacobian in the means is the Jacobian of the elementary symmetric functions times a triangular matrix of diagonal $n$. Its determinant is, up to sign,
$$
 n^g\prod_{\substack{1\le i<j\le g\\\mathrm{distinct\ roots}}}(t_i-t_j)\ne0.
$$
Thus any nilpotent change of the centred factors is allowed, with unique corrections of the means by the same successive lifting. This proves that the fibre is the tensor product of the $g$ coprime algebras. The rank is $L^g$. Whenever $n,m>1$, the coprime algebra has length greater than one at one point. Its nilpotents survive even at a generic base point, so the full symbol ring is nonreduced. More directly its reduced quotient is the base itself, while its rank exceeds one.

## Degree of the directed-cycle projection

In the Zhu equations let $P(p)=\prod_j(p+B_j)$ be the monic degree-$N$ polynomial of shifted sheet momenta and $\bar B=-a(N-1)/2$ their mean, $a=M/N$. Write
$$
 P_0(p)=P(p-\bar B)=p^N+\sum_{\substack{2\le j\le N\\\mathrm{coefficient\ degrees}}} u_j p^{N-j}.
$$
The leading symbols of $u_j$ are $a^j e_j$ by the falling-factorial expansion. Each $u_j$ is $a^j$ times the monic ordinary zero-mode coefficient of index $j$ plus a linear combination of earlier coefficients and a scalar. Thus the base may be taken to be $\mathbb C[u_2,\ldots,u_g]$.

Fix a multiset of $g$ primitive words. First order its entries, centre each word's negative-edge starts at zero, then translate them by $t_i$ with zero sum over the $g$ words. The leading homogeneous parts in these translations of $u_2,\ldots,u_g$ are the first noncentral coefficients of
$$
 \prod_{\substack{1\le i\le g\\\mathrm{cycles}}}(p+t_i)^n.
$$
These are triangular polynomials in the elementary symmetric functions of the translations with diagonal $n$. The map from ordered translations to the base is finite of degree $g!$. Indeed the leading forms generate the full symmetric subring on the zero-sum hyperplane. The polynomial ring of the translations is free over it of rank $g!$ by the symmetric group coinvariant basis. The same homogeneous basis works for the inhomogeneous $u_j$ by subtracting highest degrees for spanning and taking highest degrees for independence.

Let $k_i$ be the multiplicities of the $L$ possible words. Generically the cycles are disjoint and their edge lists are recovered from $P_0$ by the unique companion polynomial $Q$ in the zero-mode equations. The only ambiguity is the ordering of identical words. The degree from this component to the base is therefore $g!/\prod_i k_i!$. Different multisets give separate components, and finite dominant maps in characteristic zero are generically separable. Hence a generic base point admits
$$
 \sum_{\substack{k_1+\cdots+k_L=g\\\mathrm{word\ multiplicities}}}
 \frac{g!}{k_1!\cdots k_L!}=L^g
$$
distinct simultaneous ground-state characters.

## No further relations or nilpotents

Lift the homogeneous free basis of $C_2$ to Zhu, using the canonical surjection $C_2\to\operatorname{gr}\mathrm{Zhu}$. The lifts span over the base by induction in filtration degree, with each coefficient respecting that filtration. There are $L^g$ lifts and already $L^g$ distinct geometric points over the generic base, so the lifts are generically independent. Their relation module, a submodule of a free module over a domain, is therefore zero. The lifts furnish a filtered free basis and the graded surjection is an isomorphism. The generic algebra is reduced since its dimension equals the number of geometric points. Freeness embeds the full algebra in that generic algebra. This proves reducedness also across collisions of components.

For $g=1$ this is the [coprime spectrum](zhu.md). At $g=2$ and $L=2$ it explains why three intersecting curves give four generic characters, while the corresponding symbol fibre has one point of length four. Reducedness here is a statement about the total Zhu algebra. Special fibres at fixed charges can still carry nilpotents.

## Exact checks

Run `python3 -IB common.py | cmp - common.log` with SymPy. [The calculation](common.py) fixes $e_2=\cdots=e_g=0$ for the symbol algebra. For Zhu it takes $u_j=j+1$ for $2\le j\le g$, solves for the centred companion polynomial by the high coefficients of the shifted difference, and retains every lower equation. Rational Gröbner bases give the two lengths independently. A squarefree characteristic polynomial of multiplication by a linear combination of the remaining coefficients verifies that the selected Zhu fibre has this many distinct points. The [six tests](common.log) include common divisors two, three and four and lengths $4,8,16,25,49$.

Independent AI calculation by Codex `m5_sign_audit`, 2026-12-20.
