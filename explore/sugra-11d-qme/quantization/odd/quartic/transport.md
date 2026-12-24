# Transport by quadratic vector fields

Let $F_e$ be the four closed two-form symbols at $17-e$ derivatives modulo their total translations, as [computed by the character](../quartic.md#dimensions-before-transport). The leading integrated cohomology at vector excess $e$ and vector degree $j$ is
$$
 \operatorname{Hom}_{GL(E)}\!\left((\det E)^5\otimes F_e^*,
                                      H^j(\mathfrak n)_e\right).
$$
Here $\mathfrak n$ is the [strict vector algebra](bracket.md). To obtain the first transport map take the quadratic part of the Lie derivative on the forms and multiply its quadratic vector coefficient into the vector class. We describe the full contraction since a count of the possible couplings would give no lower bound on its rank.

## The Lie derivative

For a one-form potential with momentum $p_i$ and polarization $\alpha_i$ the closed field is $p_i\wedge\alpha_i$. The gradient substitution $\alpha_i\mapsto\alpha_i+c p_i$ leaves it invariant. These substitutions detect all closed-field symbols after integration by the [syzygy calculation](../../wall/current.md#integration-and-gradient-shifts). For a vector wave of momentum $k$ and polarization $u$ with $k(u)=0$, the Lie derivative of the potential has momentum $p_i+k$ and polarization
$$
                  p_i(u)\alpha_i+\alpha_i(u)k .
$$
The Lie derivative commutes with exterior differentiation. Write $\partial_{p_i,k}$ for a directional derivative in momentum along $k$ and likewise for $\alpha_i$. Up to one sign common to the entire differential, its quadratic part on an input $f$ linear in each polarization is
$$
 \sum_{\substack{1\le i\le4\\\mathrm{field\ labels}}}
 \left(\tfrac12 p_i(u)\partial_{p_i,k}^2+
       \alpha_i(u)\partial_{p_i,k}\partial_{\alpha_i,k}\right)f .
$$
In particular, for two distinct derivative directions the first term contributes the product of the two exponents. In the same direction it contributes the binomial coefficient of order two.

One may first eliminate $p_4=-p_1-p_2-p_3$ and take the resulting polynomial independent of $p_4$ as lift, so the last summand is zero. Indeed two lifts differ by the total form momentum times a polynomial. Upon integration this becomes a derivative on a vector slot and raises the vector excess. In the next filtration degree the change of the differential is therefore a strict bracket boundary. This argument can be made in the space of arbitrary one-form potentials first. On the leading page the injection from closed fields splits by linear equivariance, since the bracket acts only on vector slots. Projecting the boundary back gives the same class. This also justifies computing with one representative of a field permutation orbit, since relabelling commutes with the Lie derivative before elimination.

## The form pairing

For a vector weight $\nu$ the complementary partition is $(5-\nu_5,\ldots,5-\nu_1)$. A lowest vector of that form type is a product of minors of the eight columns $p_i,\alpha_i$. Use the first rows in reversed basis order, with minor sizes given by the column heights of the partition. Each $\alpha_i$ occurs once. Alternate it with one distinguished occurrence of $p_i$. If both are already in one minor the alternation is automatic. Finally symmetrize in the four labels. The [selection](form.hpp) uses evaluations at conserving momenta to obtain the character multiplicity. Relabelling to minimize the cost of momentum elimination can change the overall sign of a chosen polynomial, which is then used consistently in its pairings.

In the dual variables use products of the corresponding opposite minors with the three independent momentum differences $t_i-t_4$ and the four dual polarizations. These tests annihilate total momentum. Set $t_4=0$ on lifts independent of $p_4$. Pair monomials by the product of their exponent factorials if they agree and zero otherwise. To implement the $24$ permutations, the [expansion](poly.hpp) first chooses the omitted label in four ways, sorts the remaining three pairs of momentum and polarization monomials, then weights by the stabilizer of the sorted triple. The [Gram test](pair.hpp) requires a square invertible matrix of the full character multiplicity in every target type. Sample points and shuffled candidates thus affect the choice of bases only.

For weights $\nu,\mu$ transpose the form part of the Lie derivative, keeping $X=L_2^*$ on the right. This takes the highest vector of an output copy of type $\mu$ to a highest vector in
$$
             \big((\det E)^5\otimes F_e^*\big)\otimes X .
$$
Pairing with the preceding lowest $f$ of complementary type extracts the leading component at $\nu$ in the first factor. The result in $X$ is exactly the quadratic polynomial given by the [Lie derivative calculation](action.cpp) paired with the highest dual test at $\mu$. For each embedding $V_\mu\to V_\nu\otimes X$ take its [leading component](bracket.md#highest-components). The [coordinate test](probes.py) picks independent rows of these components and inverts the resulting square matrix after the trace reduction $k(u)=0$. This resolves the coefficient of each embedding separately. If $G$ has dual tests as rows and form inputs as columns, multiply the matrix of action values with tests as columns by $G^{-T}$ to convert to output coordinates. For each embedding take the tensor product with its vector cup matrix and add the results.

## Six quadratic fields

The [calculation](rank.py) takes the cup matrices from the [quadratic quotient](bracket.md#multiplication-and-the-relations). The resulting consecutive maps have [ranks](rank.log)

| Vector degrees | Source | Target | Rank |
|---|---:|---:|---:|
| 3 to 4 | 1 | 130 | 1 |
| 4 to 5 | 130 | 1666 | 129 |
| 5 to 6 | 1666 | 7862 | 1537 |
| 6 to 7 | 7862 | 13362 | 6325 |

All consecutive products vanish, also checked directly modulo $1009$. The ranks are lower bounds over the rationals, and exact since they exhaust the intermediate dimensions. In the panel reduction every binary64 product is an integer dot product of length $n$ with $n(1009-1)^2+1009<2^{52}$ before reduction. The packed momentum exponents use $4,4,3,3,2$ bits respectively. The largest possible entries of the partitions used are $12,8,6,4,2$ in this order, leaving room for one further increment in each coordinate.

## One cubic field

The [one-cubic computation](cubic.log) at excess seven gives $189$ classes after pairing with the forms. Restriction to $K_5$ on the five quadratic fields, modulo the marked incoming differential from $K_4^*\otimes L_4^*$, detects $188$ of them. To see both bounds, the [marked calculation](active.log) bounds the dimension by $188$ in total. The [explicit cycles](cubic.py) reach that bound. Only the weight $(5,1,1,1,-1)$ has a loss, from five to four. Its form multiplicity is one. The outgoing one-cubic bracket ranks agree with the independently computed exterior and quadratic quotient dimensions. Hence the cycles modulo $1009$ lift over the rationals. The rank of the marked incoming differential is fixed by its preceding differential, using the three classes at $(2,2,1,1,1)$ from the [marked calculation](coadjoint.md#the-two-higher-rows).

Test the cup products with another quadratic on $K_6$ and one cubic, modulo the image of $K_5^*\otimes L_4^*$. The [transport calculation](transported.py) gives rank $187$ on the $188$ detected columns with $5855$ test coordinates. The incoming differential on the tests has its rank fixed by the preceding one, including the [three-dimensional kernel modulo image](coadjoint.md#excess-eight) in type $(4,2,1,1,0)$. Multiplication descends to these quotients since products of quadratic classes with a marked boundary are marked boundaries. The remaining source line is therefore in the kernel of all these tests.

For that line use the [unrestricted product](hidden.py). In type $(5,1,1,1,-1)$ the source has $451$ coordinates on $\Lambda^5X\otimes Y$, with $Y=L_3^*$. Its outgoing rank is $198$ and its incoming rank is $248$ on $318$ columns. Impose the cycle condition together with vanishing of the restriction modulo the marked incoming image. Modulo the $248$ boundaries the solution has dimension one. The preceding rank equalities give the same dimensions over the rationals, so a modular representative independent of the boundaries lifts.

The product into $(4,2,1,1,0)$ has a unique embedding and a nonzero form coefficient between one-dimensional form spaces. Its target is the full $\Lambda^6X\otimes Y$ of multiplicity $2450$ in this type. The boundaries come from
$$
             (\Lambda^5 X\otimes L_4^*)\oplus
             (\Lambda^4 X\otimes\Lambda^2Y).
$$
On the first summand apply the quadratic-cubic bracket. On the second interchange the two cubics by the leading component calculation, antisymmetrize and insert the quadratic bracket transpose into the first cubic. The source dimensions in cochain degrees four, five and six are $92,862,2356$. There are no lower cochains in this type and no cohomology in degrees four and five. The [three classes at degree six](coadjoint.md#excess-eight) therefore imply boundary rank
$$
                      2356-862+92-3=1583.
$$
Adjoining the product gives [rank 1584](hidden.log). This adds a pivot on the line invisible to all the preceding tests. The outgoing rank is at least $187+1=188$. The unique incoming class at excess six has type $(5,1,1,1,-2)$ and gives rank one on $47$ marked test coordinates. Thus the two ranks exhaust $189$.

## One quartic field

At excess eight the three classes have already been represented by products on five quadratics and a quartic. Test their products on $K_6$ and a quartic modulo the incoming action from $K_5^*\otimes L_5^*$. Omit the weight $(5,1,1,1,1)$ where the incoming bound has a deficit. The remaining [tests](transported.log) have $108$ coordinates and rank three. This exhausts the last nonzero source. In all these tests the reduction modulo $1009$ is used only for lower bounds on ranks between spaces with the dimensions established above.
