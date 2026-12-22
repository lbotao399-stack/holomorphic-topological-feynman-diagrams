# A compatible primitive for the marked pair at determinant order nine

Take the vector differential $d_X$ on positive divergence-free vector jets and closed two-form jets, in the [integrated convention](current.md). At vector degree $h$ use $45+h$ derivatives, including two per closed two-form. Write $V$ for linear polynomial coefficients on closed two-form jets and $Q$ for the quotient of $\operatorname{Sym}^2 V$ by the jets of the pointwise $(2,2)$ product. The following maps act on the form slots, with the same vector arguments throughout,
$$
 \operatorname{Sym}^9 V\xrightarrow{J}Q\otimes\operatorname{Sym}^7 V
 \xrightarrow{D}\Lambda^2 Q\otimes\operatorname{Sym}^5 V .
$$
Use symmetric polarization for $J$ and mark two slots, projecting their product to $Q$. For $D$ mark a second pair among the seven remaining slots and take the difference under exchange of the two marks. Equivalently these are the duals of the multiplication and relation arrows in the [coefficient calculation](relations.md). In particular $DJ=0$. Both maps commute with vector transport.

Let $R$ be a closed integrated expression with five vector slots and nine symmetric form slots. Suppose an integrated cochain $H$ in the middle space with four vector slots satisfies
$$
                       d_X H=J R,\qquad D H=0 .
$$
Then $R=d_X C$ with a polynomial primitive on all nine symmetric free closed forms. It also suffices that $D H=d_X D L$ for a three-vector cochain $L$ in the middle space, since one can subtract $d_X L$ first.

The second hypothesis is a compatibility condition on the primitive. It requires equality after marking two disjoint pairs, including all derivative distributions. Having independent primitives on two restrictions does not establish this condition.

## Taking total derivatives

Denote the three displayed form modules by $F_0,F_1,F_2$ in order. Before integration each is free over total momentum. Indeed each contains at least five ordinary form slots before taking permutation summands. For a tensor of such slots, even in the presence of any other coefficient module, positive Koszul homology on the five translations vanishes by [the syzygy shift](current.md#integration-and-gradient-shifts). The form slots raise the homology index by two each time. A free single slot kills all higher homology by eliminating its momentum. Hence graded freeness follows by lifting a homogeneous basis modulo the translation ideal.

The [intersection calculation](intersection.md) identifies $\ker J$ with the free pointwise $(9,9)$ tensor module. By the [overlap calculation](relations.md) the quotient $\ker D/\operatorname{im}J$ is also free over total momentum in the required range. These facts give free resolutions of lengths at most $1,1,2,3$ for
$$
             \operatorname{im}J,\qquad \ker D,\qquad
             \operatorname{im}D,\qquad\operatorname{coker}D ,
$$
respectively. Use the short exact sequences of images and kernels, splitting off the free middle homology as a momentum module only. The resolutions need only agree in coordinate degrees at most $32$, which holds by choosing graded lifts successively there.

Tensor these sequences with $h$ positive vector slots and divide out total momentum. For $h\ge4$ the sequences stay exact. Indeed each positive vector slot embeds in a free module by the three-form potential substitution. Using its cokernel shifts positive homology up by one. After $h$ shifts a module with free resolution of length at most three has no such homology. With all vector slots kept positive the forms have at most $45+h-h-18=27$ additional derivatives, and even after replacing positive vector slots by their potential cokernels the same argument in degrees $4,5$ stays within the cutoff. More explicitly assign a vector derivative of order $j$ weight $4+j$. The free three-form module and its quotient start at weight three. Each unit shift of homology increases the weight supplied by the Koszul exterior factors by one at fixed total weight. If $b$ slots have been replaced, the form coordinate degree is at most $27+2b-\ell$ at exterior degree $\ell$. In a positive-homology test $\ell\ge b+1$, so this is at most $31$. The intermediate free-resolution shifts only decrease the generator degrees required. Permutation and special-linear projections are exact at fixed weights. This proves the asserted descriptions of the kernel and middle homology after integration, including their natural transport actions.

## Reducing to a point

The class of $H$ in $\ker D/\operatorname{im}J$ is closed under $d_X$. In this quotient the polynomial section description in [the coefficient calculation](relations.md) allows moving all derivatives off the point coordinate of the section by parts. This is an exact identification since the section dual is free over its total momentum. This computes the cohomology of vector fields fixing the origin. The value of the vector field contributes only transport of the full integrand, zero modulo total derivatives by the divergence condition.

Filter the fibre by coordinate degree $r$. The action of nonlinear fields on the associated graded is zero, and each coefficient test at the point belongs to the dual of a subrepresentation of
$$
             S_{(7,7)}U\otimes S_{(a+1,1)}U\otimes S_{(b+1,1)}U,
              \qquad a+b=r.
$$
Here $U$ is the five-dimensional covector space. At vector degree $h$ the point expression has $27+h-r$ derivatives on the vector slots. The desired degree-four cohomology of the associated graded vanishes by the finite test below. Because the filtration is finite this suffices for degree four of the whole point complex.

First work relative to $\mathfrak{sl}_5$, so the vector orders are at least two. For a shape $\mu$ in the displayed product pad with zeros to five rows. The pure vector coefficient must transform with highest weight
$$
             \lambda=(9-\mu_5,9-\mu_4,9-\mu_3,9-\mu_2,9-\mu_1)
$$
in the covariant convention for momentum variables. This is the dual shape times the ninth determinant character since the total covariant excess is $45$. The sum of its entries is $27-r$. The elementary row bound for a tensor product, $\nu_{i+j-1}\le\alpha_i+\beta_j$ on a summand $\nu$ of shapes $\alpha,\beta$, gives $\mu_3\le9$ and $\mu_5\le2$ by using the second rows of both hooks. Hence there are at most two negative entries and the first entry is at least seven.

In four vector slots only $r\le23$ can occur. The momenta give at most four positive rows by the Cauchy formula, and the four polarizations give total negative size at most four. For a given candidate write $\sigma$ for the list of positive entries and $(e_1,e_2)$ for the absolute values of the negative entries in decreasing order, padded with zeros. The [multiplicity calculation](pairrank.py) uses the two hook Pieri rules to generate the candidates.

The absolute computation adds linear-field cohomology in the filtration by number of nonlinear fields. By complete reducibility at fixed degrees, the linear-field cohomology is the invariant part tensored with the trivial-coefficient cohomology. Its only possible extra contribution in degree four is degree three of the linear algebra times nonlinear degree one. The latter is dual to the abelianization. The nonlinear algebra is generated by its quadratic fields. Indeed every order $k\ge2$ of divergence-free vectors is irreducible by contraction of one vector against the symmetric covariant slots. The bracket of $x_1^2\partial_2$ with $x_2^k\partial_3$ is $k x_1^2 x_2^{k-1}\partial_3$, a nonzero order-$(k+1)$ vector. No quadratic generator can supply first row seven. This excludes the extra contribution even in coordinate degrees beyond $23$.

## Dimension independent of the differential

For five character variables $x_i$ let $p_d=\sum_i x_i^d$ be the power sum over these variables and $G=\prod_i(1-x_i)^{-1}$. The character for one nonlinear vector argument is
$$
                 A=(p_{-1}-1)G-p_{-1}(1+p_1)+1 .
$$
Indeed at Taylor order $j\ge2$ the unconstrained term has character $p_{-1}h_j$, where $h_j$ is the complete symmetric polynomial. The divergence subtracts $h_{j-1}$. The character in four slots is the sign projection on the fourth tensor power. For a cycle of length $d$ use $A$ on the $d$th powers of the variables. The script sums over cycle types with the class sizes and divides by $4!$.

Multiply by the Weyl denominator with exponents $(4,3,2,1,0)$ and extract the coefficient with exponents $\lambda+(4,3,2,1,0)$. For a subset of cycles retain the infinite factors $G(x^d)$ and expand the remaining finite powers first. Each monomial power sum shifts one exponent of the alternating determinant, which is reordered with its sign. The factors $G(x^d)$ then contribute independently on the five rows by their one-variable series. This gives a five-row determinant for each shift. With no infinite factors the total degree is nonpositive and can be omitted. The resulting multiplicity in four slots is the dimension to be exhausted for this $\lambda$.

## Highest polynomials and the vector bracket

The [rank replay](pairrank.cpp) constructs tests on the differential out of three and four vector slots. Use exponential momenta $p_i$ and polarizations $X_i$ with $p_i(X_i)=0$. Choose a projection $A$ onto the first $\ell(\sigma)$ coordinates of the covector space, now using $A$ for this linear map. Use the last and penultimate basis covectors $Y_1,Y_2$ when $e_1,e_2$ are positive. Equivalently allow arbitrary independent such rows in the kernel of $A$ by change of basis.

Use the products of leading minors of the columns $A p_i$ with column heights given by $\sigma$, multiplied by one of the following factors for each argument $j$,
$$
                   p_i(X_j)\quad(i\ne j),\qquad
                   Y_1(X_j),\qquad Y_2(X_j).
$$
There are $e_1,e_2$ factors of the last two kinds. Require invariance under $Y_2\mapsto Y_2+cY_1$ by setting the first derivative in $c$ to zero. These polynomials have highest weight $\lambda$. The leading minors give the highest positive part, the external covectors give the negative part with the last raising operator just imposed, and the internal contractions are invariant. Antisymmetrize the vector slots and retain Taylor orders at least two, counting both appearances in minors and internal incoming edges. Only a parametrization by actual highest polynomials is needed. Dependences in dimension five cannot enlarge either differential rank.

Represent the contractions by a directed graph, with two distinguished endpoints for the external coordinates. One graph per orbit suffices if its automorphism equations are imposed. On these formal parameters both the automorphism and raising constraints have the same ranks over the rationals and modulo $127$. For the former use group averaging, since the group orders divide $4!$. For the latter let $E$ replace one occurrence of the second endpoint by the first, summing over choices, and $F$ do the reverse. On the weight with $b=e_1-e_2\ge0$, the projector to $\ker E$ is
$$
       \sum_{j=0}^{e_2}
       \frac{(-1)^j F^j E^j}{j!(b+2)(b+3)\cdots(b+j+1)} .
$$
The empty factor is one. Commuting $E$ past $F^j$ verifies the projector. Its denominators are units at $127$, and it commutes with relabeling. Thus reducing after the constraints gives valid rank lower bounds. The formal coefficient coordinates are pairings against dual standard tableaux as in the [degree-five calculation](diagonal.md#rows-for-the-differential). Their factorial pairing is nondegenerate in characteristic zero. The relabeling and endpoint equations in these coordinates are integral. No nondegeneracy of the factorial pairing modulo the prime is needed.

For the differential merge $i<j$ with sign $(-1)^{i+j}$, placing the bracket first and the others in order. Use
$$
           p_i+p_j,\qquad p_j(X_i)X_j-p_i(X_j)X_i .
$$
The action term vanishes on the associated graded. To form a row, enumerate the contraction graphs surviving the chosen polarizations, keeping the alternating sign for returning a graph to its chosen orbit representative. Transpose the substitution on momenta against a standard dual tableau. Each leading minor is multilinear in its columns, so replace each label by its merged label, with the coefficients of any additional linear substitution below. Equal labels in a column give zero. Straighten the surviving minors on at most four source labels. In addition to the ordinary two-row Plücker identity, the straightening rules are the expansion of a singleton times a larger leading minor and the Laplace identity
$$
   \sum_{i=0}^{3}(-1)^i [0\cdots\widehat i\cdots3]\,[i\,j]=0 .
$$
Here the square brackets denote leading minors on the indicated column labels. The replay uses the multinomial multiplicities of repeated columns.

## Polarization tests

Number the momentum slots from zero. In the first family take as many independent momenta as there are slots, up to five minus the number of nonzero external coordinates. The external covectors are independent of these momenta. An additional momentum is a scalar multiple of the first, and in the case of a second additional momentum it is a multiple of the second. Use dual basis vectors as polarizations, with vanishing self-pairings. Retain only coefficients having order at least two in every target slot before identifying any momenta. Thus for a repeated slot of degree $r$ subtract $r$ from the degree at its independent partner.

For two external coordinates also take all five momenta independent, with the last used only to complete the basis for four target slots. Take $X_i$ dual to $p_{g_i}$, with $g_i\ne i$. The projections of $p_0,p_1,p_2$ are free and
$$
 \begin{aligned}
 A p_3&=s A p_0+t A p_2,& Y_1&=p_3-s p_0-t p_2,\\
 A p_4&=u A p_1+v A p_2,& Y_2&=p_4-u p_1-v p_2 .
 \end{aligned}
$$
For only four target slots take $u=v=0$. These tests are obtained by a change of frame on a dense open of the three free projected columns, then by polynomial continuation. In particular the two external covectors are independent and lie in the kernel of $A$.

To see the Taylor cut explicitly, let $m_i$ count occurrences of $i$ among the dual labels $g_j$. Write $n_0,n_1,n_2$ for the degrees in the three free projected columns. In the coefficient of $s^a t^b u^c v^d$ the original five momentum orders are
$$
 \big(n_0+m_0-a,\ n_1+m_1-c,\ n_2+m_2-b-d,\
             m_3-e_1+a+b,\ m_4-e_2+c+d\big).
$$
Each use of an external coordinate consumes one dual label without using its momentum, and each replacement by a projected column transfers one occurrence. These two counts give the displayed formula. With four slots omit the last order. The replay selects coefficient rows obeying the cut, storing $(a,b)$ and $(c,d)$ in base $32$.

## Rank and lift

All elimination is integral modulo $127$. The sparse method keeps distinct pivot positions, possibly dropping long residual rows. For the large two-external-coordinate tests the dense method first eliminates the symmetry equations, then accumulates deterministic linear combinations of the differential rows. It uses integer matrix products with panels of at most $64$ entries bounded by $127$, so the accumulation fits in $32$ bits. The optional vectorized implementation uses the same integer dot products. Neither discarded rows nor the deterministic choices of test tuples require a probabilistic rank assumption.

The [receipt](pairrank.log) sums the multiplicities over distinct highest weights. Each individual rank sum equals its four-slot dimension. Since the two differentials compose to zero, this gives vanishing of relative cohomology in degree four, hence absolute vanishing by the preceding linear-field calculation.

It follows that the class of $H$ in $\ker D/\operatorname{im}J$ is a boundary. Lift its primitive to $\ker D$ and subtract its differential from $H$. The resulting expression is $J C$ for a symmetric cochain $C$. Thus $R-d_X C$ belongs to $\ker J$, is closed and has five vector slots. By the [intersection theorem](intersection.md) and [degree-five vanishing](diagonal.md) it is the differential of a cochain in that same kernel. Adding this cochain to $C$ gives the claimed unrestricted primitive.

For the replay compile with C++17, then run
~~~sh
python3 -IB relations.py | cmp - relations.log
python3 -IB pairrank.py > weights
./pairrank < weights > ranks
python3 -IB pairrank.py ranks | cmp - pairrank.log
~~~
The two temporary text files can be written outside the source tree.
