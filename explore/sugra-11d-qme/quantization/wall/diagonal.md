# The degree-five point calculation for the rectangular nine-form coefficient

Let $d_X$ be the divergence-free vector field differential. Use $h$ vector jets of order at least one and one unrestricted tensor field in the Schur representation of shape $(9,9)$ on covariant indices. The action on the tensor is minus the Lie derivative. Count eighteen derivatives for the tensor itself and take $45+h$ derivatives in all, modulo total derivatives. The special-linear invariant complex has
$$
                              H^5(d_X)=0.
$$
This concerns one tensor field, as in the pointwise $(9,9)$ projection of nine two-forms, and does not assume a lifting property from a Cartan restriction.

## The coefficient at a point

Move all derivatives off the tensor by parts. Its unrestricted momentum makes this identification with a point coefficient exact. The value of the vector field in the differential contributes only total transport, which integrates to zero by zero divergence. This leaves the Lie algebra of vector fields fixing the point, with $27+h$ derivatives on $h$ vector arguments. The linear fields constitute $\mathfrak{sl}_5$. Their positive-order complement starts with quadratic Taylor terms and acts trivially on the value of the tensor.

Work first relative to the linear algebra. To test the tensor input use nine copies of $a\wedge b$, for arbitrary covectors $a,b$. These powers span the $(9,9)$ representation by the highest weight orbit. Write $p_i$ for vector momenta and $X_i$ for their polarizations, with $p_i(X_i)=0$. The exponential test spans the divergence-free Taylor slots. Indeed if a coefficient linear in $X_i$ vanishes on this hyperplane for every $p_i$, its polynomial covector is divisible by $p_i$, by the identities equating all its cross minors to zero. Thus it represents a trace term.

For $h\le5$ a basis before alternation is the product of
* one $p_{f(i)}(X_i)$ for each $i$, with $f(i)\ne i$,
* a degree-nine standard monomial in the three-index minors $q_{ijk}=\det(a,b,p_i,p_j,p_k)$.

To prove the basis assertion, first complete the momenta to a basis of five, using auxiliary momenta if necessary. In this frame each vector is determined by the independent off-diagonal contraction variables. By determinant covariance the polynomial on the frame has a factor $\det(p_0,\ldots,p_4)^9$, since the total covariant degree minus the vector count is $45$. The remaining dependence on the components of $a,b$ in this frame has the ninth determinant character under changes of these two covectors. By the first fundamental theorem for two rows it is a degree-nine polynomial in the two-row minors. Each minor times one frame determinant is, up to sign, a $q_{ijk}$. These expressions are polynomial even on singular frames. Projecting to degree zero in any auxiliary momenta deletes all occurrences of them. The standard monomial theorem supplies the basis, since on five independent momenta the two-row minors are arbitrary Plücker coordinates and the contraction variables are independent. For fewer momenta the same independence follows by restricting to the subcollection. In particular the relative cochain spaces below degree three vanish.

## Degree cut and signs

Use labels starting at zero. For $h=5$ take complementary coordinates $s_{ij}=(-1)^{i+j+1}q_{\widehat i\widehat j}$ for $i<j$. For $h=4$ take $s_i=(-1)^i q_{\widehat i}$. The ordered triples on the right are the surviving labels. For five labels the standard monomials have their two rows weakly increasing. Straighten the others by
$$
                   s_{il}s_{jk}=s_{ik}s_{jl}-s_{ij}s_{kl},\qquad i<j<k<l .
$$
For four labels the single-index monomials are independent. The Taylor order at label $i$ is nine minus its number of occurrences in the complementary indices, plus the number of $j$ with $f(j)=i$. Require this sum to be at least two at every slot.

Represent the function $f$ by a directed graph. Take one graph per orbit under relabeling and impose the remaining automorphisms by linear equations. Under permutation of labels the complementary coordinates have an extra permutation sign. Its ninth power cancels the sign for alternating vector arguments. Thus only the flips inside skew pairs contribute signs to the automorphism equations.

## Rows for the differential

For each $i<j$ return the bracket in position zero, followed by the remaining arguments in order. Multiply by $(-1)^{i+j}$ and substitute
$$
 p_i+p_j,\qquad p_j(X_i)X_j-p_i(X_j)X_i .
$$
The bracket term is the entire relative differential, since quadratic and higher vector fields act trivially on the tensor value. In degree four use five independent test momenta. In degree five take five independent momenta and $p_5=t p_0$. Use polarizations dual to a chosen one of the five independent momenta, subject to zero divergence. For degree five use the coefficient of $t^2$, then also $t^4$ for the particular dual labels $(1,0,0,0,2,2)$. In extracting the coefficient of $t^r$, the total order at $p_0$ decreases by $r$ and that of the last slot is $r$. Retain terms of order at least two in every target slot. This subset of tests suffices for a lower bound.

The test graphs encode the dual labels of the polarizations. For each one, enumerate the source graphs with nonzero contractions after the bracket substitution. If a permuted source graph must be returned to its representative, include the sign of that permutation and permute the momentum slots along with it. Expand the contraction factors first and record their powers of $t$.

For the minors the program uses a transposed substitution. On polynomials in the entries of a three-row matrix pair a dual polynomial with an ordinary polynomial by differentiation at zero. This pairing restricted to the two copies of the minor span is nondegenerate over the rationals. Indeed in corresponding real coordinates it is positive definite, with factorials on the monomial diagonal. It respects each momentum multidegree. Thus the pairings against standard dual tableaux are independent coordinates on the source, and one may also use dual tableaux to test the output. For the matrix the three rows represent the projection of each momentum along $a,b$ with the induced volume, so its three-index minors are precisely the $q_{ijk}$. On five independent momenta these projected minors range over the Plücker cone as $a,b$ vary.

The transpose of a linear substitution on momenta substitutes its transpose on the dual momentum labels, by the chain rule. Each label in a test triple goes to its source label after the merger. For the repeated momentum, the label zero also gives $t$ times the source label of slot five. A repeated index in a triple gives zero. Convert each surviving triple to complementary coordinates with its orientation sign, expand the requested power of $t$ and straighten. This forms the integer row in source coordinates. The calculation requires no nondegeneracy of the differential pairing in finite characteristic.

## Certificate

The [replay](diagonal.cpp) reduces rows modulo $1009$. The automorphism equations are fully reduced. Their rank is exact over characteristic zero because their solution spaces are finite-group invariants over the integers localized at $1009$, where averaging is a projector since the group orders divide $5!$. For differential rows large residuals may be discarded. Every stored pivot remains a linear combination of tested rows and distinct leading positions certify independence. Thus subtracting the automorphism rank from the total gives a characteristic-zero lower bound.

| Vector degree | Graphs | Tableaux | After Taylor cut | Automorphism rank | Relative dimension | Total rank | Differential rank bound |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 6 | 220 | 1283 | 541 | 742 | 1281 | 740 |
| 5 | 13 | 15730 | 181936 | 61728 | 120208 | 181196 | 119468 |

As $740+119468=120208$ and $d_X^2=0$, the relative degree-five cohomology vanishes. For the absolute complex filter by the number of nonlinear inputs. At each fixed weight the linear-field cohomology is the invariant part tensored with the trivial-coefficient cohomology of $\mathfrak{sl}_5$, by complete reducibility. The latter has no positive degree below three. In total degree five all additional contributions therefore require relative degrees at most two, already excluded. This proves the integrated assertion.

Compile with C++17 and compare the joint output of the arguments 4 and 5 to [the receipt](diagonal.log).
