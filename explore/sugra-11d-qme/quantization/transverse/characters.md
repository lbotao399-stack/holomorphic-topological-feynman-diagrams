# Polynomial bounds on the first transverse derivative

The first derivative in [the exterior description](normal.md) takes values in spaces of dimension **at most 72,090 and 715,667** at eleven and twelve inputs, respectively. The six horizontal two-form contractions and the existence of a full Ward lift may reduce these numbers further. The counts refer to spaces of first derivatives, independently of the dimensions of the full strict cochain spaces. They are not ranks of the differential.

Use the same notation as in the exterior calculation. For $9\le n\le12$, principal integrated weight $35$ gives determinant exponent $(7+w)/2$ at $w$ potentials. In the formula there, $b=n-7$, and the first derivative has exterior factor $P$ of degree $k=n-9$. At nine and ten slots the zeroth coefficient vanishes automatically, because its exterior degree is below four. At eleven and twelve slots subtract the prescribed rank-four component as before.

## Local polynomial spaces

Use four character variables $x$ for the components of $q$, and inverse weights for the coordinates of $\xi$. The transverse charge $h$ has horizontal weight zero. The horizontal determinant weight of $P$ is seven. In fact at $j$ tangent, $r$ horizontal potential and $s$ corrected normal slots, the exterior degree is $j+2r+3s=b+2$. In a local exterior polynomial the $r+s$ factors of inverse volume each lower determinant weight by one. Hence the weight is $(7+w)/2-r-s=6$ before dividing by $\delta$, which has weight $-1$. Consequently $P$ has horizontal momentum degree $28+k$ and is linear in $h$.

On a single slot put $W=\ker q$. Exterior degree $a=0,1,2,3$ means a section of $\Lambda^a W^*$ for $q\ne0$. Under simultaneous scaling of $q,h$ the local lower bound on the degree is
$$
 2-\lfloor a/2\rfloor .
$$
Indeed the original transverse vectors and potentials have at least two momentum powers each. The moving vectors and duals can be chosen homogeneous of degree zero under this simultaneous scaling. In the last two local degrees the conversion to the exterior polynomial divides by one volume factor linear in $q$.

Let $R=\mathbb C[q]$ and take the polynomial module
$$
 N_a=\frac{R\otimes\Lambda^a H^*}{q\wedge(R\otimes\Lambda^{a-1}H^*)}.
$$
For $a=0$ omit the denominator. For a transverse power $h^s$, $s=0,1$, take its truncation to $q$-degrees at least $\max(0,2-s-\lfloor a/2\rfloor)$. These are exactly the needed single-slot spaces. For $q\ne0$ the quotient is $\Lambda^a W^*$. At nonnegative homogeneous degree $m$ every regular section on the punctured space is polynomial in this quotient. To see this, use the resolution on $\mathbb P^3$ by terms $\mathcal O(m-j)\otimes\Lambda^{a-j}H^*$, $0\le j\le a$, with arrows given by exterior multiplication by $q$. There is no higher cohomology of these line bundles since $m-j\ge-3$. The local degree bound excludes negative $m$ for $s\le1$. The modules are torsion-free by the polynomial Koszul complex, so each has depth at least one at its origin.

Take the exterior tensor product over all positions with total exterior degree $k$ and transverse degree $0$ or $1$. Permutations use the signs of the exterior degree. Impose the relations $\sum q_i=0$, $\sum h_i=0$, and the four odd relations $\sum\xi_i=0$, in that order.

## Exactness and extension at nongeneric momenta

The four momentum relations form a regular sequence. Before taking them the tensor product has depth at least $n$ at the origin. Away from the origin one nonzero slot is locally free, so its momentum can be eliminated. Any successive kernel therefore has support at the origin, where positive depth excludes it. After elimination the depth there is at least $n-4$.

Let $Y$ denote the balanced locus where the horizontal momenta have rank at most one. The depth along $Y$ after momentum balance is at least $n-4$. In fact at a point with $r$ nonzero slots eliminate one of them and trivialize the others. The $n-r$ zero slots contribute at least $n-r$ to depth by taking one nonzero coordinate function on each independent module. Collinearity of the $r-1$ remaining nonzero slots contributes $3(r-2)$ independent transverse parameters in the locally free variables. Conservation requires $r\ge2$ at a nonzero point. These estimates also hold at primes of the indicated strata by localizing with a nonzero component of a retained momentum.

Multiplication by $\sum h_i$ from transverse degree zero to one is injective off the origin, by looking at a nonzero slot where the two truncations agree. The depth estimate thus makes it globally injective. Its cokernel has depth along $Y$ at least $n-5$.

The quotient by the four odd relations in fixed degree $k$ has the usual resolution with commuting auxiliary variables dual to the four relations. Its term in homological degree $j$ uses auxiliary degree $j$ and slot exterior degree $k-j$. The differential multiplies by a component of $\sum\xi_i$ and differentiates in its auxiliary variable, summed over the four components. Outside $Y$ two slots with independent momenta split the summation map to $H$, and the resulting four free exterior coordinates give exactness in positive homological degrees. This works with all the truncations since both splitting slots are nonzero. Starting at the left, each successive kernel after taking the preceding cokernel has support on $Y$. The depth bound drops by at most one at each step, so these kernels vanish. The final quotient has depth at least $n-5-k=4$ along $Y$ in transverse degree one. The same reasoning in transverse degree zero omits the one-step loss at $\sum h_i$. In particular sections on the complement of $Y$ extend uniquely.

To check that the first derivative gives such a section, first work on the open set of two fixed independent momenta. The division by $\delta$ can be performed by contraction with four lifts supported in those two slots, then restricting to $\ker S$. Changing $n_i$ in the moving frame changes the identifying map by first-order terms times the zeroth coefficient of the symbol, which is zero. Indeed at $t=0$ the normal vector is fixed and a change in the horizontal dual representatives is a multiple of $q_i$, zero modulo the potential momentum. Thus the section is well defined for nonzero momenta. Eliminate the horizontal momentum and the charge of one of the two splitting slots. For each other slot outside the splitting pair, simultaneous scaling of its momentum and charge leaves the lower bound unchanged, since the splitting is regular and the compensating slot stays nonzero generically. To expand in these remaining independent momenta one may first clear the minors inverted in the splitting chart. This gives a regular section on their product of punctured spaces. Its multihomogeneous pieces obey the single-slot bounds above. The polynomial quotient argument then extends it in every remaining slot, including zero momenta. This provides the required section off $Y$ and hence in the global quotient. This argument uses only the exterior volume and translation conditions, leaving the six contractions to be imposed separately.

## Transverse shift and character count

The first derivative vanishes on $h_i=q_i(v)$ for a common horizontal vector $v$. On the sector of determinant weight seven the substitution from the transverse degree-one quotient onto the degree-zero quotient linear in $v$ is surjective. Take a representative before imposing the relations, using equivariant splitting in each finite homogeneous degree. At positive determinant weight its invariant tensors are spanned by seven determinants of covectors and all remaining vector-covector pairings. This follows by contracting every pair of opposite volume tensors into the alternating sum of Kronecker pairings. In each monomial replace the factor $q_i(v)$ by $h_i$. This preserves every local degree bound. Average over the positions to restore symmetry. The resulting element maps to the chosen class.

Let $z$ record exterior degree and $y$ transverse degree. For one slot at exterior degree $a$ and transverse degree $s$, use the character
$$
 \sum_{\substack{m\ge\max(0,2-s-\lfloor a/2\rfloor)\\
                  \mathrm{horizontal\ degrees}}}
 \ \sum_{\substack{0\le j\le a\\ \mathrm{Koszul\ terms}}}
 (-1)^j e_{a-j}(x^{-1}) h_{m-j}(x),
$$
where $e_d,h_d$ are elementary and complete homogeneous symmetric polynomials, with $h_d=0$ for $d<0$. Form the signed symmetric power of length $n$, giving a cycle of length $r$ the factor $(-1)^{(r-1)a}z^{ra}y^{rs}$ and replacing $x$ by $x^r$. Now multiply successively by
$$
 (1-y)\prod_{i=1}^4(1-x_i),\qquad
 \prod_{i=1}^4(1+z x_i^{-1})^{-1},\qquad
 1-y\sum_{\substack{1\le i\le4\\\mathrm{horizontal\ components}}}x_i^{-1}.
$$
These factors impose momentum balance, the odd quotient and the transverse shift, respectively. The last formula uses only transverse powers zero and one at positive determinant weight. Extract $z^{n-9}y$ and the determinant character of exponent seven by Weyl alternation.

| Arity | After balance | After the exterior quotient | After transverse shift |
|---:|---:|---:|---:|
| 9 | 208 | 208 | 75 |
| 10 | 11,368 | 10,038 | 3,838 |
| 11 | 219,316 | 173,777 | 72,090 |
| 12 | 2,219,318 | 1,616,261 | 715,667 |

The [replay](characters.py) uses four primes. Their product exceeds the dimension of all ordered inputs without relations, bounded by $12\binom{48}{3}\binom{78}{31}$. The prime residues therefore determine the dimensions exactly. Weyl alternation changes an exponent by at most three. Negative shifts use at most the three exterior coordinates and the one transverse substitution, so the exponent window from $-3$ to $14$ suffices. The script bounds intermediate signed 64-bit operations and checks the three known scalar dimensions separately.

~~~sh
python3 -IB characters.py | cmp - characters.log
~~~
