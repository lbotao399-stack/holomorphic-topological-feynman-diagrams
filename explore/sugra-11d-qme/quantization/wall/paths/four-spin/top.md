# The highest relative momentum order at determinant nine

Consider a homogeneous four-spinor equation at zero vector arguments. There are eighteen positive skew arguments and forty-five spatial derivatives. Assume the integrated coefficient is alternating in the four positive-chiral spinors and closed under the semidirect gauge differential $d_S$. Then it has a representative of relative spinor order at most twenty-six. This assertion uses the actual sixteen-dimensional quadratic space.

## Restriction of the equation

Eliminate the fourth spinor momentum by parts. Write $l$ for the total order on the other three. At the maximum possible $l=27$ all gauge jets have order one. The three momentum strips each have size at most nine by horizontal Pieri at determinant exponent nine, hence all have size nine. Their joint type must be $(9,9,9)$ and the gauge type $(9,9)$. Indeed the three strips have at most three rows and their size exhausts those rows in the rectangle.

Restrict the gauge first jets to the first two spatial directions, calling the two odd skew matrices $A,B$. Put the spinor momenta in the other three directions. This detects the entire pairing of the two complementary types. On the three momentum rows it is the ninth power of their three-row determinant. Permutations of the four momenta act at leading order by the standard three-dimensional representation, since their sum is zero modulo lower spinor order. The momentum determinant therefore carries the permutation sign. The remaining spin tensor is symmetric.

At first-jet order the incoming positive gauge differential gives exactly the quotient by
$$
                     A^2=B^2=AB+BA=0.                          \tag{1}
$$
In fact a second skew jet can split to two first jets, giving their odd bracket, and multiplication by arbitrary first jets realizes the entire ideal. The same assertion applies with any number of spatial directions.

Use the equation one order lower, at $l=26$. In the first-jet quotient its only part besides a positive gauge boundary differentiates one of the three momenta and acts on that spinor by a fresh skew first jet. Work in **all five** spatial directions, indexed by $i=1,\ldots,5$. Restrict the first jets to
$$
                      A_i+H_i J ,
$$
where $A_i$ are odd skew matrices on a nondegenerate fourteen-plane, $J$ is a fixed nonzero rotation of its orthogonal two-plane, and the $H_i$ are independent odd scalars. The only bracket relations are those on the $A_i$, since $J$ commutes with them and itself. In particular the $H_i$ remain free exterior variables. Write $F$ for the full restricted top class, $p_i$ for the components of the first momentum, $\rho_1$ for the action on the first spinor and $R=\rho_1(J)$. This matrix is invertible since its two spin weights are opposite and nonzero.

Extracting momentum degrees $(8,9,9)$ isolates the variation of the first spinor. Define the two odd operators
$$
   L=(\rho_1(A_i)+H_i R)\frac{\partial}{\partial p_i},
   \qquad
   K=p_iR^{-1}\frac{\partial}{\partial H_i},
$$
with left exterior derivative and contraction of each direction against its dual derivative. Then $LF=0$. Also $KF=0$ by horizontal Pieri, since the first momentum would have degree ten and all gauge slots are covariant spatial jets. The operators preserve the determinant type. Commuting $R$ through $\rho_1(A_i)$ gives
$$
     (LK+KL)F=
     \left(9+H_i\frac{\partial}{\partial H_i}
          +\rho_1(A_i)R^{-1}\frac{\partial}{\partial H_i}\right)F .
$$
At exterior degree $k$ in $H$ the diagonal is $9+k$, and the last term lowers that degree. Hence $F=0$. This calculation includes the terms in which the distinguished rotation was already present in the coefficient. Set all $H_i=0$ and restrict to the two spatial directions to obtain vanishing on the fourteen-plane modulo (1).

We prove below that this restriction is injective on the symmetric chiral coefficients. It follows that the top term is a positive gauge boundary already in sixteen dimensions. Lift the primitive equivariantly on the spatial type and alternate on spinors. Subtracting its full $d_S$ boundary removes this order, introducing only lower orders besides the prescribed term.

## The two-direction quotient

Extend the four-spinor coefficient from four positive chiralities to four negative ones by simultaneous reflection, putting zero on the mixed chiralities. It is now orthogonally invariant, and vanishing on the fourteen-plane still holds, using a reflection preserving the plane. Work with four ordered Dirac factors in the [exterior model](README.md#a-polarization-using-all-three-relative-momenta) on $V\otimes Z$, with $Z$ the two-dimensional creation space. We use even dimensions $N=16,14$ for $V$.

Let $T$ be exterior multiplication by the empty metric pair between the two species, and $C$ contraction by that pair, normalized so that on exterior degree $k$
$$
                              [C,T]=N-k .
$$
This identity follows by summing the two-variable creation and contraction identities in an orthonormal basis. The two commuting $\mathfrak{sl}_2$ actions are this string and the ordinary action on $Z$. They give the rotations of the four Clifford axes, since the traceless species replacements and the two pair operations with their commutator span $\mathfrak{so}(Z\oplus Z^*)$.

At the bottom of a string, $C=0$, put $k=2p$ with $0\le p\le N/2$. Write $b$ for the spin of the species action, so that the two species row lengths are $p+b,p-b$. By exterior Schur duality these give the two column heights of the traceless orthogonal tensor. Indeed the only possible metric contraction on the two alternating sets is the mixed trace $C$. The corresponding two rotation spins are
$$
                               (N/2-p,b).
$$

Use the metric presentation of this traceless tensor. A word of length three vanishes by (1). The remaining variables before finite-rank relations are

* six odd singletons $x$, with two spatial directions and three symmetric species pairs,
* the even open doubleton $Y$, with alternating species,
* the even closed doubleton $D$.

The last two each use the spatial exterior square. These are free before the finite-rank relations. To see this, order the letters in every word by (1), killing repetitions. Reversal gives the indicated species symmetries. The same reduction on a trace leaves only $D$. Conversely the formal bracket ideal only interchanges adjacent letters with a minus sign and kills repeats, as seen by following metric pairings through the bracket. Imposing finite-rank and bracket relations in either order gives the same quotient: lift any coefficient of a bracket by ordinary metric contractions first, using exactness of orthogonal invariants.

At spatial determinant exponent nine the singleton part must be invariant under spatial $SL_2$. In the dual variables, let $g$ pair two singletons by the species invariant form and the spatial alternation. In exterior degree two the spatial invariants are the symmetric square of the spin-one species space, of spins zero and two. The degree-four invariants are obtained by multiplication by $g$, an isomorphism from exterior degree two to four by the nondegenerate alternating pairing on six variables. Degrees zero and six have only spin zero. Thus use indices
$$
   (k,d,s)=(k,p-2k,9-p+k),\qquad
   \begin{cases}
     0\le k\le3 & b=0,\\
     1\le k\le2 & b=2,
   \end{cases}
   \qquad d,s\ge0 .                                            \tag{2}
$$
Here $2k$ counts singletons, $d,s$ the powers of $Y,D$. In spin two the first pair is the traceless symmetric pair. All remaining pairs are $g$.

Write $P_{p,b}$ for the free multiplicity space in (2). The cap on words closes a $Y$ to $D$ or joins two singletons to $Y$. Both constants are nonzero by the [two-label cap computation](finite.md#the-cap-on-the-first-relation). All longer results are zero. Rescaling the dual variables gives the transpose
$$
                          C^*=g\partial_Y+Y\partial_D .
$$
Use the [orthogonal covariant presentation](../spin-kernel.md#resolving-the-covariants). For $u=p+b,v=p-b$ the shifted entries start with $u-N/2,v-N/2-1,-N/2-2$. Their absolute values are strictly increasing since $2p\le N$. The first relation changes the signs of the first two entries, giving $(N+1-v,N+1-u)$. This applies also to $u>N/2$. The unique extraction is the determinant power on the two species, hence the [iterated cap](finite.md#the-cap-on-the-first-relation). Only the presentation is needed in the quotient by (1). Its multiplicity space is
$$
             Q_{N,p,b}=P_{p,b}/C^{N+1-2p}P_{N+1-p,b}.           \tag{3}
$$

## Restricting a primitive

On a word polynomial $f$ of degree $2p$ in creation labels the projection to $\ker C$ is
$$
   \sum_{\substack{0\le j\le p\\\mathrm{trace\ orders}}}a_j T^j C^j f,\qquad
   a_0=1,\qquad a_j=-\frac{a_{j-1}}{j(N-2p+j+1)}.
$$
This follows by commuting $C$ through each power of $T$. On restricting the skew inputs all nonempty words lie on the fourteen-plane, and $T$ splits as the sum of the empty pairs on the plane and its complement. Take $t$ empty pairs on the complement and project to the primitive on the plane. Only $j=t$ contributes: every extra empty pair on the plane is killed by projection. Hence the tests, up to nonzero constants, are
$$
             C^t\colon Q_{16,p,b}\longrightarrow Q_{14,p-t,b},
  \qquad \max(0,p-7)\le t\le\min(2,p-b).
$$
Terms of a given $t$ are separated by exterior degree on the complement. The full restriction is equivariant for both rotation actions. Its kernel is therefore determined on the joint primitive and highest spaces, with no mixing between the distinct rotation types.

The [exact calculation](top.py) uses the matrices of the displayed dual derivation. It checks that every source relation maps into the respective target relation space, then adds the stacked test columns to the direct sum of target relations. The [rank gain](top.log) equals the source quotient dimension except at
$$
 \begin{array}{c|c|c|c}
 b&p&\dim Q_{16,p,b}&\text{detected}\\\hline
 0&6&2&1\\
 0&7&1&0
 \end{array}
$$

## Spinor symmetry

Neither remaining rotation type contains the required symmetric chiral tensor. Indeed the determinant-positive signed permutations of the four Clifford axes act on the graded tensor product by permuting the four slots with the graded signs and applying chirality on flipped axes. On the symmetric positive component this fixes the tensor. On the symmetric negative component the permutation sign cancels the sign from the flipped axes. These implementing operators agree with the rotation lifts up to scalars by irreducibility of the full Clifford module. Thus a one-dimensional character would be necessary.

On either of the two three-dimensional rotation spaces, realized by the self-dual and anti-self-dual two-forms of the four axes, this group gives the octahedral rotations. In the basis of complementary coordinate pairs, even sign flips give the four diagonal rotations and axis permutations give all permutations of the three pairs. Spin one has no invariant line under this group. For spin two use the traceless symmetric square. The three off-diagonal entries have distinct nontrivial diagonal characters permuted transitively. The traceless diagonal plane is the irreducible two-dimensional permutation complement. Again there is no invariant line. This excludes the two kernel types $(2,0)$ and $(1,0)$ in rotation-spin notation, proving the assertion.

Run
~~~sh
python3 -IB top.py | cmp - top.log
~~~
