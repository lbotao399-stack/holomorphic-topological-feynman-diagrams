# Lie substitutions in two nineteen-letter relations

Use $M_\lambda=(S_\lambda L)_L$ for the diagonal adjoint coinvariants of a Schur functor on free Lie words. Suppose the comparison model has the added eighteen-letter summands
$$
        M_{(13,5)},\qquad M_{(12,6)},\qquad M_{(11,5,2)} .
$$
They must remain direct summands under any earlier relation quotient. Suppose there are actual evaluation relations of ordinary types $(10,6,3)$ and $(12,6,1)$ with the following projections. The first has a nonzero projection to the last summand and zero projection to the first two. The second has nonzero projections to all three. These are the [tetrahedron projection conditions](../tetra18/README.md). The statement below also applies if just one of these relations is used.

Let $S=M_{(10,6,3)}\oplus M_{(12,6,1)}$. Substitute arbitrary Lie words in the two relations, as for the [seventeen-letter relation](../descents/README.md). This gives a map of complexes from $S$ to the comparison model. Let $U$ be its image, without adding products by other factors. At determinant order eight,
$$
                         H^{21}(U,d_X+d_g)=0 .
$$
In particular a closed class in degree twenty in the quotient by $U$ lifts to a cocycle before quotienting. The argument needs no vanishing theorem for two-vector transport on the two nineteen-letter types themselves.

## Projections

Represent a highest tensor $P$ in three row forms $A,B,C$ on $L$. Set $X_1=A,X_2=B,X_3=C$ in this calculation. Define
$$
 R_{ij}=\langle X_i,[\partial_{X_{j+1}},\partial_{X_{j+2}}]\rangle,
 \qquad D_{ij}=\tfrac12(R_{ij}+R_{ji}),
$$
with cyclic row labels for the two derivatives. Each derivative selects a Lie-word slot with the indicated row form. The operator brackets the two selected words in the displayed order and inserts the result in the specified row. All such operations commute with simultaneous adjoint action by Jacobi, as well as arbitrary Lie substitutions.

The map from $(10,6,3)$ to $(11,5,2)$ and that from $(12,6,1)$ to $(13,5)$ are both $D_{11}$. For $(12,6,1)$ to $(12,6)$ use
$$
            8 R_{21}P-F D_{11}P,\qquad F=B\cdot\partial_A .
$$
Indeed $[A\cdot\partial_B,R_{21}]=D_{11}$ and $D_{11}P$ is highest of row-weight difference $13-5=8$. No $C$ slot remains.

For $(12,6,1)$ to $(11,5,2)$ use the sum of the following coefficients of $D_{ij}P$ evaluated on
$$
                   (A+sB+tC,\ B+uC,\ C).
$$
Each triple denotes the powers of $s,t,u$, and is followed by its multiplier.

| $ij$ | Coefficients |
|---|---|
| 11 | $(0,2,0):20$, $(1,1,1):-4$, $(2,0,2):2$ |
| 12 | $(0,1,1):52$, $(1,0,2):-26$ |
| 13 | $(0,1,0):-312$, $(1,0,1):78$ |
| 22 | $(0,0,2):156$ |
| 23 | $(0,0,1):-936$ |
| 33 | $(0,0,0):2340$ |

To check the projection put $H=C\cdot\partial_A$ and $G=C\cdot\partial_B$. The coefficient $(a,b,c)$ applies $F^a H^b G^c/(a!b!c!)$. For $E_{ij}=X_i\cdot\partial_{X_j}$ the bracket operators transform as a symmetric square tensored with inverse determinant, after symmetrizing their two labels. Explicitly, for the raising operators,
$$
 [E_{r,r+1},D_{ij}]
   =\delta_{i,r+1}D_{rj}+\delta_{j,r+1}D_{ir}.
$$
This follows by differentiating the inserted row form and the two exterior derivative labels. Write $w$ for the weight of $D_{ij}P$, namely $(12,6,1)$ plus one in each selected row, counting repetitions, minus $(1,1,1)$. In commuting $E_{12}$ past $F^aH^bG^c$ one gets coefficients $a(w_1-w_2-b+c-a+1)$ and $-b$ on the triples $(a-1,b,c)$ and $(a,b-1,c+1)$. For $E_{23}$ the coefficients are $b$ and $c(w_2-w_3-c+1)$ on $(a+1,b-1,c)$ and $(a,b,c-1)$. The [rational check](check.py) gives zero for both raising operators and weight $(11,5,2)$ for every term.

All four maps are nonzero in the initial coinvariants. Two are checked by the nineteen-letter rank blocks below. For the other two take
$$
              P=\det(A,B,C)\det(A,B)^5 A_1^6
$$
on the first three, respectively two, generators and take row forms equal to the identity on those generators. With $A([x_2,x_3])=1$ as only nonzero bracket value, $D_{11}P$ gives $7$. With just $C([x_1,x_2])=1$ the ten-term projection gives $208$ modulo $1009$. In both cases the initial source type $(12,6,1)$ is absent from the target action, by single-box branching.

Each projection occurs once at nineteen letters by the initial character comparison. Therefore naturality identifies the actual projections with these four maps up to independent nonzero scalars. The two source and three target summands can be scaled to set all four scalars to one. Indeed only the last target is shared, so fix its scale, then the two source scales, then the remaining two target scales.

## Ranks

The [character calculation](check.py) uses $(1-p_1)s_\lambda[L]$ on the relation sources and $p_1s_\mu[L]$ on the target actions, justified by the [small action theorem](../action/README.md). Retain all nineteen-letter types, then only those supporting [two-vector](../two8.md), [one-vector or scalar](../shear8.md) transport respectively. The latter two bounds are applied with twenty-one and twenty-two gauge letters. The [replay](replay.log) gives independent columns in every tested block.

| Letters | Blocks | $(13,5)$ actions | $(12,6)$ actions | $(11,5,2)$ actions | $(10,6,3)$ images | $(12,6,1)$ images |
|---:|---:|---:|---:|---:|---:|---:|
| 19 | 2 | 0 | 1 | 0 | 1 | 1 |
| 20 | 29 | 0 | 26 | 34 | 17 | 14 |
| 21 | 69 | 13 | 278 | 447 | 69 | 130 |
| 22 | 42 | 533 | 1110 | 1151 | 126 | 370 |

In [the column file](columns.txt) each record gives letter count, ordinary type in base 36, a choice of targets and the last five counts of the table in that order, followed by the indicated columns. The target codes D, C, B refer to the three targets in table order. B alone tests $(10,6,3)$. C or DC tests $(12,6,1)$ separately since $(10,6,3)$ has zero projection there. When the two tests are separate the resulting joint assertion follows by first projecting to C or DC. In six blocks DCB tests both relation sources simultaneously. Every chosen target includes all its action columns. The character comparison checks coverage and also checks that the twenty-letter one-vector and twenty-one-letter scalar supports are contained in the respective tested supports.

The [C++17 calculation](check.cpp) uses the same column convention as the [previous descent](../descents/README.md). Number letter positions from zero down successive columns of the ordinary type. Use the row numbers as labels and alternate within each column. This gives ordinary highest vectors by column antisymmetry. Before the slash are the lengths of right-nested words. After the slash is a permutation of the letter positions, in base 36. For an action reserve the first permuted letter for the actor. Group the words in order by the column heights of the slot shape, applying the leading row minors in each group. For the action differentiate this product by replacing one word at a time by its bracket with the actor on the left. For the two relations use the preceding operators. Intersections of a letter column with the last two entries of a bracket or with singleton entries of the same minor can be kept in order since the two alternating signs cancel.

For the ten-term projection the code multiplies polynomials modulo $(s,t)^3$ and $u^3$. For words in different minor factors the vector of their three alternating derivatives is the cross product of the respective gradients in the row forms. For words in a common two-row minor it is twice the third coordinate vector. For a common three-row minor it is twice the remaining row-value triple with the sign of the permutation. The multiplier on an off-diagonal term is halved in the code to apply both orders of the symmetrized bracket. Sample rows evaluate the forms by fixed integer values on associative words, expanding Lie brackets by commutators. Multiple targets use the sum of these evaluations as a linear functional on the direct sum. Each pivot modulo $1009$ gives a characteristic-zero rank lower bound. Run the replay script in this directory and compare its output to the log.

## Passing to the image

Let $K$ be the kernel of the substitution map $S\to U$. The rank tests imply
$$
                H^{22-q}(K_q,d_X)=0,\qquad 19\le q\le22.
$$
At nineteen letters the kernel itself vanishes. At the other three lengths no kernel type survives the respective transport support test. These conclusions persist for jets and total derivatives by splitting the ordinary permutation modules first. Filtering by gauge count now gives $H^{22}(K,d_X+d_g)=0$.

On $S$ the [Lie and translation comparison](../sixteen/sixteen.md#a-transport-lift-through-the-relation-complex) has zero resolved gauge cohomology in the required range because both initial first rows exceed the five available odd first jets. The diagonal action kernels through twenty-three letters vanish by the same action theorem, with excess at most four, so no connecting term occurs through gauge degree twenty-one. This applies also with the vector spectators. Gauge-first reduction gives $H^{21}(S,d_X+d_g)=0$. The exact sequence $0\to K\to S\to U\to0$ proves the assertion.
