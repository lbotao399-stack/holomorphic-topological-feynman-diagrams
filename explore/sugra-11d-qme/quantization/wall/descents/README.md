# Substitution in the first exceptional relation

Let $L$ be free Lie on the ordinary letters and let $M_\lambda=(S_\lambda L)_L$ denote diagonal adjoint coinvariants. Use the [exceptional model](../support/README.md) with its [relation at seventeen letters](../seventeen/README.md). Write $M$ for the whole model. Substituting arbitrary Lie words in this relation gives a map
$$
       M_{(7,5,5)} \longrightarrow M \longrightarrow
       M_{(8,4,4)} ,
$$
where the second arrow projects to a single factor. The first arrow has zero actual evaluation. Indeed simultaneous inner derivations of its slots act by zero, by the Jacobi identity and the diagonal coinvariant relations on each factor. Substitution therefore descends to the indicated domain and commutes with both the positive gauge differential $d_g$ and transport $d_X$. Take only this subcomplex of relations, without multiplying by any additional factor.

**The composite is injective through nineteen letters.** To identify it, represent the slot Schur functor using polynomials in three linear forms $A,B,C$ on $L$, homogeneous of the indicated row degrees and killed by the three upper triangular raising operators. The map on the projection is, up to a common nonzero scalar,
$$
                 D=\langle A,[\partial_B,\partial_C]\rangle .
$$
Thus for each choice of a $B$ and a $C$ entry replace the two by their bracket in row $A$ and sum. It commutes with the raising operators. For $B\cdot\partial_C$ the commutator inserts two copies of $\partial_C$ into a skew bracket, and the other two commutators are zero term by term. It is equivariant under simultaneous adjoint action. At seventeen letters take the product of the fifth power of the leading three-by-three minor with the square of the first $A$ entry. Evaluate the three rows on the first three generators by the identity matrix and let $A$ take value one on the bracket of the second and third generators and zero on the other basic brackets. This gives $5^2+5=30$. The action source at this letter type is zero. Since the projection of the relation has multiplicity one and is nonzero, naturality under Lie substitution identifies the map at all lengths.

## Ranks after substitution

The [multiplicity calculation](check.py) uses the character $(1-p_1)s_{(7,5,5)}[L]$ for the source and $p_1s_{(8,4,4)}[L]$ for the target action, where $p_1$ denotes the distinguished letter. The [action theorem](../action/) justifies the subtraction for the source even through twenty-one letters. Restrict to the letter types occurring in the source. The [joint ranks](replay.log) are
$$
 \begin{array}{c|r|r|r|r}
 \text{letters}&\text{types}&\text{target actions}&\text{images of }D&
       \text{rank at least}\\ \hline
 18&9&14&9&23\\
 19&48&494&106&600 .
 \end{array}
$$
The last column equals the sum of the two preceding columns. This proves injectivity after quotienting the target by all actions.

The [replay](descend.cpp) uses consecutive columns of each letter diagram, labelled by their row numbers and independently alternated. Each [record](columns.txt) gives letter count, letter type, number of action columns and number of $D$ columns, with the actions first. Before the slash are successive word lengths and after it a permutation of letter positions in base 36 from zero. Form right-nested brackets. For an action column reserve the first position as actor. Use the first twelve words as four successive three-by-three minors on $A,B,C$ and the four remaining words in $A$. Differentiate this product by the diagonal adjoint action. For $D$ use five minors and two single entries in $A$. When the two removed slots meet distinct minors use their $B,C$ cofactors. When they meet the same minor, sum twice the cyclic choices of the remaining entry times the bracket of the other two in $A$. The values of the three linear forms are fixed on associative words. In each letter column intersecting the final pair of a bracket or singleton words of a common minor, one may order this intersection, omitting a common factorial. Both alternations supply the same sign. The elimination uses the prime $1009$ and requires a new pivot for each listed column.

## Removal in total degree nineteen

Let $U$ be the image of the first arrow with positive jets, modulo total derivatives, at determinant order seven. Thus a component with $h$ vector inputs has $35+h$ derivatives. The preceding result still gives an isomorphism from the source to $U$ through nineteen scalar inputs, since the splittings on ordinary permutation types survive jet substitution and translation. Then
$$
                         H^{19}(U,d_X+d_g)=0.
$$
Indeed lift a total cocycle of degree nineteen uniquely to the source. The only possibly missing identity has twenty gauge letters and no vectors. Its left side is $d_g$ of the nineteen-letter coefficient. It is strictly transport invariant by the preceding one-vector identity and $d_g^2=0$. None of the 165 source types at twenty letters passes both shear tests, as verified in [the enumeration](check.py). Hence the lift is a cocycle.

The [Lie and translation resolution](../sixteen/sixteen.md#a-transport-lift-through-the-relation-complex) has zero resolved gauge cohomology here. The first row seven exceeds the five available odd first jets. The action kernels through twenty-one letters vanish since the excess is at most four. Thus in gauge degrees at most nineteen there is no connecting obstruction, including with positive vector spectators. Gauge-first reduction makes the lifted total cocycle a boundary. Its image proves the assertion. In particular a total degree-eighteen cocycle in $M/U$ lifts to one in $M$ by subtracting a primitive in $U$ from any cochain lift.

Run `bash replay.sh | cmp - replay.log` here with Python 3.11 or later and C++17.
