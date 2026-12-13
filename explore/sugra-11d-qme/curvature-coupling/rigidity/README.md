# The fourth Chern combination is forced by the interacting twist

**Theorem.** Work in the flat, translation-invariant full-wedge holomorphic local potential complex of the [density lift](../density.md), modulo total derivatives. Take invariant tensors for $SL_5$ and polynomials in jets at each field arity, completed in field degree. Use ordinary degree before integrating the six nonholomorphic directions. For nonzero cubic coupling $g$, **the even cohomology of ordinary degree five is one-dimensional**. The generator is the [completed curvature vertex](../README.md#closing-the-vertex-under-the-cubic-differential). Over formal power series in $g$ this module is free of rank one.

In particular, the strict four-vector, one-potential term with eight derivatives must use
$$
 (\operatorname{tr} R^2)^2-2\operatorname{tr} R^4
$$
up to scale, where $R$ is the traceless linear Atiyah curvature. The two trace invariants separately pass the uncoupled vector test. Only this combination admits the coupled completion. Its three-potential and five-potential terms are forced as well. No derivative cutoff or initial relation between the number of potentials and the power of $g$ enters the theorem.

The normalization of a physical eleven-dimensional action and the presence of terms of **other** ordinary degrees in its supersymmetric twist require additional input. This result classifies a classical deformation at first order in its own coefficient. The [nonzero eight-input self-composition](../README.md#the-eight-input-self-bracket-and-the-two-loop-detector) is a separate second-order question.

[Frame calculation](frames.py) · [Receipt](frames.json) · [Independent orbit calculation](../../../../notes/reviews/2026-12-13-curvature-rigidity.md)

## Reduction to at most five fields

In the [tree coordinates](../../collaboration/cohomology_11d.md), $X$ and $\gamma$ have ordinary degree one, $\beta'$ degree two and $\nu$ degree zero. The parities of $X,\beta'$ are odd and those of $\gamma,\nu$ even. Holomorphic differentiation preserves degree and parity. Write $w$ for the combined number of $\gamma,\beta'$ slots and $b$ for the number of $\beta'$ slots. At even parity and degree five, $w$ is odd and positive. The [kernel homotopy](../density.md#the-kernel-of-restriction) thus applies throughout. It suffices to classify strict cocycles with $\nu=0$, divergence-free $X$, and to lift a generator. Indeed every strict primitive extends as a polynomial on unrestricted fields, and the remaining closed error in the kernel is exact by that homotopy arity by arity.

In the strict problem we have $5-w-b$ vectors and $w-b$ potential covectors. If a homogeneous term uses $d$ derivatives, its excess of covectors over vectors is $d+2w-5$. This is $5k$ for an integer $k$ by the central scalar matrices in $SL_5$. Thus
$$
 d=5k+5-2w.
$$
Use the character convention in which an excess of five covectors gives $\det^{-1}$. At fixed $w$ the uncoupled differential preserves $k$. Each cubic fusion adds two to $w$ and one to $k$. Equations therefore separate by $k+(5-w)/2$.

For $5-b$ conserving waves the momenta span at most $4-b$ dimensions. In a generic frame rescale each of the $1+b$ remaining covector directions separately. For each, the number of potential covectors in that direction minus the number of vector components in it must be $k$. Consequently
$$
 (1+b)k\le w-b .
$$
This applies even when every scalar carries derivatives. Together with $d\ge0$ and $0\le b\le\min(w,5-w)$ it leaves just the following choices.

| $w$ | $b$ | $k$ |
|---:|---:|---|
| 1 | 0 | 0, 1 |
| 1 | 1 | 0 |
| 3 | 0 | 1, 2, 3 |
| 3 | 1 | 1 |
| 5 | 0 | 1, 2, 3, 4, 5 |

The entry $w=5,k=1$ has no derivatives. Its sole possible determinant is alternating in five symmetric potentials and vanishes.

## Removing the scalar slots

First take three transverse vector waves $(p_i,u_i)$ and one scalar of momentum $q$. At $k=0$ there are three derivatives. Contractions pair each vector with one momentum, since fewer than five vectors are available for a volume tensor and the numbers of upper and lower indices agree. Eliminate $q$ by conservation and discard $p_i(u_i)$. After alternation the only possible products are the orbits of a directed three-cycle and a two-cycle with one extra arrow. At $q=0$ both are proportional to
$$
 p_2(u_1)p_3(u_2)p_1(u_3).
$$

Test the Ward equation with two vectors, two potentials and the scalar at zero momentum. A Lie derivative on this scalar vanishes. A linear shift of a potential by its derivative also vanishes. A weight-three term with one scalar, one vector and two potential waves has a five-covector determinant, which vanishes at zero scalar momentum since only two independent momenta remain in addition to the two polarizations. This holds also after any vector fusion with the scalar untouched. Thus only the fusion of the two potentials into a vector in the three-vector symbol can contribute.

In the ordered coordinate frame take the vectors $(e_1,e_2),(e_2,e_1)$, using the dual basis for vector polarizations. Take potentials $(e_3,e_4),(-e_1-e_2-e_3,e_5)$. The fused vector has momentum $-e_1-e_2$ and polarization $g(-1,1,0,0,0)$. The cyclic product is $g$. Therefore the coefficient at $q=0$ must vanish. This is the only step in the scalar argument that requires multiplication by $g$ to be injective.

The remaining symbol is a sum of terms each containing $q(u_i)$. Explicitly, the two alternated monomials
$$
 \operatorname{Alt}\,p_2(u_1)p_3(u_2)p_1(u_3),\qquad
 \operatorname{Alt}\,p_2(u_1)p_1(u_2)p_1(u_3)
$$
have opposite values at $q=0$, and their sum is
$-\operatorname{Alt}\,p_2(u_1)q(u_2)p_1(u_3)$.
Replacing the indicated $q(u_2)$ and the scalar slot by the potential evaluation $c(u_2)$ gives a primitive for the linear shift. Subtract its full tree differential with the matching sign. This removes the entire three-vector scalar term.

For the remaining possibility take one vector $(p,u)$, potentials $(k_1,c_1),(k_2,c_2)$ and scalar momentum $q$. A nonzero determinant needs both polarizations and all three independent momenta. The leftover momentum pairs with $u$. Symmetry of the two potentials, conservation and $p(u)=0$ give only
$$
 q(u)\det(k_1,c_1,k_2,c_2,q).
$$
Replace $q(u)$ by $c_3(u)$ while keeping $q$ as the momentum of the third potential, then symmetrize by summing over the choice of third slot. Only the linear shift of the covector outside the determinant survives, giving exactly the displayed scalar symbol for a fixed scalar label. Subtracting its full variation removes this last scalar term. Both removals use the grading of the full differential and introduce no additional scalar terms. The surviving five-field symbol must vanish under the exact shift of any one polarization.

## A finite upper bound without a choice of invariant basis

Order the vector slots first. For $v=4,2,0$ such slots, use momenta $e_1,\ldots,e_4,-\sum_{i=1}^4 e_i$. A frame coefficient selects one basis polarization per slot. Exclude the longitudinal polarization for each vector. The number of fifth-direction covectors minus fifth-direction vectors must be $k$. Retain **all** remaining entries as independent unknowns at first. This deliberately permits tensors which might fail covariance under changing the completion of the frame.

These components determine any genuine polynomial invariant. In fact at an arbitrary rank-four conserving point take a matrix with the first four momentum rows and one additional independent row. In this new frame a vector is multiplied by the matrix and a covector by its inverse transpose. Multiply the frame evaluation by the determinant to the power $k$. The rule follows by separating the scalar dilation from the special linear transformation. It is independent of the extra row for a true invariant. The generic stratum is dense, including with the transversality constraints, because the last momentum is a potential momentum and the four independent slots are unconstrained or satisfy single irreducible incidence equations. Thus vanishing generically implies polynomial vanishing on all conserving data.

Impose adjacent vector antisymmetry, adjacent potential symmetry and the exact shift in the last slot. For the remaining equations apply the [polarized differential](../completion.py) at the six-wave frame with first five momenta $e_1,\ldots,e_5$ and sixth momentum their negative sum. Any fusion leaves four independent momenta. The program completes these by the last admissible coordinate row. Every resulting determinant is $1$ or $-1$. The checked inverse matrices, signs, and elimination all use exact integers. For coupling one the successive **additional** ranks are as follows. A dash means every column was already eliminated.

| $k$ for $v=4,2,0$ | Columns | Permutations and shifts | Five vectors | Three vectors | One vector | Left |
|---|---:|---:|---:|---:|---:|---:|
| $0,1,2$ | $432+505+640$ | $419+483+637$ | 13 | 22 | 3 | 0 |
| $1,2,3$ | $81+114+160$ | $75+106+159$ | 4 | 9 | 1 | 1 |
| $-,3,4$ | $9+20$ | $9+20$ | — | — | — | 0 |
| $-,-,5$ | $1$ | $1$ | — | — | — | 0 |

Each of the first two rows uses $5120+8000+12500=25620$ Ward tests. The [receipt](frames.json) lists the independent Ward rows in lexicographic polarization order, zero-based within each vector count. Row reduction subtracts integer multiples after cross multiplication at the pivot and divides only by a common integer factor. The ranks bound the space of true solutions even if more frame relations exist. Intermediate ranks for enlarged spaces can depend on the additional row. The [second calculation](../../../../notes/reviews/2026-12-13-curvature-rigidity.md) uses a different set of coordinates and checks the final dimension independently.

## Which invariant survives

In the second row the four-vector symbol alone has $81-75-4=2$ degrees of freedom before the mixed equation. The polarized determinant of the matrix of evaluations $p_i(u_j)$, multiplied by $\det(c,p_1,p_2,p_3,p_4)$, gives one. A second uses the sum over double transpositions in place of the matrix determinant. This equals the polarization of $(\operatorname{tr}R^2)^2/8$ in the same convention. The program checks its three nonzero frame components against every structural and five-vector equation. The generic-frame argument applies to these explicit polynomial contractions and proves the uncoupled identities. They are independent since the second vanishes on four-cycles.

After the three-vector equations only two dimensions remain, one entirely in the as yet unconstrained five-potential sector. Thus the cubic fusion forces the ratio $1:-2$ in the traces. The final one-vector equation fixes the five-potential term. The [known closed symbol](../README.md#closing-the-vertex-under-the-cubic-differential) supplies the nonzero solution. The sole uneliminated frame coefficient has five potential labels $(5,5,5,3,2)$ in one-based notation and equals one after dividing the stored witness by five. Its leading class cannot be exact, since a primitive with three vectors and one potential would need a determinant of five covectors from only three independent momenta and one polarization.

At invertible $g$ the three pieces are rescaled by $1,g,g^2$, respectively. Over power series the same conclusion follows by passing to Laurent series after the two polynomial scalar removals. The leading double-transposition entry of the normalized solution is one, so its scalar multiplier is already a power series. The [density homotopy](../density.md) lifts the result and any exact changes back to the full potential fields. This also proves that no additional higher-arity term supported entirely on the density or divergence gives a new class in this degree.

Run from this directory with Python and python-flint.

~~~sh
python3 -B frames.py | cmp - frames.json
~~~
