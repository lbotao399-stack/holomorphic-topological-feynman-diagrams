# Coupling Laurent poles on the mixed pencil

Write $A=b_{0,2}$, $B=b_{0,3}$ and $x=c_{2,0}$ as in the [one-exterior calculation](mixed-laurent.md). We give the differential after eliminating the whole $x$-free column of the quotient $C[A^{-1}]/C$. Its leading-pole test alone was used in the [frame-degree-zero calculation](mixed-exterior.md).

Use the full scalar differential $D$ on this Laurent quotient. In the unique expansion $xF+G$ neither $F$ nor $G$ contains $x$. Project to $xF$ by retaining terms $x A^{-p}F_p$ with no factor of $B$ in $F_p$ at $p>1$. At $p=1$ retain every $F_1$. Call such $xF$ normalized. The eliminated part of the $x$ column is precisely the span of $x A^{-p} B H$ with $p>1$.

The map taking $G$ to the eliminated part of $DG$ is an isomorphism. In fact its leading map is
$$
 A^{1-p}H \longmapsto -7(p-1)x A^{-p} B H .
$$
This is bijective on the indicated monomials. All other terms occur at lower poles, so the inverse uses finite downward substitution. In particular the subspace of all $G$ and $DG$ is a direct sum of contractible pairs, and each coset modulo it has a unique normalized representative. The subspace is a subcomplex because $D^2=0$.

## The differential in normalized coordinates

For a polynomial $F$ in the remaining letters, free of $A,x$, decompose $DF$ into the part $D'F$ without $x$ and $x X F$. Here $x$ is always written on the left. Identify $A^{-p}F$ with $x A^{-p}F$ and take minus the quotient differential. Since
$$
 DA=7x B+6c_{3,0} A^2,\qquad Dx=9A x c_{3,0},
$$
the initial expression in the retained and eliminated rows is
$$
 A^{-p}D'F -(6p+9) A^{1-p} c_{3,0} F.
$$
Discard nonnegative powers of $A$. Treat the remaining poles in descending order. At pole $a>1$ replace each term $A^{-a} B H$ by
$$
 \frac{A^{1-a}}{7(a-1)} X H .
$$
Indeed the differential of $A^{1-a}H$ has just those two $x$-column contributions with coefficients $-7(a-1)$ and $1$, before the common factors are removed. This is the entire rule. The normalized differential squares to zero by the contractible quotient, and its cohomology is the original Laurent cohomology with exterior count lowered by one.

## The two filtrations

Let $L$ count commuting letters other than $A$. The signed degree $L-p$ never decreases. A replacement from $D$ of a commuting letter contains at least one commuting letter, and the replacement on an exterior letter contains zero or more. The shift $A^{1-p}$ in the initial expression increases the signed degree by one. In the substitution rule the removed factor of $B$ compensates for the pole drop by one. The pole order itself never increases. Both filtrations are finite at fixed excess and scaling.

Within the part preserving the pole and $L$, the commuting letters $b_{0,r}$ are fixed by the differential, since their linear variation would require $x$. Thus their multiplicities can be used as consecutive increasing filtration indices. At pole one the normalized differential is exactly the ordinary scalar differential with $A=x=0$.

At a regular target of exterior count $n$, weight $5T$, degree $T+12$ and frame degree $h$, the middle test has $n-2$ exterior letters in the normalized coordinates. By the [weight table](mixed-support.md) the coefficients at pole $p$ obey
$$
 \sum e=4T+h,\qquad \sum S=5T+3+2p .
$$
For the incoming space decrease the exterior count by one and increase the excess by one. For the outgoing space take the opposite shifts.

## Modular ranks

The two linear eliminations and transferred ranks use the [filtered rank method](mixed-regular.md#ranks). For larger transfers split the unused middle coordinates into consecutive batches. Solve the same pivot equations in every batch, then concatenate the columns after an identical linear projection of the responses for every batch. The projection is a fixed sparse matrix over the prime field. This only lowers the computed additional rank. Rows already represented by pivot columns are verified to be zero before projection. The rank certificates use the identity $D^2=0$ on the quotient proved above.

## Overlapping signed intervals

Write $P,Q$ for the two consecutive normalized differentials and $B_j$ for the middle coordinates at signed degree $j$. Work over the prime field and use the decreasing filtration by minimum signed degree. The leading terms at $j$ of the incoming image and of the transposed outgoing image pair to zero. Indeed choose an incoming vector supported in degrees at least $j$ and a transposed outgoing vector supported in degrees at most $j$. Their full pairing is their pairing at $j$, and is zero by $QP=0$.

One may therefore certify the two ranks at $j$ on different intervals. An incoming image computed on $[l,j]$ and zero below $j$ gives such a vector by using the same source in the full map. Similarly the outgoing transpose may use $[j,u]$. In both cases the support on the missing side is automatic by triangularity. The same reasoning applies to a window containing $j$ in its interior. The two lower bounds at $j$ add to at most $\dim B_j$. When they exhaust each $B_j$ the total ranks exhaust the full middle space.

Here is how the [code](mixed-normal.cpp) counts leading terms. The initial order uses signed degree, decreasing pole order, then the multiplicities of $b_{0,3},b_{0,4},b_{0,5}$. The diagonal pivots at each stage have independent leading terms. On either side subtract from the other columns unique combinations of the chosen columns to make all its pivot coordinates zero. This is a triangular change of columns, using the recorded equal-degree eliminations and successive substitution in the filtration. The preceding transfer computes exactly these responses on coordinates not pivoted by either side. Projection makes fixed combinations of such columns.

A combination supported on the unused coordinates in degrees at least $j$ after this elimination has no missing component below $j$. Its own pivot coordinates are zero. On the other side the pivot columns pair to zero with the whole combination. In the first possible lower degree the invertible leading minor on those other pivot coordinates therefore forces them to be zero too. Repeating proves the assertion. The reversed argument applies to the transpose. Thus row elimination of the projected responses, using increasing order on the incoming side and decreasing order on the transposed outgoing side, gives valid lower bounds by signed degree. No equality between the projected and unprojected ranks is required.

## Implementation

In the [generator](mixed-normal.py) use the [moment formula](mixed-regular.md#the-finite-differential) separately for the two parts $D'$ and $X$. A term replacing one commuting letter by $r$ commuting factors, including any $A$ factors, raises the signed degree by $r-1$. In a replacement of an exterior letter the shift is $r$. Terms above the current upper bound can be omitted throughout the moment recursion since multiplication cannot lower the number of commuting factors or the exponent of $A$. The generator also discards powers of $A$ large enough to leave no pole.

The matrix code keeps the eliminated $B$ rows as auxiliary equations. Each substitution decreases the pole, so the value at a row is obtained recursively, taking the reverse order for the transposed system. The two substitution graphs are also checked on three input vectors and three output covectors. These probes test the implementation. Zero composition follows from the quotient argument above. All pivot and transfer operations use modular integers. A partial sum of $3000$ products of residues with one initial residue is at most $3000\cdot1008^2+1008<2^{32}$.

The first seven arguments are $T$, $n-1$, the excess shift $h$, the lowest and highest signed degrees, the highest pole, and the number of final multiplicities used in the ordering. The first invocation lists the single-letter coefficients required. The second reads them and takes the batch width and number of projection contributions per column as further arguments. The optional last argument $1$ or $-1$ restricts the transferred ranks to incoming or transposed outgoing respectively. The first line lists $T,n-1$, the three dimensions, the two diagonal ranks, the number left after diagonal elimination, the two additional ranks, and the remaining upper bound. Each further line gives a signed degree, middle dimension, two rank bounds and remaining upper bound there.
