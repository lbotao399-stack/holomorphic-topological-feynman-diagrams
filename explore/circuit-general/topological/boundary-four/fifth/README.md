# Four graph loops on the half-plane

The fifth Poisson insertion has ten edges and seven vertices including the two observables. This gives four independent cycles for a connected graph. In [the same heat-image gauge](../README.md) we obtain all its individual weights and the two-observable operator for arbitrary Poisson and observable jets. The geometric reduction below uses the odd insertion parity before the summation over image signs. It needs the order-five period lattice but no values from a graph table.

* Of \(30^5=24\,300\,000\) labelings with ordered outgoing pairs, \(8\,644\,192\) give a nonzero raw weight.
* Aerial permutations, pair order and reflection leave 3570 representatives. There are 295 odd stabilizers, 762 remaining cases missing a ground, 313 further products and 15 further bridge zeros. We evaluate all 2185 remaining integrals, of which 1062 are nonzero.
* [weights.json](weights.json) gives the signed integral of each representative and the resulting nonzero coefficients with reflection partners separated. Use the [earlier ordering and normalization](../README.md#original-integrals-and-graph-coverage).
* On a target plane the order-five operator has 2112 nonzero jet monomials. The two bracketings of the full product through order five agree on all 11860 nonzero order-five monomials, expanding arbitrary jets including those of the Poisson coefficient. Omitting the entire outer operation of order five leaves 9814 unequal coefficients.

## Sharp additive group at each aerial loop count

In a connected aerial graph, \(m\) edges ending on aerial vertices give \(m-4\) independent cycles there. In **each** of the five rows the additive group of signed raw integrals is precisely \(\frac1{46080}\mathbb Z\). For the upper bound [check.py](check.py) verifies the denominator of every member. The indicated integer combinations give the lower bounds, each evaluating to \(1/46080\). The argument also covers connected aerial classes removed by exact zeros.

| Aerial cycles | Direct integrals | Nonzero | Witness |
|---:|---:|---:|---|
|0|73|60|\(I_{0102051315}+I_{0102051613}=(-18+19)/46080\)|
|1|349|230|\(I_{0101052635}\)|
|2|703|380|\(I_{0102053624}\)|
|3|718|297|\(-I_{0104232645}\)|
|4|342|95|\(-I_{0314232645}\)|

## The extra edge and an alternating reduction

Use the [ordered-height transform](../README.md#the-ordered-height-transform). [graph.py](graph.py) first deletes bridge cases. A bridge after identifying the grounds separates \(r\) aerial vertices from both grounds, with at least \(2r-1\) internal forms. Translation parallel to the boundary and common positive dilation annihilate those forms on a \(2r\)-dimensional space.

For the rest keep the grounds distinct and add an auxiliary edge directed from 0 to 1. In an original orientation its unique required frequency to satisfy conservation equals
\[
 b(k)=-\sum_{h_e=1}\epsilon_e k_e .
\]
This is a nonzero linear functional on the original circulation space, since there is a path from 0 to 1 in the physical graph. Nonnegative circulations in the enlarged graph give the half with \(b(k)\ge0\). Projection to the original chord frequencies still uses determinant one in the tree elimination, since the last equation solves for the extra frequency with unit coefficient. The other half has the conjugate phase and opposite sign by reversing all physical frequencies. Thus we use twice the positive half for the odd imaginary part.

The enlarged graph has dimension \(11-7+1=5\) of circulations. Triangulate as before by simple directed cycles. Each cycle has phase coefficient equal to its incidence on the auxiliary edge, either zero or one. For each full simplex at least one is one. Drop the auxiliary edge when forming the real linear forms. The [radial integral](../README.md#removing-the-phases) already has one common sign, so its result uses only the real cycle rows \(H_1,\ldots,H_5\). Including both halves, the normalization for the signed logarithmic volume sum is
\[
 -\frac{\pi}{2}\frac{1}{2^m(2\pi)^5}=
 -\frac1{64\,2^m\pi^4}.
\]

Write \({\bf1}\) for the row of five ones. On the simplex, including its common inward displacement, the [signed logarithmic volume](../volumes.md) satisfies
\[
 J(H_1,\ldots,H_5)
 =\sum_{i=1}^5(-1)^{i-1}
 J({\bf1},H_1,\ldots,\widehat H_i,\ldots,H_5).
\]
Indeed, after clearing denominators the identity is the cofactor expansion of \({\bf1}\,x\det H\) by the five linear factors \(H_i x\). It holds also at singular \(H\). Apply the identity **before** assigning the heights and the lower signs. Each term now depends on only four physical edge sets of cycles, with the incidence sign of the omitted cycle. Sorting the retained cycles contributes its permutation sign. Identical signed faces combine and opposite ones cancel.

[integrate.cpp](integrate.cpp) implements this reduction and expands the surviving terms. The sorted-location permutation gives the height sign. Every physical edge adds one in each gap at and below its higher endpoint, and the chosen lower sign in each gap at and below its lower aerial endpoint. A lower tail contributes that same sign to the coefficient. For fast exact addition these five small gap integers use successive base-16 digits. The sums along a simple cycle are even and at most ten by the five aerial vertices of degree at most two on the cycle. Thus there is no carry, and after division by two they fit in three bits each. Sorting four packed rows retains the permutation sign, and repeated rows give zero. Row and column permutations of the resulting matrices use [the same signed canonicalization](../simplex.cpp). Across all graphs 8,403,362 nonzero matrix multiplicities use only 42,632 distinct size-five matrices.

## Certification

The displacement recursion uses [the same coefficient bounds](../volumes.md#regular-steps) and four-column receipt format as before. To reduce memory the last integration is performed once per size-four child. At each regular step accumulate that child's contribution to the change of the size-five value. At the endpoint subtract its positive-power reconstruction from that value. Then sum with the cofactor signs and multiplicities. Linearity gives the same exact expression. In the error proof, each of the at most 25 signed size-four minor occurrences in a terminal matrix is now divided separately. Consequently 25 times the previous size-five error bound suffices by the triangle inequality. All earlier sizes retain their original bounds.

By [Banks, Panzer and Pym, Theorem 1.2 and Table 1](https://arxiv.org/pdf/1812.11649) with \(n=5\) and two real targets, the integral multiplied by \(11520\cdot2^m\) is an integer. The absolute convergence and logarithmic cross-ratio hypotheses hold by the [same image argument](../README.md#original-integrals-and-graph-coverage). If \(S\) denotes the signed volume sum, the lattice coordinate is therefore \(-180 S/\pi^4\). The checker encloses every one of these coordinates within \(1/100\) of a unique integer before using it in the physical operator.

From this directory run

~~~sh
python3 -B check.py
python3 -B check.py --arithmetic
~~~

The first command generates all circulations, compiles and runs the integer evaluation, and compares [volumes.txt](volumes.txt) and [weights.json](weights.json). The second begins with the stored signed volume sums. Both perform the rational enclosures, reconstruct the full order-five table and test associativity using the independently stored lower orders.

The alternating face reduction also gives [an all-odd vanishing criterion](blocks.md). Its separate replay is

~~~sh
python3 -B blocks.py
~~~
