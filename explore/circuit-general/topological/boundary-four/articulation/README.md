# Cutting the half-plane integral at an aerial vertex

Consider the [harmonic boundary integral](../README.md#original-integrals-and-graph-coverage) with both ground labels present and connected aerial graph. Keep the two grounds distinct in the physical multigraph. A nontrivial cycle block is a maximal set of edges joined by chains of cycles sharing edges. Parallel edges may form a cycle of length two. The rank of a block is its number of independent cycles. Ignore single-edge bridges when recording ranks. The sum of the ranks is \(n-1\) for \(n\) Poisson vertices.

**Result.** At any odd \(n\), every such integral with block ranks at most four is determined by the tables at orders [one and three](../weights.json) and [five](../fifth/weights.json). An odd-rank block implies zero by [circulation reversal](../fifth/blocks.md). If there are \(k\) rank-two and \(l\) rank-four blocks, the least common denominator of raw weights at these counts is exactly
\[
 \boxed{2\cdot24^k\cdot23040^l}.
\]
There is a single signed graph realizing the reciprocal for **every order of these blocks in a chain**. This allows arbitrarily many independent cycles. It makes no assertion about primitive blocks of higher rank. The result retains the original ordered slots, so the same weights operate on unrestricted target-space jets.

## The cut and its measure

Delete one aerial articulation \(q\). Consider one connected component of what remains, together with \(q\) and all the original edges between them. Let \(N\) count its aerial vertices excluding \(q\), and \(s\) the number of outgoing arrows of \(q\) in this part. The wedge in the part uses \(2N+s\) one-forms.

* With no ground in the component, simultaneous real translation and positive dilation annihilate every form and act freely. Thus \(s=0\) is necessary for a nonzero contribution.
* With one ground \(u\) in it, dilation about \(u\) gives \(s\le1\).
* Since the two slots of \(q\) are used, it must send exactly one arrow into each one-ground component if the grounds separate. Otherwise both arrows go into the component containing both grounds.

For a ground-free component normalize \(q=i\) by translation and dilation. The pushforward from its internal vertices is a constant by transitivity. Add edges from \(q\) to 0 and 1, in that order, to make a two-observable graph. Its raw integral equals the constant times \(1/2\). Thus this component contributes **twice** the integral of its enlarged graph. This rule applies at every insertion order. In particular an odd \(N\) gives zero by reflection fixing \(q=i\).

For a component with one ground \(u\) put
\[
 \theta_u=\arg(q-u)/\pi .
\]
Dilation about \(u\) permits normalization to \(\operatorname{Im}q=1\). The remaining pushforward of the \(2N+1\) forms is \(F_u(\theta_u)d\theta_u\). Put the form from \(q\) first. Moving the other vertex pairs has even sign. Absolute integrability follows by the [direction multiplicity argument](../README.md#original-integrals-and-graph-coverage) on this section. Prescribing all the directions gives affine linear equations on the \(2N+1\) real variables, with invertible coefficient matrix at a regular preimage. The same reasoning applies to the ground-free section with \(2N\) variables. Thus these pushforwards are integrable even without a vanishing weight at either angular endpoint.

Vertical reflection through \(u\) changes the sign of every angle form. It reverses the internal orientation by \((-1)^N\) and sends \(d\theta_u\) to \(-d\theta_u\). Consequently
\[
 F_u(1-t)=(-1)^N F_u(t).
\]
For \(q=x+iy\) the angle map to \((\theta_0,\theta_1)\) has image \(0<\theta_0<\theta_1<1\) and Jacobian \(y/(\pi^2|q|^2|q-1|^2)>0\). Intersecting the two rays gives the inverse. Up to the already computed ground-free constants, the integral for the ordered slots left, right is
\[
 \int_{0<s<t<1} F_0(s)F_1(t)\,ds\,dt .
\]
Reversing those slots changes its sign.

For odd \(n\) the two remaining \(N\)'s have the same parity, since every nonzero ground-free component has even \(N\). Simultaneous reflection preserves the integrand and exchanges the two triangles. The integral is therefore half the product of the two unweighted moments. If both \(N\)'s are odd it vanishes. When both are even, cap the left part by adjoining \(q\to1\) **after** its retained arrow. Cap the right part by adjoining \(q\to0\) **before** its retained arrow. A ground arrow equals \(d\theta_u\). The left and right capped integrals are respectively
\[
 I_L=\int_0^1(1-s)F_0(s)\,ds,\qquad
 I_R=\int_0^1t F_1(t)\,dt.
\]
Each is half its unweighted moment. Thus the signed left-right product is \(2 I_L I_R\), with a minus for the opposite original order. If the grounds remain together, simply retain that part with its two original slots. In both cases multiply by the ground-free factors above.

## Reduction and the sharp denominator

Cut whenever at least two components after removing \(q\) contain aerial vertices. All capped graphs have smaller arity and connected aerial graph. No cycle crosses an articulation, and the new edges end at new pendant grounds. Thus the nontrivial cycle blocks are distributed among the factors with their ranks unchanged.

Here is why this is sufficient. Two distinct cycle blocks meet at most at one vertex, since two disjoint routes between common vertices would join them by a cycle. The decomposition into such blocks and bridges has a tree of incidences with its articulation vertices. Indeed a cycle of incidences would again join the blocks, while connectedness is inherited from the physical graph. A ground cannot be an articulation because the aerial graph is connected and the other ground is incident to it. If two nontrivial cycle blocks remain, an articulation between them separates two components with aerial vertices. A cycle cannot consist of that articulation and a single ground alone since its two targets must be distinct. This supplies the required cut.

At the end a factor with one nontrivial block of rank \(r\) has \(r+1\) aerial vertices. A factor without any has one aerial vertex and weight \(\pm1/2\). If a cut creates \(a\) factors its multiplier in absolute value is \(2^{a-1}\). The factors of size one cancel their corresponding powers of two. With \(k+l>0\) the total nontrivial multiplier is \(2^{k+l-1}\). The raw denominators at arities three and five divide 48 and 46080. Therefore
\[
  \frac{48^k46080^l}{2^{k+l-1}}=2\cdot24^k\cdot23040^l
\]
is an upper bound in the sense of divisibility. The tree case \(k=l=0\) gives \(1/2\) directly.

For sharpness take the graphs 031223 and 0314232645. Their only ground arrows are from vertices 2 and 3 respectively to 0 and 1. Their signed weights are \(-1/48,-1/46080\), and each has just one nontrivial block, respectively of rank two and four. Reverse the ordered slots at vertex 3 in each, making the weights positive. Concatenate any word of these graphs by identifying vertex 3 on the left with vertex 2 on the right and deleting their two now-interior ground arrows. The joined vertex sends first to the retained left target and then to the retained right target. At each cut the caps return exactly the two original orders. The result has \(1+2k+4l\) Poisson vertices and weight
\[
 2^{k+l-1}48^{-k}46080^{-l}
   =\frac{1}{2\cdot24^k\cdot23040^l}.
\]

## All magnitudes for rank-two blocks

For \(k\ge2\), only three nonzero magnitudes are possible with \(k\) rank-two blocks alone,
\[
 \frac{2}{24^k},\qquad \frac{1}{24^k},\qquad\frac{1}{2\cdot24^k}.
\]
To see this, a terminal cycle block away from both grounds has an attachment \(q\) sending no arrow into it. Its closure has three aerial vertices, with \(q\) going to the two grounds and the other two vertices each going to \(q\) and to each other. This is 012423 of weight zero. A terminal bridge away from both grounds is impossible since it would end in an aerial vertex of degree one. Thus for nonzero weight the incidence tree is a chain between grounds. An intervening bridge separating the grounds with aerial vertices on both sides also gives zero. The side into which it points then uses all its outgoing slots on one ground and its own vertices, so common dilation kills its top wedge.

Each interior cycle block in the chain has a cap at each end. Both grounds in its closure are hit exactly once by distinct vertices. Of the nonzero connected third-order representatives only 031223 meets that condition, giving magnitude \(1/48\). At either end the possible magnitudes are \(1/24,1/48\). Multiplication proves the list. To realize the larger end value use 010202 with its single arrow to 1 removed for joining on the right. For the smaller use 010223 in the same manner. For an end joined on the left exchange the grounds and reverse the ordered slots at the joining vertex. These two changes preserve its sign. With \(s\) smaller ends the resulting signed chain weight is
\[
 \frac{2(-1)^s}{2^s24^k}.
\]

## Additional decorations at even or odd order

Attaching the four non-root vertices of 0124232324, 0124232334 or 0124252645 at any old vertex, discarding only the two ground arrows of the new root and retaining the old vertex's slots, multiplies the integral by
\[
 -1/5760,\qquad -1/11520,\qquad -1/7680
\]
respectively. This follows directly from the ground-free constant rule and the stored order-five weights. It can be iterated on an arbitrary graph of either parity.

## Replay

~~~sh
python3 -B factor.py
~~~

[The calculation](factor.py) uses a separate lowpoint search on the physical multigraph. It checks every eligible fifth-order representative by all 715 applicable cuts and the 715 corresponding reversals of the two root arrows against the integrated table. The checks include all 404 representatives with multiple cycle blocks among the 2307 connected aerial, two-ground representatives. Further tests exercise 56 chains with specified end types, all 254 mixed words of one through seven blocks, and 120 repeated decorations. These latter tests check graph construction and factorization arithmetic. [Recorded counts](result.json).

[The angular calculation](angles.md) treats a complementary family of either parity and unbounded block rank. It allows arbitrary polynomial insertions in the specified lifts of all propagator angles and gives a uniformly nonzero word.
