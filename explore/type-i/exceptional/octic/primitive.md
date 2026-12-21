# The primitive adjoint octic is obstructed at order three

Fix the [exceptional solution through order two](../README.md) on the vector and trivector primaries. Add the level-two constant rank-five mode $B_{0,2}$. Use the [closed-coefficient-first disk](../descent.md#the-ordered-disk-and-its-transgression) with the adjoint trace on one factor, or the sum of the two adjoint traces for exchange symmetry. The equation extends through order two with unrestricted gauge jets. **No choice of the correction at order two solves the equation at order three.** The obstruction is linear in the primitive octic coefficient. The mixed trace in [the descendant solution](../descendants.md) has zero such coefficient.

Use $B=\operatorname{Tr}_{\rm ad}/30$ on the tested factor, $Q_0 A=A^2$, and the reduced heat units of [the tree calculation](../tree.md). Write $T_8$ for the symmetric polarization of $\operatorname{Tr}_{\rm ad}((\operatorname{ad}X)^8)$ with its diagonal value unchanged. For an adjoint basis $(e_i)^a$, with $i,j,k=1,\ldots,248$,, raise all three slots of $f_{ijk}=B([e_i,e_j],e_k)$ with the inverse of $B$. In the coordinate ring of the universal commuting triple $X,Y,Z$, write
$$
 W(X,Y,Z)= f^{ijk} T_8\big(
 X,X,X,X,X,(\operatorname{ad}Y)^5e_i,(\operatorname{ad}Z)^5e_j,e_k\big).
$$
The quotient here imposes the three brackets as polynomial equations, without taking a radical. The [colour calculation](colour.md) proves $W\ne0$ there. The two conserved probes below, combined with respective weights $1$ and $536$, give
$$
                    \boxed{168\,W(X,Y,Z)} .
$$
An ordinary numerical commuting triple cannot detect this class.

## The disk and order two

With $d$ holomorphic exterior differentiation in the coefficient order of [the top disk](../top.md), insert
$$
 \frac{1}{86400}\int B_{0,2}\,T_8(A,(dA)^5,A^2,A^2).
$$
The five one-forms are wedged. Moving the spectator to the front in the cyclic trace leaves the $\binom72$ words in five differentiated arguments and two pairs. Each has coefficient $2!/10!$, giving the prefactor $\binom72\,2!/10!=1/86400$. The disk is $Q_0$-closed after integration by [transgression](../descent.md). A second copy of this constant odd field is zero. It has no internal edge. Other constant top fields can be set to zero.

The passive field has length $-5$ and weight zero. On removing it, the order-two contact has length thirteen and weight ten. It is closed under $Q_0+\delta$ by the [marked identity and order bound](../top.md#the-correction-at-higher-orders). Here $\delta$ is the closed sewing to the two ordinary first disks. We show that the unrestricted integrated $H^{13}$ vanishes.

First use $Q_0$ at a point. The constant gauge algebra acts on the positive jets. Its cochains with coefficients in a finite representation split off the invariant coefficients. Indeed, for an orthonormal basis of a compact form, the anticommutator of the ordinary cochain differential with contraction by each basis element followed by its coefficient action, summed with the compact metric, is the coefficient Casimir. The bracket terms cancel by invariance of that metric. This is invertible on each nontrivial summand. For trivial coefficients invariant alternating forms compute cohomology by averaging, since infinitesimal Lie derivatives are homotopies. Their differential is zero by invariance. Consequently the constant invariant forms times the invariant positive complex compute the full cohomology. This comparison commutes with the positive-jet differential, which is equivariant. All spaces are finite at fixed length and weight.

On one factor the invariant exterior powers through thirteen have dimensions
$$
            (1,0,0,1,0,0,0,0,0,0,0,0,0,0).
$$
The [replay](primitive.py) averages the signed [permutation traces](../characters.py) over all cycle types. Thus the two factors allow constant cohomology in degrees $0,3,6$ in this range. Translation acts trivially on that cohomology factor, since there is no invariant positive class of weight one. The positive part at determinant weight two is the [two-current calculation](../columns.md).

Resolve total momentum before passing to the integrated complex. After $Q_0$ the exterior resolution sees just the currents and the primary fields, tensored with constant cohomology. Positive exterior homology is supported at weight at most five by [the syzygy bound](../columns.md#passing-to-the-integrated-equation). In the reverse order any unrestricted gauge factor makes total momentum free before the exact symmetry projections, and the same bound handles the purely closed terms. Hence the ordinary integrated $Q_0$ cohomology at weight ten is the tensor product just described, with the currents and primary fields taken modulo total derivatives.

Filter by the number of primary fields. The next differential $\delta$ acts on the current representatives and kills the constant factor. Contract the sum current and the two-form as in [the primary calculation](../columns.md#passing-to-the-integrated-equation), leaving the even two-form $R$ of length two and the shifted odd four-form $M$ of length three. The three possible remaining lengths are as follows.

* Thirteen exceeds the available weight.
* At ten only $R^5$ is possible with no derivatives. A two-form in five dimensions has a kernel. Scaling a kernel direction preserves the form and changes the determinant square, so the required polynomial is zero.
* At seven only $R^2M$ is possible. The [balanced momentum test](../columns.md#passing-to-the-integrated-equation) gives zero.

Thus the entire obstruction degree is zero already on this page, even without exchange symmetry. This proves existence through order two. No positivity condition on the correction is used below.

## Colour after imposing the brackets

Select fifteen open inputs on one factor, with the passive field first. Their length including the passive field is ten, and their weight is fifteen. The [comparison in colour length](../fifth.md#the-comparison-in-colour-length) shows that in fifteen slots every invariant except a single copy of shape $(5,5,5)$ is a sum of terms containing a bracket of two inputs. Indeed all the generating tensors of that comparison have even arity, so odd length requires a bracket. At all smaller odd lengths every invariant contains a bracket. Exactness of taking invariants at fixed degree permits this calculation in the quotient by the bracket ideal.

It follows that the only possible surviving dependence on the triple is the fifth determinant power under linear combinations of $X,Y,Z$. A block of six symmetric external arguments therefore gives zero. Any separated invariant product in fifteen arguments also gives zero, since one of the factors has smaller odd length. In particular any tree variation of an order-three correction vanishes on this quotient. The gauge differential inserts a bracket, and the closed differential inserts a separated quadratic or quartic. These facts apply also to corrections with undifferentiated gauge inputs.

For any surviving invariant separately symmetric in three blocks of five, evaluation on five copies each of $X,Y,Z$ determines its polarization. In the probes give each external wave one of these three colours. Write $n_{ij}$ for the number of arguments of colour $j$ in block $i$, with row and column totals five. For the $3$ by $3$ matrix of commuting variables $t$ the multiplying scalar is
$$
       [t^n]\det(t)^5\,
       \frac{\prod_{i,j=1}^3 n_{ij}!}{(5!)^3}.
$$
This follows by substituting the three row combinations and expanding the symmetric multilinear expression. No choice of representative of $W$ outside the quotient enters.

## Which graphs can remain

Take the known action through order two and omit the unknown order-three correction. Call the unique vertex containing $B_{0,2}$ the marked vertex. Count valences without that passive slot. With $u$ vectors the marked order-two valence is $12-2u$ and the marked first disk has valence ten. There are $4l+2$ sites and $5l+1$ edges for $l$ loops. The [weight bound](../top.md#the-correction-at-higher-orders) gives $3\ge l+\tfrac16\sum_{\substack{i\\\mathrm{sites}}} n_i$, where the $n_i$ are the vertex orders and at least one is positive. Hence $l\le2$.

**Trees.** An open sewing of the marked disk to an ordinary septic leaves an intact $A^2$ on the disk. An open sewing of a marked order-two vertex to an ordinary first disk would leave its closed slot external. A closed sewing always gives a separated invariant product on the open arguments. A one-factor term with no arguments on the ordinary side cannot occur because no ordinary vertex used here has just one closed field and no open fields.

**One loop.** A bridge vanishes, so the graph is a hexagon. Fifteen external inputs require total valence 27. For the marked first disk this leaves one ordinary quintic and four cubics. The quintic is $b A^4$ with $b=B_\eta$. Its closed slot must be internal, leaving three open arguments external. The quartic colour is a product of metrics, so a separated pair remains.

For the marked order-two vertex the excess over five ordinary cubics is $2u$. Every ordinary quintic vanishes by the same separated pair. For $u=2$ a lone ordinary septic cannot supply two internal trivectors. The only septic with more than one trivector needs three internal flags. The marked site has only two internal flags, so $u\le2$. Thus $u=0$ and all ordinary sites are cubic. A cubic with three closed fields cannot occur on the wheel. If the marked vertex supplies two internal trivectors, its ten-gauge invariant separates. If it supplies one, there is one internal open flag on its eleven-gauge tensor. A product of invariant factors has a separated factor. In a single metric or octic on Lie words all brackets would have to lie on the path from that flag. A surviving metric would then require an adjoint action on a commuting external argument, and an octic would have seven symmetric external arguments. These exhaust the [colour generators through eleven](../fourth.md).

The pure twelve-gauge marked vertex thus remains, with five ordinary gauge cubics. The latter contract its two internal flags by five successive commuting adjoint actions. The [length-twelve comparison](../fourth.md) leaves only the two-row tensor of shape $(6,6)$. For a single metric on Lie words, move brackets across the pairing by invariance until the two internal flags are at opposite ends of a chain. A surviving off-chain subtree can have only one external argument. The cycle therefore gives a trace of fifteen commuting skew actions, hence zero. An octic or twelfth trace has at least six symmetric external arguments if no external bracket remains. In a product with both internal flags on one factor another factor separates. With one flag on each factor the path of adjoint actions annihilates the invariant gradient at commuting external inputs, by infinitesimal invariance. This also kills any brackets on the path from that flag.

**Two loops.** A bridge or an articulation with separate cycles has zero projective kernel, in the second case because the two edge sets can be rescaled independently. For a marked order-two vertex the remaining order would be one. By the [induced-subgraph bound](../top.md#the-correction-at-higher-orders) there must be exactly one other site with more contractible flags than its order. Equality requires three mutual edges between that site and the marked one. In a bridgeless two-loop graph with ten sites both sites have valence at most three internally, so the pair would disconnect.

With the marked first disk, total valence $15+22=37$ leaves nine ordinary cubics. Both $\mu AA$ and $\eta\mu^2$ have one more vector than trivector, so all nine are gauge cubics. The graph is a theta. A bivalent marked site leaves at least six symmetric octic arguments if no bracket is untouched. At a trivalent marked site one internal flag must hit each of the two $A^2$ pairs, and the third must hit the spectator or one of the five differentiated slots. All other choices leave a bracket or six symmetric arguments. This exhausts the graphs.

## Two conserved probes

Write $e^1,\ldots,e^5$ for the coordinate covectors in volume order. The probes $\mathcal P,\mathcal Q$ have fifteen gauge labels, in five groups of three. In each group use the colours $X,Y,Z$ in that order. In group $j$ of $\mathcal P$ use the three momenta $e^j,e^j,-2e^j$. In $\mathcal Q$ keep the last three groups and replace the first six momenta by the following columns in the $e^1,e^2$ plane,
$$
             \begin{pmatrix}0&1&1&-1&1&-2\\0&-1&1&0&-3&3\end{pmatrix}.
$$
Each probe has zero total momentum. Use full signed polarization on the fifteen gauge labels, without division. In the following determinant products the positions $0,\ldots,14$ are the slots **before** that polarization. Write $[j_1\cdots j_5]$ for the determinant of the five indicated momenta in order. A covector can replace any label.

The [replay](primitive.py) sums the permutations by splitting the coordinate axes. Attach to each slot its symmetric colour block and the subset of the three determinants using that slot. For a single coordinate only assignments using three slots, with that coordinate once in each determinant, survive. For the plane use six slots, twice in each determinant. Moving the selected slots forward crosses one odd sign per transposition and one further sign for every determinant shared by the two slots. In the selected block sum all $3!$ or $6!$ assignments with the wave sign, the three local minors and a variable $t_{ij}$ for each slot from symmetric block $i$ receiving colour $j$. Multiplying the resulting polynomials and applying the displayed colour multiplier gives precisely the signed polarization. Simultaneously sorting slots before this calculation uses the same crossing rule.

## The iterated one-loop term

Let the two rows of the invariant of shape $(6,6)$ be symmetric separately. At weight ten in twelve gauge slots at least two are undifferentiated. Two in the same row give zero by oddness. Thus there is one per row and all other slots have one derivative each. Each row is alternating in its five momenta, so the kinematic tensor is the product of the two determinants up to one scalar. Two internal slots on the same row give zero because five commuting adjoint actions give a skew map. With one internal slot per row, the five ordinary cubic sites form one symmetric colour block and each remaining row another block. The resulting invariant on commuting inputs is some multiple of $W$.

Put the ordinary path on positions $0,\ldots,4$ and the two remaining rows on $5,\ldots,9$ and $10,\ldots,14$. At the marked site let $v,v'$ be the incoming momenta of its two flags. The kinematic product up to a common multiplier is
$$
 [0\,1\,2\,3\,4]\,
 \big([5\,6\,7\,8\,9]-5[v\,6\,7\,8\,9]\big)
 \big([10\,11\,12\,13\,14]-5[v'\,11\,12\,13\,14]\big).
$$
Indeed the internal flag can be the undifferentiated one. Moving it to a derivative position instead crosses the spectator with one minus. The signs of further movements cancel against the determinant, giving five equal terms.

Use the [ordered hexagon](../../README.md#the-hexagon) with the marked vertex last. For normalized edge times $t_0,\ldots,t_5$ summing to one, Kirchhoff conservation gives
$$
 v=\sum_{\substack{0\le j\le4\\\mathrm{path\ sites}}} u_j p_j,\qquad
 v'=\sum_{\substack{0\le j\le4\\\mathrm{path\ sites}}}(1-u_j)p_j,\qquad
 u_j=t_5+\sum_{\substack{0\le h<j\\\mathrm{path\ edges}}}t_h .
$$
Here $p_j$ is the momentum assigned to slot $j$. On the uniform simplex,
$$
 \mathbb E(u_j)=\frac{j+1}{6},\qquad
 \mathbb E(u_j(1-u_k))=\frac{(j+1)(5-k)+\max(j-k,0)}{42}.
$$
Each pair of distinct edge times has moment $1/42$ and a repeated one has moment $2/42$. The second moment is needed when both internal slots are differentiated.

After this average the two scalar kinematic probes are
$$
     (-38900736000,\ 72576000),\qquad
             -38900736000+536\cdot72576000=0.
$$
The unknown correction coefficient, the common wheel factor and its colour multiplier therefore drop out simultaneously.

## The two-loop signs

Orient each arm from the ordinary cubic to the marked disk, in the arm order $A,B,C$ of [the theta integral](../../../twoloop-universal/twoloop.py). For this calculation the letters $A,B,C$ on arms are path labels. Let the three edge lengths be $p,q,r$. A path longer than five gives zero by the determinant bound. The interior sites in arm order occupy positions $0,\ldots,7$.

An external argument on an arm acts by the adjoint action, since an ordinary cubic with slots external, incoming, outgoing is $B([X,e_i],e_j)$ on the corresponding colours. On commuting inputs these actions commute. Their sum over the three arms annihilates the invariant $f^{ijk}$ at the ordinary end. Thus each action on the middle arm can be placed on the first or third arm with a minus. Use the three coefficient pairs
$$
                      (1,0),\quad(-1,-1),\quad(0,1)
$$
for the arms. This leaves the five linear external arguments on the octic and ten adjoint actions. Each of the two independent arms must take exactly five, since six symmetric slots give zero. With actions on the first and third arms instead of the first and second, the colour is $-W$ by the interchange of two slots on $f$.

At the marked endpoint put the two bare external arguments from the $A^2$ pairs at positions $8,9$ and the five remaining linear arguments at positions $10,\ldots,14$. In each pair take the exterior argument before the internal one, giving the action $[X,e_i]$. The two orders cancel the factor $1/2$ in $A^2=[A,A]/2$. Alternating positions $8,9$ uses the determinant of the two arm coefficient pairs. In particular only their different-arm assignments remain. They give one position to each independent arm, so the eight interior sites must split four and four.

For clarity, label the three internal slots $15,16,17$ in arm order. Assign the two bracket hits to arms $i,j$ and the linear hit to arm $k$, numbered from zero. Insert $15+k$ at position $t=0,\ldots,5$ in the list $10,\ldots,14$, then append $8,15+i,9,15+j$. Use the parity of this permutation of $8,\ldots,17$, the determinant of the arm coefficient pairs for $i,j$, and the minus from interchanging the second and third arms. For $t>0$ include $(-1)^{t-1}$ to put the differentiated internal momentum first in the determinant. The [six arm assignments](primitive.log) give the coefficients $2,-10$ for the spectator and the sum of derivative hits, for **each** fixed $k$.

Let $v_k$ be the incoming momentum from arm $k$ at the disk. Their sum is minus the sum of the momenta in slots $8,\ldots,14$, before any heat integration. Thus the common marked-end determinant is
$$
 \begin{aligned}
 &6[10\,11\,12\,13\,14]
   -10\sum_{\substack{0\le k\le2\\\mathrm{arms}}}[v_k\,11\,12\,13\,14]\\
 &=2\big(8[10\,11\,12\,13\,14]+5[8\,11\,12\,13\,14]+5[9\,11\,12\,13\,14]\big).
 \end{aligned}
$$
In particular no unaveraged internal current remains.

## Summing the four theta graphs

For an interior site $j$ at distance $h$ from the ordinary endpoint on an arm of length $n$, put $w_j=(n-h)/n$ and let $L$ be the sum of $w_jp_j$ over the eight interior sites. The ordinary endpoint has zero momentum and the marked endpoint has weight zero in this sum. The [two-loop kernel](../../open_theta.py) uses the ten-column determinant with columns
$$
 (L,0),\quad (0,L),\quad
 (p_j,0)\text{ on }A,\quad
 (p_j,p_j)\text{ on }B,\quad
 (0,p_j)\text{ on }C.
$$
In its Laplace expansion put all interior positions on $A$ and enough on $B$ in the upper four, and all remaining positions in the lower four. Use the determinant shuffle sign. **Independently** choose the middle-arm positions that act on the first arm in colour, again making four positions there. This latter choice has the single common sign $(-1)^{q-1}$.

Use the edge and vertex order of [the open theta signs](../../open_theta.py). Adding the passive slot and seven odd open arguments before the marked vertex's three internal flags adds an even block. Bringing the passive slot to the front crosses the eight other external arguments. Thus the Wick sign remains $-1$ in all four cases. The signed heat multiplier includes
$$
  \frac{(5-p)!(5-q)!(5-r)!}{6!(p-1)!(q-1)!(r-1)!}
$$
and the sign of the incidence and cycle determinant. The endpoints are distinguished, so only permutations of arms of equal length divide the result.

The last two columns are the [integer probe sums](primitive.log) before the heat multiplier, Wick sign, middle-arm sign, symmetry division and the common $2/86400$ of the marked endpoint.

| Lengths | Signed heat | Wick | Middle | Divisor | $\mathcal P$ | $\mathcal Q$ |
|---|---:|---:|---:|---:|---:|---:|
| $(1,5,5)$ | $1/17280$ | $-1$ | $1$ | 2 | $-3483648000$ | $-87091200$ |
| $(2,4,5)$ | $-1/17280$ | $-1$ | $-1$ | 1 | $-3483648000$ | $-87091200$ |
| $(3,3,5)$ | $1/17280$ | $-1$ | $1$ | 2 | $-3483648000$ | $-87091200$ |
| $(3,4,4)$ | $-1/25920$ | $-1$ | $-1$ | 2 | $-5225472000$ | $-130636800$ |

Restoring these factors gives
$$
 \begin{aligned}
 (\mathcal P,\mathcal Q)_{\mathrm{theta}}
 &=\frac{2}{86400\cdot17280}\left(\frac12+1+\frac12+\frac12\right)
                         (3483648000,87091200)W\\
 &=\left(\frac{35}{3},\frac7{24}\right)W,\\
 (\mathcal P+536\mathcal Q)_{\mathrm{full}}
 &=\left(\frac{35}{3}+536\cdot\frac7{24}\right)W=168W .
 \end{aligned}
$$
The [nonzero colour coefficient](colour.md) of $240(1-\mathrm i)$ in the normalized determinant projection therefore gives $40320(1-\mathrm i)$. This rules out the prescribed primitive disk already on restriction to its constant wave. Adding any [decomposable disk with a marked primitive](../descent.md#an-explicit-primitive) at the same level cannot change existence, since its marked correction has an inverse using the negative generator and the same square-zero constant.

Run <code>python3 -IB primitive.py | cmp - primitive.log</code> in this directory.
