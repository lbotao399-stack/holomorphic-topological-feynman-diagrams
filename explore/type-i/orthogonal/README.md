# Type I local heat equation at every string order

On flat $\mathbb C^d$ with $d\ge3$ odd take the defining orthogonal trace, the holomorphic divergence kernel and the type I projections of the first disks. With the disk products fixed by the annulus, the integrated local equation has a solution at every order at
$$
                             N=2^d .
$$
Use formal traces with every empty trace evaluated at $N$, then specialize to skew matrices of that rank. In five complex dimensions this construction extends the [five computed gauge terms](../README.md#the-eight-gauge-input-two-loop-ward-equation) and their one-closed-field sewn image. It includes the [closed descendants](descendants.md). It allows the other higher disks and closed vertices to vary.

The physical rank and the cohomological cancellation mechanism in dimensions three and five are due to [Costello–Li, III.B–D](https://arxiv.org/pdf/1905.09269#page=30). Here the operations are the repository's local heat contacts. The proof follows the [balanced calculation](../../taxonomy/10d-order-three/exchange/primary/recursion.md), accounting for skew transpose, nonzero empty traces, the constant top primary and the fixed two-loop gauge projection. The claim concerns the local integrated equation. It imposes no global boundary condition or choice of finite-scale effective action.

## The annulus and the primary cubic

Use the [ordered disk convention](../../taxonomy/10d-order-three/exchange/primary/sphere.md#currents-and-the-annulus-sign) with odd open field $c$, $Q_0c=-c^2$, cyclic factor $1/(k+1)$ and first-disk coefficient $d_k$ on the alternating rank-$k$ operation. Use its multiplier $\sigma$ on closed sewing. For comparison with the [type I Hamiltonian convention](../README.md#signed-primary-bv-sewing) set $c=-A$. Thus $Q_0 A=+A^2$ and the primary disks have even open arity. Keep the common heat unit stripped as in the [wheel calculation](../gravity/charge.md).

The first equality below is the weight trace on the second exterior power of the defining representation $V$. Write $X$ for a gauge argument. With $q=d+1$ the reduced polarized wheel on equal colours is
$$
\begin{aligned}
 \operatorname{Tr}_{\Lambda^2 V}e^{tX}
   &=\tfrac12\big((\operatorname{tr}_V e^{tX})^2-
                               \operatorname{tr}_V e^{2tX}\big),\\
 \tfrac12\operatorname{Tr}_{\rm ad}((\operatorname{ad}X)^q)
   &=\tfrac{N-2^d}{2}\operatorname{tr}_V X^q+
     \frac14\sum_{\substack{2\le r\le q-2\\r\ \mathrm{even\ split}}}
           \binom qr\operatorname{tr}_V X^r\operatorname{tr}_V X^{q-r}.
\end{aligned}
$$
The common determinant of the first $d$ momenta has been removed. For each unordered partition of the external slots into two nonempty even blocks the coefficient is $1/2$. At $2r=q$ there are $\binom qr/2$ such partitions.

The primary polyvector ranks retained by the involution are odd. For the split $r+s=q$ sew the ranks $r-1,s-1$. In the ordered disk formula, omit the spectator in position $j$ of the first block, numbered from zero. Its exterior sign, including conservation, is $(-1)^{r-1+j+d-j}=1$. The $r$ choices cancel the cyclic denominator. On the second block divergence cancels the other cyclic denominator. Reversing the two blocks has even permutation sign. The two assignments to the two ends cancel the half-bracket factor, also when the ranks coincide. The required product is therefore
$$
             \boxed{\sigma d_i d_{d-1-i}=-\tfrac12,\qquad
                    1\le i\le d-2,\quad i\ \text{odd}.}
$$
Only the single trace remains. It vanishes at $N=2^d$ and has nonzero evaluation on one rotation for every other rank at least two with these products. In dimension five the nonempty split contributes $15/2$ on equal colours before exchange. In dimension three it gives $3/2$. Polarization gives all colours because the alternating momentum determinant absorbs the external odd sign. [Direct adjoint sums](disks.log).

For odd primary ranks $i,j,k$ with $i+j+k=d$, write $g_{ijk}$ for the symmetric coefficient in the [order-two sphere cubic with factor $1/3!$](../../taxonomy/10d-order-three/exchange/primary/sphere.md#projecting-the-two-primary-equation). Length and weight leave no derivatives on this cubic. Test two primaries of ranks $i,j$ and $i+j$ open slots. The order argument below excludes loops here. On a hyperbolic plane in an isotropic basis take the diagonal matrix with entries $1,-1$, zero elsewhere. Its odd powers equal itself. Hence projecting the two open gradients to skew matrices changes neither. The classical gauge differential vanishes on this commuting line and both sewings have trace two. Use the first $i+j$ coordinate covectors as open momenta, the two corresponding blocks of dual vectors as the two polarizations, and minus the other block's sum as each primary momentum. Both divergences vanish. In the interleaved order of each odd primary coefficient followed by its own block of odd derivatives the alternating coefficient is one. Moving both primary coefficients to the front changes both terms by the same sign. The two sewings in the indicated order give
$$
       2(-d_i d_j+\sigma g_{ijk}d_{d-1-k})=0,\qquad
       \boxed{g_{ijk}=-2d_i d_j d_k}.
$$
In the closed term multiplication by the two primary blocks leaves the complement in the differentiated disk current. Its coefficient sign is $(-1)^{i+j}=1$ and the complementary orientations occur twice. In the open term the sign is the one of $Q_0c=-c^2$. The [independent exterior calculation](signcheck.py) checks [5,532 ordered choices](signcheck.log) in dimensions three through nine. The top-rank primary has constant holomorphic coefficient and cannot occur in this triple. Its first disk need not be fixed by the annulus.

## Counting the unoriented graphs

Write $B_r$ for the closed $r$-form dual by volume to a primary of rank $d-r$. Thus $r=0,2,\ldots,d-1$. Its length is $r-1$ and its weight before differentiation is $r$. The open letter has length one and weight zero. Each holomorphic derivative raises weight by one. The order-$n$ interaction and contact have respectively
$$
 \begin{array}{c|cc}
       &\text{length}&\text{weight}\\ \hline
 \text{interaction}&(d-3)n+3&dn\\
 \text{contact}&(d-3)n+4&dn.
 \end{array}
$$
If $h$ is the number of occupied traces and $m$ the number of closed inputs, impose $h+m\le n+1$. The gauge cubic has order zero and the first disks order one. The disk on $B_r$ has $d-r+1$ open inputs and $d-r$ derivatives. There is no other interaction at these two orders.

A connected tight contact with $L$ loops has $V=(d-1)L+2$ vertices and $E=dL+1$ edges. Let $c_{\rm cl}$ count closed edges. Such an edge removes lengths $r-1,s-1$ with $r+s=d+1$ and inserts one derivative. Each open edge removes length two. The determinant weight is $dL$. Thus
$$
 n=\sum_{\substack{i\\\mathrm{vertices}}}n_i+L-c_{\rm cl}.
$$
This follows from weight even for $d=3$. A skew contraction is the difference of the ordinary and transposed gluings divided by two. Joining distinct trace words loses at least one occupied word. A self-gluing gains at most one, including a twisted gluing. Any empty trace becomes a scalar. With $j$ open joins, carrying out the edges of a spanning tree first gives $j+c_{\rm cl}\ge V-1$. Hence
$$
\begin{aligned}
 h+m&\le\sum_{\substack{i\\\mathrm{vertices}}}(h_i+m_i)
               +E-3c_{\rm cl}-2j\\
     &\le n+2V-1-2(j+c_{\rm cl})\le n+1 .
\end{aligned}
$$

For $n_i\ge2$ one has $m_i\le n_i+1\le2n_i$. The initial vertices satisfy $m_i\le n_i$. Thus $L\le n$. For a chosen vertex $i$ let $a$ count the other vertices with $m_j>n_j$. Each costs at least two orders. At most $L+a$ closed edges are internal to those vertices and $i$. The others use at least one flag at a remaining vertex. Thus $n-n_i\ge L+2a-(L+a)=a$. For $a=0$, absence of self-edges gives the stronger $n-n_i\ge L$. Every loop therefore uses only lower interactions. For initial vertices only, $n=m+L+c_{\rm cl}$, excluding loops in the two-primary order-two test. A tree has one edge. Its only terms linear in the new vertex use the gauge cubic through an open edge and the first disk through a closed edge. They give $Q_0+\delta$.

These counts hold also for one marked contact. At fixed order the sums are finite. The trace bound controls the number of closed inputs even though $B_0$ contributes length $-1$. That odd constant has square zero.

## The dihedral trace complex

Take the single-trace complex of [positive jets](../../taxonomy/10d-order-three/exchange/primary/modules.md#the-single-trace-before-integration) before integration. Skew transposition reverses a word of $r$ odd letters with sign $(-1)^{r+\binom r2}$. This gives an involution on cyclic words commuting with $Q_0$ and with translations. Indeed on splitting a letter the change in the reversal sign cancels the change in the position sign of the derivation and the cyclic identification. Equivalently $c\mapsto-c^t$ intertwines $-c^2$ since the transpose of the square of an odd matrix is minus the square of its transpose. Take the invariant summand, equivalently the quotient by this signed reflection.

For clarity, in $d$ variables the diagonal Koszul resolution gives polynomial differential forms for Hochschild homology. On positive weight the Euler homotopy contracts exterior differentiation, so cyclic homology in degree $r-1$ is the quotient by exact forms, identified by differentiation with the closed $r$-forms. Removing the constant gauge algebra leaves the positive single traces as in [the single-trace proof](../../taxonomy/10d-order-three/exchange/primary/modules.md#the-single-trace-before-integration). Equivalently use the [skew-block resolution](../exceptional/three.md#cohomology-of-the-source) with the number of transposed directions equal to the weight bound. The representatives are all total derivatives of $\operatorname{tr}((\partial c)^r)$ for $1\le r\le d$. Reversing the exterior indices adds $(-1)^{\binom r2}$. Exactly the **even** $r$ remain. Their independence follows on one orthogonal plane, since every positive even power there has nonzero trace. [Direct rational ranks](traces.log) for up to six distinct derivatives.

Let $D$ be the polynomial ring in the $d$ total momentum coordinates. There is a $D$-linear splitting into these currents and contractible pairs. Indeed the [free quotient argument](../../taxonomy/10d-order-three/exchange/primary/modules.md#freeness-of-the-quotient) uses the $d$-variable Koszul complex. For $r$ positive slots the homology in exterior degree $i>0$ is the $(i+r)$th exterior power of the coordinate labels before cyclic projection. Its alternating generators are all in the currents. The undifferentiated current generators inject modulo total momentum in the positive complex by their minimum weight $r$. The quotient therefore has zero first Koszul homology and is graded free. The dimension shift for splitting its acyclic differential uses global dimension $d$. Averaging the resulting contraction and projection over reflection preserves translations and the current inclusion.

On $B_r$ for even $r>0$ the first disk variation is a nonzero multiple of the length-$r$ current by the divergence calculation above. Both linear modules are the $r$th syzygy of the residue field over $D$, with their generators of weight $r$. Invert this map on the current summands. Together with the contraction on the other trace pairs it gives an odd derivation on products whose anticommutator with $Q_0+\delta$ counts paired factors. Divide by that count when positive. It is zero only on the unit and the odd constant $B_0$ at weight zero. This contraction preserves $h+m$, never lowers $m$ and commutes with all translations, so it passes to the ordinary integrated quotient.

## Solving the graph equation

First use the [marked quadratic identity](../../../subject/foundations/bv/marked/README.md#the-signed-identity-before-imposing-the-equation) before setting any contacts to zero. Divergence on a contracted flag acts on the entire surviving product at a collapse. The flag constraint is respected by the square-zero divergence. The identity is polynomial in the value of an empty trace. At all sufficiently large integer ranks the formal dihedral words are independent by the [disjoint cycle test](../exceptional/three.md#injectivity), using as many coordinates as letters. This proves the polynomial identity coefficient by coefficient, including for vertices with rank fixed in their numerical coefficients. Now specialize empty traces to $2^d$ **before** using the lower-order equations.

At order zero use Jacobi and at order one the cyclic derivation property and the annulus above. After the lower equations vanish the order-$n$ contact is closed under $Q_0+\delta$. For $n\ge2$ it has weight $dn>d$. Each external open letter can be taken differentiated. On the first disk choose an internal open spectator by parts or use divergence at its closed flag. For a cubic at zero external momentum two consecutive internal edges have equal current and cycle column, killing the maximal cofactors. A bridge gives zero. To impose the positive ideals simultaneously after conservation, the only possible positive total-momentum homology of a product of syzygies of total order $s$ at exterior degree $i>0$ has weight $s+i\le d$. This applies also with any tested open momentum set to zero, of syzygy order zero. The weight bound therefore gives the [positive-ideal argument](../../taxonomy/10d-order-three/exchange/primary/recursion.md#closedness-and-positivity) including dimension three.

Apply the preceding contraction to the negative contact. This gives the required local vertex. The construction is equivariant under the special linear group by taking the homogeneous splittings equivariantly at finite weight. Evaluation on the finite skew matrices respects both the heat contacts and the differential. This proves existence at every order in formal traces and after evaluation. It does not assert that a contraction descends through arbitrary finite-rank trace identities.

## Preserving the fivefold gauge coefficients

Use the five [seven-open preimages](../README.md#the-eight-gauge-input-two-loop-ward-equation) with the signs of [the primary sewing](../README.md#signed-primary-bv-sewing). Their negatives enter for $c$ because $Q_0c=-c^2$ is the ordinary gauge differential. The seven-input polynomials change sign under $c=-A$. Individual minors can omit external slots. Set the momentum of any such slot to zero. The other six momenta sum to zero, so each five-minor reduces to the first five remaining momenta up to the omitted-label sign. In the single trace the sums over rotations and skew reflections give $4,-2,2$ in the order of the table. Thus the coefficient of the square of this determinant is
$$
       4\,\frac{23}{46080}-2\,\frac1{23040}
                      +2\,\frac{-11}{11520}=0 .
$$
Each of the two multiple-trace rows vanishes separately. [All 35 evaluations](disks.log). The integrated positive-ideal argument now applies to these gauge terms.

For the remaining trace of lengths two and six take the [closed two-form preimage](../closed_primitive.py). Its sewn value is positive in the six open variables by the gauge equation. The replacement of the closed two-form by the current in the two distinguished open slots stays injective here, including after setting any one of the other momenta to zero. Indeed the current is a direct summand over total translations of the positive trace complex by the splitting above. The six-slot coefficient therefore has the same individual zeros and can also be taken positive.

Insert these prescribed terms first. The remaining order-two contact has at least one closed field. Its primitive by the contraction has at least one as well, and the zero-closed projection shows the extra one-closed term has zero sewn image. This keeps exactly the gauge polynomial and the required image. The relative [descendant construction](descendants.md) preserves the whole primary solution.

Run `./replay.sh` with Python 3.10 or later. [Trace differential](traces.py), [disk and soft tests](disks.py).
