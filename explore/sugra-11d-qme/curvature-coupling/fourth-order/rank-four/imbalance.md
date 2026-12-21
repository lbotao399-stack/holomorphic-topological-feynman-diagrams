# Allowing first-plane components at high momenta

The [same six corrections](planar.md) solve a larger projected equation. Use $n=2g$ planar slots with momenta $x_i$, planar Hamiltonians and ordinary forms as before. On the four high slots take
$$
 p_j=l_j+k_j+h_j e,
$$
with $l_j$ in the first plane and $k_j$ in the second. Impose just total conservation. Choose each high wave independently from these possibilities.
* an ordinary form at arbitrary $l_j$,
* a first-plane vector $v_j$ with $l_j(v_j)=0$,
* a second-plane vector annihilated by $k_j$, with $l_j=0$.

Keep seven vectors in total. By multilinearity at $l_j=0$ this includes every high tangent polarization. At fourth order, vanishing on the separately balanced family forces vanishing on this larger one.

## Proof

Fix the high first-plane vectors. Treat the allowed $l_j$ as independent polynomial variables in their indicated linear spaces. Replace the two balance equations of the [insertion calculation](planar.md#the-planar-insertion) by the two components of
$$
 \sum_{\substack{i\\\text{planar slots}}}x_i+
 \sum_{\substack{j\\\text{high slots}}}l_j=0 .
$$
The same insertion homology vanishes at $r\ge3$, where $r$ counts the planar Hamiltonians. Indeed tensor the unbalanced complex by the polynomial ring of the extra variables. The insertion acts only on the planar slots and commutes with the two shifted total momenta. For the balance resolution eliminate any nonzero planar slot off the locus where all the $x_i$ vanish. Along that locus one still has a regular sequence of length $n$ before balancing, one component from each $x_i$. At each of the two steps this excludes a multiplication kernel supported on that locus, and after both steps gives injection into unrestricted balanced polynomials. Taking insertion first in the double complex still leaves only exterior degrees zero through two.

Induct on the number of high ordinary positions. At zero such positions $r=3$. For the induction step use $f=e^2\wedge e^3$ on the input with one fewer planar Hamiltonian, just as for the unshifted insertion. This time a high ordinary wave gives
$$
 (f\wedge p_j\wedge e)^\sharp=u_{l_j}.
$$
The new wave is admissible since $l_j(u_{l_j})=0$. Its term vanishes by induction. The high first-plane vectors are killed by $f$. Each second-plane vector is a multiple of $u_{k_j}$ for generic $k_j$, and its replacement is an ordinary form modulo the momentum because $l_j=0$ there. The resulting five-vector term vanishes as before. These arguments also give the base case, where there are no high ordinary replacements. Thus $IZ=0$ at each step.

With $s$ high first-plane vectors, the $e\wedge a$ test of [the planar argument](planar.md#the-planar-insertion) still gives $r+s\le5$ on any nonzero term. A new second-plane vector can be placed at an ordinary slot even when its $l_j$ is nonzero, since it annihilates that component. Only its replacement contributes. The total first-plane degree, now including all the $l_j$, is $2n+r+(r+s-4)$. The planar minimum remains $2n+r$. Hence the only possible response is again $(r,s)=(3,2)$, obtained by insertion from four alternating cubics and the remaining quadratics. That source is at its planar minimum, so has no $l_j$ dependence.

Setting all $l_j$ to zero now puts the incoming four-cubic term in the insertion kernel at $r=4$ on unshifted balance, since its image vanishes by hypothesis. By the same homology vanishing, this kernel is the image from $r=5$, whose minimum degree is strictly larger. The four-cubic term therefore vanishes after unshifted balance. At minimum degree neither balance equation can have a multiplier of the required degree, so the term vanishes already before balance. Thus its insertion also vanishes on the shifted lists.
