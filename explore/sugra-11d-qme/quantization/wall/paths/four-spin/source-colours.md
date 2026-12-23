# Three prescribed representatives in sheaf degree one

At zero relative spinor order in [the bracket source](five-source.md) the required marked tensors are
$$
          [Q,Q,F,F]_4,\qquad [Q,Q,F,F,F,F]_6,\qquad
          [Q,F,F,F]_4\otimes[Q,F,F,F]_4 .
$$
The last tensor alternates on its two three-form slots. A triple and a quintuple without relative derivatives with three two-forms have no type in [either list](source-types.md#which-types-are-needed). Indeed their first two rows before the three momentum strips have size at most $2+2+3=7$, whereas at least eight is required. We keep these products when forming the differential.

## A test before adjoining old currents

At the displayed raw gauge counts two, four and six take the minimum spatial degree, equal to that count. There is no total derivative of another positive-jet coefficient at this degree. A preimage would have fewer derivatives than positive skew arguments. In the [bundle calculation](bundle.md#the-two-surviving-rows) the section term one gauge degree higher is absent for the same reason. In these small degrees every needed representative lifts to first sheaf cohomology. In fact the two-row comparison is already an isomorphism on coefficients through seven skew letters. A term has at most seven open paths and thus no metric relation, since the first relation has $17-p\ge10$ paths at $p\le7$. Equivalently decompose the two species into their column heights and pair with the primitive first-rotation string. The extra row has at least nine paths. There is neither a missing orthogonal type nor a discarded determinant partner in this comparison.

It suffices to separate the tensors from products with one or more new closed currents. Take the Cartan of $\mathfrak{so}_{16}$ with defining eigenvalues $\pm x_i$ for $1\le i\le8$. The 112 roots with two nonzero integer coordinates give diagonal quadratic coefficient $28$ on each axis. The 128 half-sign roots give $32$. Off-diagonal entries vanish by sign symmetry. Thus the [wall pairing](../../current.md) on the Cartan is twice the coordinate inner product. Choose spinor lines of weights
$$
          w=\tfrac12(1,1,1,1,1,1,1,1),\qquad
          u=\tfrac12(1,1,1,1,-1,-1,-1,-1)
$$
and their opposites. Neither $w+u$ nor $w-u$ is a root. Each opposite pair in $Q$ gives its invariant spin metric entry times the Cartan vector $w/2$ or $u/2$, by invariance of the pairing. The factor two from polarizing the odd spinors cancels the half in $Q$.

Use skew letters with zero sum in each block of four Cartan coordinates. They commute and annihilate all four spinors. Hence gauge boundaries evaluate to zero including those on spinor derivatives. In the following tests display the coefficients of the two opposite metric entries, with the spinor order $w,-w,u,-u$. The exterior indices distinguish the skew inputs. The numerical entries are the polarized colour factors, prior to summing permutations of the exterior indices.

* For the first tensor use the colour $(1,-1,0,0)$ in the first block and zero elsewhere. The two orders of the bracket pair give $2\cdot2\cdot2/16=1/2$. The only possible closed product at this degree would require an alternating four-spinor scalar, absent by the [chiral decomposition](README.md#finite-dimension).
* For the second tensor use $(1,-1,\mathrm i,-\mathrm i)$ in the first block. Its second power sum is zero and its fourth power sum is four. Thus $D=0$ and the two bracket orders give $2\cdot2\cdot4/16=1$. A whole fourth trace would again require the absent scalar.
* For the third tensor let $\zeta$ be a primitive cube root of unity and take $(1,\zeta,\zeta^2,0)$ separately on the two blocks. The second and fourth power sums are zero on each, and every mixed power product vanishes by disjoint support. The two triples may use exterior directions $(1,2,3)$ and $(1,2,4)$, with three independent odd first jets in each block. The two spatial components have the following colour matrix on the two opposite pairs.
$$
          \begin{pmatrix}
              3/2&3/2\\
              3/2&-3/2
          \end{pmatrix},
          \qquad \det=-9/2 .
$$
The determinant occurs because three odd first jets on each word give a minus sign on exchanging the two contributions. There is no intact $D$ or fourth trace in this test.

Each marked spatial representation is irreducible. They are respectively $\Lambda^2 E,\Lambda^4 E,\Lambda^2(\Lambda^3 E)$, with $E$ the five-dimensional first-derivative space. The last space has type $(2,2,1,1)$ by dualizing the exterior triple and using the alternating part of two exterior pairs. Thus nonzero detection is injective on the corresponding copy. The three have distinct open counts. The test proves independence in the respective quotients by new closures.

## Keeping all currents

At open gauge count $q$ choose a linear-equivariant section of the [first-jet presentation](lattice.md#from-the-open-calculation-to-principal-parts) of the degree-one cohomology with new closures suppressed. For the three marked copies choose lifts of the prescribed tensors by the preceding calculation. The lifts can include terms with more closed currents. Extend to a basis on each multiplicity space. Use physical projection, or average the linear sections. Use representatives on a Čech overlap with zero spinor momentum. The evaluation of any such representative is an actual gauge cocycle on first jets. Its nonlinear transport vanishes at the point. Therefore multiplying it by arbitrary old closed-current jets strictly intertwines the transport action on the latter. In particular a positive Taylor derivative can become a constant current under this action.

This chosen map to $H^1(\mathcal H^{14})$ is triangular in total current count. On the two lists it has no additional relations. Indeed after fixing the positive current orders the residual raw count $q'$ is at most eight by [the last-three-row bound](source-types.md#sections-and-currents). For $q'=0,2,4,6,8$ the [full and diagonal relation ranks](lattice.log) coincide at $0,6,42,216,1206$ respectively, with equality separately at every tested spatial type. The diagonal calculation is the tensor of the old constant currents with the open quotient. The full calculation includes the new closures. Equality gives precisely the same associated quotients. Together with the free positive jets this proves invertibility on the indicated multiplicities, without lifting relations or assuming a natural splitting of the sheaf.

Run
~~~sh
python3 -IB source-colours.py | cmp - source-colours.log
python3 -IB lattice.py | cmp - lattice.log
~~~
