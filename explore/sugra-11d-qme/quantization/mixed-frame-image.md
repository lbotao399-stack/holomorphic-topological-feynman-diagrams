# Which frame degrees can come from the global class?

Let $E=E(5|10)$ and $f=F_0$. In the cohomology with support at $f=0$ take the restriction from all first jets to the [open of map rank at least four](mixed-gluing.md). At principal weight $55$ in ordinary degree $23$ **every component of this restriction with frame degree greater than nine vanishes**. This holds for every global class, hence also for the same lower interactions in all the tests of the seventh-order residual.

## An intrinsic projection

Use the group $G=SL_5$, the stabilizer factor $K=SO_3\times\mu_5$ and the fixed complex $B$ of [the frame calculation](mixed-support.md#a-moving-frame-for-absolute-cochains), keeping the transverse coordinate $a$ regular. The argument works unchanged with $a$ inverted. Write $\mathfrak g,\mathfrak k$ for the two Lie algebras. Forget the simultaneous $K$ horizontality and invariance in the frame model. In the unrestricted complex the two differentials are independent, one on the group and one on $B$, because the linear slot already contains the moving connection. The image on cohomology is invariant under the diagonal $K$ action. Right translation by $K$ acts trivially on the group cohomology, as $G$ is connected. Thus we obtain
$$
 H^\bullet(\mathrm{frame})
 \longrightarrow H^\bullet_{\rm dR}(G)\otimes H^\bullet(B)^K
 \longrightarrow
 \big(H^\bullet_{\rm dR}(G)/(\eta_3)\big)\otimes H^\bullet(B)^K ,
 \tag{1}
$$
where $\eta_3$ generates the degree-three group cohomology. The second map is the quotient by its ideal. Only this quotient on **cohomology** is used.

The composite is an isomorphism. Filter both cochain complexes by minimum frame degree. Undoing the horizontal substitution can only add frame factors to a coefficient in $B$. The leading map after the two internal differentials is induced by the inclusion of horizontal scalar forms into the ordinary group forms, tensored with the identity of $H^\bullet(B)^K$. The [curvature transgression](mixed-support.md#the-frame-cohomology) lifts every term of the basic second page, and the unrestricted second page is already a tensor product. Hence on the associated graded of cohomology the composite in (1) is
$$
 H^\bullet(\mathfrak g,\mathfrak k)\otimes H^\bullet(B)^K
  \longrightarrow
 (H^\bullet_{\rm dR}(G)/(\eta_3))\otimes H^\bullet(B)^K .
$$
The group generator $\eta_3$ restricts nontrivially to the rotation group by the defining trace form. Leray–Hirsch for $SO_3\to SU_5\to SU_5/SO_3$ identifies the scalar map with an isomorphism. Indeed the full group cohomology is free over that of the base on $1,\eta_3$. The finite component acts trivially on the base cohomology. The quotient on the right is graded in frame degree, so the assertion for (1) follows by finite filtration. Both arrows commute with restriction to the punctured frame. In particular components of the regular kernel may be tested using the actual degrees on the right of (1), without choosing splittings of any filtered extensions.

## The order of restriction

For principal weight $5T$ and ordinary degree $d$ first use the [ambient frame map](origin/toric.md#two-consequences-of-the-moving-frame) on the global supported complex. Its component in group degree $h$ lands in
$$
 H^h_{\rm dR}(G)\otimes H^{d-h}_{f=0}(E)_{5T}.
 \tag{2}
$$
Restricting the second factor to the fixed representative gives precisely the first arrow of (1) applied to the moving restriction. Indeed the frame change, including the connection added to the linear vector, acts before completion in the first jet. It preserves the ten equations of support by an invertible linear change. In an augmented localization complex the substitution therefore agrees with pulling the equations back before taking support. For the further support on the common-factor component one uses the inverse of the support comparison off the nonintegrable locus, which is natural under this frame change. Alternatively one can retain the open throughout and use the [equivariant section in the formal frame](mixed-gluing.md#gluing-and-the-relative-image). The quotient in (1) preserves group degree. Consequently vanishing of the second factor in (2) removes that entire component of the global image, for every scalar exterior count. No vanishing statement for a class defined only on the open follows from (2).

At $T=11$ and $d=23$ the ordinary cohomology through degree eleven vanishes by the [six-input calculation](origin/toric.md#lower-global-groups-at-weight-fifty-five). The [absolute puncture](origin/frame.md) uses relative planar weight $22$, with [only degree nine](../further-twist/coherence/translations/area.md#relative-chains). Its possible degrees are
$$
 9-11+\{0,7,9,16\}=\{-2,5,7,14\}.
$$
In the exact sequence
$$
 H^{22-h}_{f\ne0}(E)_{55}\longrightarrow H^{23-h}_{f=0}(E)_{55}
                   \longrightarrow H^{23-h}(E)_{55}
$$
both outer terms are therefore zero in every indicated column.
$$
 \begin{array}{c|rrrr}
 h&12&14&16&21\\\hline
 23-h&11&9&7&2\\
 22-h&10&8&6&1
 \end{array}
$$

## Remaining tests

The [exterior congruence](mixed-low.md) permits only $h=14$ at exterior counts divisible by four. For counts congruent to two the remaining degree is zero and [the full scalar test](mixed-exterior.md) vanishes. For odd counts one and eleven use [the low-count result](mixed-low.md) and [the pole test](mixed-exterior.md). The thirteen smallest distinct exterior excesses sum to $49$, the fifteen smallest to $67$. At thirteen only $h=9$ remains. The normalized leading pole of [the pole test](mixed-exterior.md#a-pole-test-at-arbitrary-exterior-count) would have eleven exterior factors other than $x$, excess $53$ and scaling $58+2p$ at pole $p$. At $p=1$ the eleven largest values of $2S-5e$ on these exterior generators sum to $-169$. The commuting letters contribute at most zero, while $2(60)-5(53)=-145$. For $p>1$ use $2S-4e$ instead, since $B$ is then removed. The corresponding upper bound is $-124$ and the required value is at least $2(62)-4(53)=-88$. This excludes all poles. No generator with either index at least $32$ enters these extrema, by the individual weights. The remaining list for the global image at seventh order is thus contained in
$$
 \begin{array}{c|c}
 h&\text{scalar exterior count}\\\hline
 5&5,9\\
 7&3,7\\
 9&5,9
 \end{array}
$$
The [arithmetic replay](mixed-frame-image.py) checks the support degrees, scalar excess bounds and list.

## All higher scalar exterior counts at order seven

At count nine, the two outstanding frame degrees $h=5,9$ have no punctured class. In the [leading-pole comparison](mixed-exterior.md#a-pole-test-at-arbitrary-exterior-count) one needs seven exterior letters other than $x$. The seven largest values of $S-2e$ have sum $-26$. At $p>1$ the commuting letters have $S-2e\le0$, so
$$
 58+2p\le 2(44+h)-26,\qquad p\le h+2 .
$$
The coefficient at $p=1$ includes all powers of $B$. At each allowed pole the part of the differential preserving commuting degree suffices. Summing the ranks over $p$ in the [replay](mixed-nine.log) gives

| $h$ | Poles | Middle dimension | Incoming rank | Outgoing rank |
|---:|---:|---:|---:|---:|
| 5 | 1 through 7 | 43,907 | 42,883 | 1,024 |
| 9 | 1 through 11 | 442,742 | 420,108 | 22,634 |

For example at $(h,p)=(9,1)$ the three spaces have dimensions $1846799,361774,22033$. The two ranks are $339969,21805$. Their sum is $361774$. Each pole is exact separately over the rationals by the modular lower bounds and zero composition. The descending pole argument now removes count nine. The entire tail from nine on has zero global image. The remaining tests are
$$
  (h,n)=(5,5),\ (7,3),\ (7,7),\ (9,5).
$$

Run `bash mixed-nine.sh | cmp - mixed-nine.log` with the same moment generator and rank routine as in the preceding pole comparison.
