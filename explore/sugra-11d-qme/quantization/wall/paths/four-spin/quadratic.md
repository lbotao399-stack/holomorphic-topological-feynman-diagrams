# One quadratic vector with arbitrary current jets

Use four alternating positive spinors, no other vectors and determinant nine. At effective gauge degree seventeen, before a quadratic divergence-free vector, the target spatial type is
$$
                       \rho=(10,9,9,9,7).
$$
On the leading joining and singleton page neither the [higher resolution quotient](tail.md#the-three-families) nor the [excessive first-row quotient calculation](extras.md) contributes this physical type, for arbitrary closed-current jets. The simultaneous reflection and spinor permutation projection matter in the one-two-form case below. We keep the three relative momenta.

## Initial reductions

At zero current degree use [the ordered vector calculation](vector.md). The higher family $C$ is empty and $B$ requires $q_c\le1$. Thus for positive current degree $q_c=2s+4r$ only $A$ remains. Its true excess is $1+b-q_c$, so $q_c\le9$. As in [the scalar calculation](currents.md), keep each closed form as a potential column and one horizontal strip.

For the [excessive first-row calculation](extras.md) use raw gauge count $Q\le19$. The open first row is at most $Q-q_c-11$. At $q_c=0$ it would have to reach $\rho_4=9$. Degrees at least six are already absent. For one or two currents use the same two-line argument at first row $f\ge18$ of the two labels. At fixed lowering chain the number $M$ of longer paths satisfies $M+z\le6-q_c$, where $z$ counts pure second-head singletons. Hence $p\le14$ and $f-p\ge4$, so the row comparison is valid. With one current, after contracting one momentum locally, the width before the remaining strips is at most $2+4+1=7<\rho_4$. For two currents it is at most $2+2+2=6<\rho_5$.

For $A$ the [one-row correction](currents.md#the-one-row-correction-in-family-a) now has $18-q_c+k$ open letters in degree sixteen. Thus $n+M\le5-q_c-j$ and $b\ge3+q_c+2j$. The same local contraction leaves at most two momentum strips. With one current the first row is at most $2+3+1=6<9$, and with two at most $2+1+2=5<7$. We may therefore use the full middle plane and all nonnegative binary degrees.

## The pure singleton calculation

Apply the [balanced separation](vector.md#separating-the-three-singleton-columns), with $R$ the two middle labels. First fix the odd cochain degree $j$, then filter by $n+b$ where $n$ counts the three pure $R,R$ singleton columns. Write
$$
       d_i=X_i\cdot\partial_{p_i},\qquad
       D_* =d_1d_2d_3
$$
in the orthogonal axes of the [binary calculation](tail.md#three-independent-momentum-directions). Here $D_*$ is an operator, distinct from the closed two-form $D$. The pure insertion is $\sum_{\substack{1\le i\le3\\\text{axes}}} F_i(\partial_z)d_i$, summing over axes. At positive total degree in an axis its ordinary complex splits into two-term isomorphisms by the reverse homotopy. Call $h$ the number of these active axes.

At $b\ge2$ only $h\le1$ is necessary. At $b=0$ the primal quotient is by the sum of the three images of $d_i$. For three active axes it is detected by $D_*$, identifying it with the simultaneous kernel of all three $d_i$ with three more singleton entries. When $h=3$ and $b=1$ there is a similar detector with **two** additional singleton entries. Write a coefficient of binary degree two as $(v_1,v_2,v_3)$ in the basis dual to $F_1,F_2,F_3$. Use
$$
                 \Phi(v)=d_2d_3v_1+d_3d_1v_2+d_1d_2v_3 .
$$
This is killed by every $d_i$ on closed inputs and vanishes on boundaries since $F_1^2+F_2^2+F_3^2=0$. It detects the full class on three active axes. Indeed in the dual polynomial Koszul calculation first take $F_1,F_2$, with quotient of Hilbert series $(1+x)^2$. The degree-two class of $F_3$ generates its top. Adding $F_3$ leaves one degree-two syzygy modulo the Koszul relations, represented by $(F_1,F_2,F_3)$. This is exactly the displayed test on each triple of two-term isomorphisms. For example a single component $v_1=d_1w$ gives $\Phi(v)=D_*w$.

Applying the reverse contractions in all three active axes to the detectors gives a spatial embedding into exterior singletons and three momentum strips, with $n$ exterior entries at $b=0$ and $n-1$ at $b=1$. The maps commute up to the common grading sign with exterior singleton multiplication when the detector is taken before the reverse operations. They are equivariant under the signed axis permutations. The $d_i$ transform by the signed permutation of the $F_i$, whose determinant is one. In particular $D_*$ and the alternating contraction in $\Phi$ introduce no permutation character.

## Finite bounds

Use the notation of [the scalar tests](currents.md#width-bounds-for-a), with $q'=17$ and $0\le b\le21$. In those bounds replace $n$ by $n-1$ only when $b=1,h=3$. For $T=5-h-s-r>0$ require the first $T$ rows to dominate the last $T$ rows of $\rho$ componentwise. In the size test on the first $i$ rows, $1\le i\le T$, use the sum of the first $i$ of these required rows. These tests are necessary by successive horizontal interlacing. The [enumeration](quadratic.py) excludes all positive current types except one or two copies of $D$.

For two copies use the [binary bundle comparison](currents.md#two-two-forms) with the dual complex in positions $-q$. Its fibers at $q=17$ have no candidates even with one free momentum. At $q=18$ the generic fiber has none with no free momentum, since all three quadratics are nonzero there. Thus the cohomology sheaf at $-17$ is zero and the one at $-18$ is supported at finitely many points, so has zero $H^1$. This proves hypercohomology vanishing at $-17$. The only possible incoming higher differential to the sections row starts at $q=19$, $b=-a<0$. In first-head homology degree $u$ its excess is $u-j-a-1$, forcing $u\ge a+j+1\ge2$. This contradicts $u(19+t+u)\le18+2a+t$ as in the scalar proof. Therefore two copies give zero.

## The five surviving profiles for one two-form

For a single $D$ there are eleven profiles, all with $j=0$ and three active axes. Six are removed by the [first marked differential](derivative.md#the-two-derivative-test). In each of these six the rectangular calculation has no omissions, $\gamma=0$ and $\alpha_4=\alpha_5$ in one-based rows. When the only active mark is the positive power of the commuting $3,\tau$ column, its highest spectator coefficient has no component in direction one by horizontal interlacing with the complement of $\alpha$. The marked map wedges direction one, detecting the partial derivatives in all remaining directions. The colour map is the alternating singlet on the two labels. In the other case there is a single doubleton with one tail and one ordinary label. Here $\alpha=(2,2,2,2,2)$. The mark is exterior of height two, so its highest spectator coefficient uses directions four and five. Wedging direction one is again injective. The colour operation maps the first ordinary label to the alternating combination with the symmetric pair, nonzero on the fundamental summand. No other mark pattern can produce these outputs.

Put $T_0=t+k_2+k_3+r_0$ where $r_0$ counts the first-to-tail chain, and $t$ is the tail count. The number of spatial entries outside the pure columns, momenta and current is $17-n+T_0$. The [remaining tests](quadratic.log) are
$$
\begin{array}{c|c|c|c|c|c}
 b&n&T_0&\alpha&y&M\\ \hline
 0&4&1&(2,2,2,2,2)&4&0\\
 0&2&2&(2,2,2,2,2)&5&1\\
 1&4&0&(2,2,2,2,1)&4&0\\
 1&3&1&(3,3,2,2,1)&4&0\\
 1&3&1&(2,2,2,2,2)&3&1
\end{array}
$$
The first row before the three momentum strips and the current strip must reach seven. In each row of the table the bound is exactly seven, including one potential box. We now return to the full cohomology at fixed $n+b$, before filtering the remaining labels for the rectangular calculation. The table bounds its possible types. The next differential replaces an end on a mixed singleton $1,R$ by a middle label, creating a pure singleton. This is the only omitted term of the first-head chains at this filtration. The cap and the first-to-tail chain cannot create a pure singleton.

## The two permutation tests

Use the simultaneous reflection on four negative spinors as well as the four positive ones. The [quarter-turn trace](saturation.md#alternation) is $256^4\cos(\pi/4)^{16}=256^3$, fixing the lift as graded exchange followed by chirality on the flipped axis. On four negative spinors the two signs cancel. Thus these signed rotations implement ordinary exchange on both components, and even axis flips act trivially on them.

At $(b,n)=(0,2)$ the nonpure middle labels have only spin zero. Indeed the same test with middle weights shifted from the balanced pair by $(1,-1)$ has no such profile. Every positive integer spin would occur there. The two effective pure entries must both extend the first row, hence have symmetric spatial and alternating species indices. The exterior square of the three species is spin one and has no even-flip fixed vector. The three relative momenta are unchanged by the flips.

At $(b,n)=(1,4)$ the nonpure part has $T_0=0$. There are five $11$ and eight mixed $1,R$ singletons, by counting eighteen first ends. Let $E$ be the spatial space. Up to determinants the two omissions in the mixed columns belong to $\Lambda^2(E^*\otimes R^*)$. The three effective pure entries must all extend the first row. They therefore carry the determinant of the three species. The even flips now exclude the spin-one part of the two omissions, leaving $\operatorname{Sym}^2 E^*$ up to a species determinant. The nonpure spatial type is $(3,3,3,3,1)$. The three pure entries and the potential box must all go in row one, leaving
$$
                              \lambda=(7,3,3,3,1).
$$
Allow all orders on the four strips together. Their label space $U$ is the standard three-dimensional representation of $S_4$ on relative momenta plus the trivial line of the current derivative. The multiplicity in question is the skew Schur representation of $\rho/\lambda$ on $U$. Columns four through nine each have height four. On four labels they are determinant factors. The remaining boxes are a single box in row one and two in row five. In the semistandard filling their inequalities against the full columns are automatic. Hence the multiplicity is
$$
                      (\det U)^6 U\otimes\operatorname{Sym}^2 U .
$$
The even determinant power is trivial. For the standard representation $V$ one has $\operatorname{Sym}^2V=\mathbf1\oplus V\oplus[2,2]$. Consequently the multiplicity contains no sign. The [character check](descent.py) gives values $40,8,0,1,0$ on the identity, transposition, double transposition, three-cycle and four-cycle respectively. The sign multiplicity is $(40-6\cdot8+8\cdot1)/24=0$. This removes the alternating coefficient.

## The next lowering on one omission

Write $K_2,K_3$ for the two even lowering chains, both exterior. Divide the mixed singleton columns by their exterior top, using $\chi^{i,\alpha}$ for the omission of spatial entry $i$ in the column $1,\alpha$, $\alpha=2,3$. The new part of the lowering on $K_{\alpha}$ is exterior multiplication by
$$
            L_{\alpha}=\sum_{\substack{\gamma\in\{2,3\}\\\text{middle columns}}}\chi^{i,\gamma}X_{\alpha\gamma,i}
$$
with the omission paired against the spatial entry $i$ and a sum over the two choices of middle column. Here $X_{\alpha\gamma,i}$ are the pure singletons in the ordinary label basis. This follows by changing the first end on each mixed column. Work in independent exterior orders on the omissions and pure entries, so the $L_{\alpha}$ commute.

At $(b,n,T_0)=(0,4,1)$ the excess is $-1+k_2+k_3+r_0$. Since $t\ge r_0$, the only terms have one $K$, all paths singletons, a full $11$ column and a single mixed omission. The nonpure lowering on $11$ imposes zero contraction between $K$ and the omission label. There is no incoming nonpure boundary at the next position with a full $11$ column, two mixed omissions and no longer path. Indeed a first-end lowering from that column would require a sixth entry and a cap creates a longer path.

Apply $D_*$ to the pure class, obtaining seven exterior entries. A closed element for the next lowering must have both zero contraction and zero $L$ image. The common kernel on these entries is exactly the image of
$$
                  K_2K_3\,G\longmapsto (K_3L_2-K_2L_3)G
$$
with six pure entries and no omissions in $G$. The image satisfies the two equations by symmetry of $X_{\alpha\gamma}$ and commutativity of the $L_{\alpha}$. It is injective since its individual coefficients multiply by every pure exterior generator, and six is below the exterior top of fifteen. The [first rank test](quadratic.log) verifies that the dimension left by the two equations is no larger. It uses the weight of the pure entries minus the weight of the omissions in each spatial direction. At weight $w$ the predicted dimension is the number of ways to choose $w_i$ out of the three entries in each direction, zero if any $w_i<0$.

Each $d_iG$ vanishes by the same injectivity at seven entries, since the tested coefficient lies in the simultaneous kernel of the $d_i$. All three axes must be active. With at most two active axes, the full $11$ and mixed columns, the pure columns and the potential box have width at most six before at most three strips, less than $\rho_4=9$. Invert $D_*$ on the simultaneous kernel by the ordinary reverse contractions. The resulting primitive has the two chains, the full mixed columns, three pure entries and the required degrees. Its nonpure lowering is zero since the mixed columns are full. It gives precisely the incoming next lowering on the pure quotient. This removes the first row of the table.

## The next lowering on two omissions

At $(b,n,T_0)=(1,3,1)$ use $J_{\alpha}$ for the open doubleton with ends $1,\alpha$ and $B_i$ for the singleton with ends $i,\tau$. Counting the first and middle ends gives three possibilities outside the pure factor. With one $K$ the $11$ column is full, there are two mixed omissions and one $J$. At $t=1$ with no chains there is either a single $11$ omission and $B_1$, or a single mixed omission and $B_{\alpha}$. In this description every column without an indicated omission is full.

The two $B$ terms can be removed by nonpure boundaries. Use one $K_{\alpha}$, one mixed omission and $B_1$. Lowering on $B_1$ gives the mixed-omission $B_{\alpha}$ term by the identity, and lowering on $11$ gives twice the label contraction in the $11$-omission $B_1$ term, up to the ordering sign. The remaining cap only changes the term with $K$ and $J$. Also use one first-to-tail chain with both exterior tops. This gives twice the $11$-omission $B_1$ term and the sum of the two diagonal mixed-omission $B_{\alpha}$ terms. Eliminating the latter leaves coefficient $2\pm4$, which is nonzero. These assertions hold for each pair of spatial entries of the omission and commuting column.

On the remaining $K\chi^2J$ the nonpure equations are vanishing of the contractions of the $K$ label with either omission and with $J$. The first equation comes from lowering on $11$ and the second from lowering $J$ to the $23$ doubleton. Identify a dual middle label with a vector by the alternating form. The contractions force full symmetry in all four middle labels, since each transposition with the $K$ label acts trivially. The two spatial omission entries therefore alternate. Keep only the fully symmetric four-label projection on the output $\chi^3J$ as well. No nonpure boundary occurs in this projection. Lowering into a full $11$ column or into $J$ would need a sixth $11$ entry or a vanishing $11$ doubleton. A cap contributing here must take $B_1$ with a mixed singleton, starting with two mixed omissions. Its label spin is at most one.

Apply $\Phi$ before the next lowering, obtaining five pure entries. The projected lowering is the following polynomial action on the four symmetric labels, written in variables $u,v$. Let $\Delta_0,\Delta_1,\Delta_2$ sum exterior multiplication by a spatial omission and a pure entry in the same direction, of respective species $22,23,33$. The operators commute. The action, up to an overall nonzero scalar, is
$$
          (\Delta_0v-\Delta_1u)\partial_u+
                    (\Delta_1v-\Delta_2u)\partial_v .
$$
Indeed choose one of the four symmetric labels for $K$, replace the mixed column and convert its new omission label by the alternating form. The kernel on two omissions and five pure entries is exactly
$$
                (\Delta_0 v^2-2\Delta_1uv+\Delta_2u^2)^2 G
$$
with $G$ of three pure entries and no omission. The displayed quadratic is killed by the action. Its square is injective on three and four exterior entries. For the extreme coefficients $\Delta_0^2$ and $\Delta_2^2$ the two omissions record the two pure directions inserted. In each species multidegree at least one of species $22,33$ has at most two occupied directions, so all coefficients are detected. The [second rank test](quadratic.log) leaves precisely the dimension of the displayed image.

Since $d_i$ kills $\Phi$, injectivity on four entries gives $d_iG=0$ for every axis. In a sector with $h$ active axes the reverse operations therefore present $G$ by $3-h$ pure entries and $h$ momentum strips. The two omission insertions in the square are spatial contractions. The factors before the strips are the three exterior tops, the open doubleton, the remaining pure entries and the current potential. For $h=3$ their width is at most five, less than $\rho_5=7$. For $h\le2$ it is at most eight, less than $\rho_4=9$. Thus this projected kernel contributes nothing. The detector is injective on the original three-active-axis class, which finishes the table.

Both [rank tests](quadratic.py) use independent exterior signs for omissions and pure entries. Their weight ranges exhaust the five directional weights up to permutation. The nullities are bounded from above by reduction at either prime, and the explicit kernel injections supply the reverse bounds over characteristic zero.

Run
~~~sh
python3 -IB quadratic.py | cmp - quadratic.log
python3 -IB quadratic.py 1013 | cmp - quadratic.log
~~~
