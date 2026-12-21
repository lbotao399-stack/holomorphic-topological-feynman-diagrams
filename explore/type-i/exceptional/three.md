# Third order for the exceptional pair

Use the [positive invariant complex](columns.md) with the two primary closed fields, integration, exchange symmetry and leading differential $Q_0+\delta$. At determinant weight three the length cohomology satisfies
$$
                 H^9=H^{10}=0,\qquad \dim H^{15}=1.
$$
Thus a closed local obstruction of length ten admits a primitive, unique modulo boundaries at length nine. The exceptional class at length fifteen is invisible on Cartan inputs. The [contact argument](third.md) proves closedness for the actual graph sum.

## Three odd derivative directions

Transpose the diagram as in [the two-column calculation](columns.md#one-gauge-algebra-at-a-point). The determinant cube becomes $(5,5,5)$. Only its 56 subdiagrams can contribute. On the odd derivative space $E$ of dimension three the positive jets of a single gauge field have labels
$$
 V=E\oplus\Lambda^2 E\oplus\Lambda^3 E.
$$
Write $X_i,U_{ij},T$ for these letters, with $1\le i,j\le3$, $U_{ij}=-U_{ji}$ and $T$ in orientation $123$. Their excesses, defined as weight minus length, are $0,1,2$. Parity here is excess modulo two. On invariant coefficients the undifferentiated terms cancel. In the sign of the bracket differential the remaining rules are
$$
 dX_i=0,\qquad dU_{ij}=[X_i,X_j],\qquad
 dT=[X_1,U_{23}]+[X_2,U_{31}]+[X_3,U_{12}].
$$
They follow by differentiating $Q_0 A=A^2$, or by splitting a skew label into two ordered nonempty pieces. An overall change of differential sign has no effect.

Use the free graded Lie algebra $L$ on $V$ with this differential. Write
$$
 C_q=\operatorname{Sym}^q L/[L,\operatorname{Sym}^q L]
$$
for coinvariants under the adjoint action, with graded symmetric powers. An invariant symmetric colour tensor of degree $q$ evaluates any class here by applying it to $q$ Lie words. This commutes with $d$. Use the kinetic metric for $q=2$ and the polarized eighth adjoint trace for $q=8$. Through weight fifteen this gives the chain map
$$
 \operatorname{Sym}(C_2)\otimes(\mathbb C\oplus C_8)
             \longrightarrow
   \operatorname{Sym}(\mathfrak e_8^*\otimes V)^{E_8}.
 \tag{1}
$$
Two octics already have weight at least sixteen.

## Cohomology of the source

Let $A$ in this paragraph denote the tensor algebra of $V$. By the Poincaré–Birkhoff–Witt decomposition it is the graded symmetrization of $L$. Its commutator subspace is $[L,A]$, since rotating one letter at a time generates all cyclic identifications. Symmetrization respects the adjoint action and the differential. The positive cyclic words $A/(\mathbb C+[A,A])$ therefore split as the direct sum of $C_q$ for $q\ge1$.

The map $A\to\operatorname{Sym}E$ killing $U,T$ is a quasi-isomorphism. To check it, expand a skew block into its decreasing sequence of labels and filter by lexicographic order at fixed weight. In the associated graded differential a decreasing block splits at each internal position with alternating signs. For example the block $321$ gives $3|21-32|1$. For a fixed sequence the internal positions can be any subset of its descents, since strictly decreasing runs have at most three letters. Removing a chosen position gives the augmented simplex differential. This is acyclic whenever there is a descent. The surviving weakly increasing words map to a monomial basis.

For clarity, the positive cyclic words compute reduced cyclic homology here. For a tensor algebra with zero differential the two-term bimodule resolution by cutting a word at one letter gives positive Hochschild homology only in degrees zero and one. These terms are cyclic words and the kernel of
$$
      V\otimes A\longrightarrow A,\qquad v\otimes y\longmapsto[v,y].
$$
On words of fixed positive length this map is identity minus signed cyclic rotation. The Connes operator from degree zero to degree one sums the signed cuts, hence identifies coinvariants with invariants in characteristic zero. The cyclic exact sequence leaves just the degree-zero cyclic words. With $d$ restored, filter by the number of letters, which $d$ increases. The projection from the reduced cyclic complex onto cyclic words is a quasi-isomorphism on the associated graded and hence at each finite weight. Replacing $A$ by $\operatorname{Sym}E$ preserves reduced cyclic homology by filtering the cyclic complex by bar and cyclic degrees and taking internal homology first.

For the polynomial algebra the bimodule Koszul resolution on the coordinate differences gives Hochschild homology $\Omega^j$, the polynomial $j$-forms. The antisymmetrization into the bar resolution identifies the Connes operator with exterior differentiation. The polynomial de Rham complex at positive weight $w$ is exact by contraction with the Euler vector field divided by $w$. The cyclic exact sequence then gives
$$
 \big(\Omega^j/d_{\rm dR}\Omega^{j-1}\big)_w
       =S_{(w-j,1^j)}E,\qquad 0\le j\le2,\quad w>j,
$$
with zero in the other cases. Here $S$ denotes the Schur functor. The displayed hook follows by removing the exact summand of $\operatorname{Sym}^{w-j}E\otimes\Lambda^j E$.

To locate these hooks in the direct sum, let the odd derivation $\partial_i$ wedge the label $i$ on the left of each skew block. On generators $d\partial_i+\partial_i d=[X_i,-]$, so it vanishes on cyclic words. In $C_q$ take
$$
              X_1^q,\qquad \partial_2 X_1^q,\qquad
              \partial_3\partial_2 X_1^q .
$$
After abelianization all boundaries vanish. These cycles retain, respectively, $X_1^q$, $qX_1^{q-1}U_{21}$ and the term $-qX_1^{q-1}T$. They exhaust the single irreducible in each weight and excess. Hence $C_2$ gives exactly the closed quadratic current and its jets. Every hook of $C_8$ has first row eight, outside the rectangle. Graded symmetric products preserve this comparison by exactness of the finite permutation projections.

## Character comparison

For the graded character of $V$ use three torus variables, with markers for excess $k$ and number $t$ of triple letters. In an Adams operation $\psi_m$ each monomial is raised to the $m$th power with the factor $(-1)^{(m-1)k}$. For fixed colour length $n$ the target of (1) has character
$$
 \sum_{\substack{\rho\vdash n\\\mathrm{cycle\ partitions}}}
 \frac{\operatorname{Tr}(\rho\mid(\mathfrak e_8^{*\otimes n})^{E_8})}
      {\prod_m m^{a_m}a_m!}
 \prod_{\substack{m\in\rho\\\mathrm{cycles}}}\psi_m V ,
$$
where $a_m$ counts length-$m$ cycles. The [root calculation](characters.py) supplies the numerator. For the source, inversion of the graded symmetric algebra character of $A$ gives
$$
  L=-\sum_{\substack{m\ge1\\\mathrm{Adams\ indices}}}
       \frac{\mu(m)}m\log(1-\psi_m V),
$$
where $\mu(m)$ is the arithmetic Möbius function.

The signed cut map above gives an exact sequence of graded vector spaces
$$
 0\longrightarrow C_{q+1}\longrightarrow V\otimes\operatorname{Sym}^q L
 \longrightarrow \operatorname{Sym}^q L\longrightarrow C_q\longrightarrow0 .
$$
Indeed cutting a symmetrized product of $q+1$ Lie words in one word leaves a symmetrized product of the other $q$. Each intervening bracket on the path to the cut acts by the adjoint action on that product, by cyclic invariance. This preserves the symmetric power. Since all signed cuts together identify the cyclic quotient with the kernel, the identification holds on each summand. Thus the character of $C_q$ is $(1-V)$ times the character of the sum of symmetric powers of $L$ of orders at least $q$.

Apply the Weyl denominator in three variables, and compare the highest-weight multiplicities separately at each $k,t$. [All 56 comparisons](three.log) give equality except for one extra target dimension at $(5,5,5)$, $k=t=0$. At the full shape the dimensions in order $k=0,\ldots,10$ are

| Space | Dimensions |
|---|---|
| Target | $188,838,2205,3998,4610,3233,1370,377,75,8,0$ |
| Metric products | $174,804,2164,3961,4584,3224,1370,377,75,8,0$ |
| One octic times metric products | $13,34,41,37,26,9,0,0,0,0,0$ |

## Injectivity

Restrict colours to $\mathfrak{so}_{16}\subset\mathfrak e_8$. Each metric factor is the trace of a product of two Lie words. In the tensor algebra the graded reversal sending each generator to its negative takes each Lie word to its negative. Hence $C_2$ lies in the reversal-even part of the cyclic quotient. Products of these cyclic words remain independent as products of vector traces through fifteen letters. Polarize first, with distinct labels and the exterior signs on odd slots. For any given partition into unoriented cycles, assign consecutive rotations $E_{ij}-E_{ji}$ around each cycle on disjoint coordinate sets. A trace can be nonzero only on a closed walk using a whole cycle, in one of its two directions. Reversal has exactly the trace sign. A two-cycle gives a nonzero trace as well. At most fifteen coordinates are used. These tests separate the polarized products, and polarization is faithful.

Next take the part odd under an orthogonal reflection. This kills every metric product. On a Cartan with eigenvalues $\pm h_i$ in the vector representation, the 120-dimensional rotation summand of the adjoint gives zero in this projection. The spin summand has the 128 half-sums with an even number of minus signs. Flipping one $h_i$ and taking half the difference in the eighth trace leaves
$$
              \frac{128\cdot 8!}{2^8}\,h_1h_2\cdots h_8 .
$$
Thus the projected octic is a nonzero multiple of the Pfaffian. On the included $\mathfrak{gl}_8$ acting by $\operatorname{diag}(D,-D^t)$ in an isotropic splitting it gives the determinant, and the metric gives twice the matrix trace pairing. Overall nonzero factors per column may be omitted in rank tests.

Here is the construction of the [282 columns](octic.json). A key $ij\ell kt$ gives the shape $(i,j,\ell)$, excess and triple count. Each entry consists of the labels of the odd test matrices followed by rows $(v,\text{block sizes},\text{permutation})$. With $u=k-2t$ the number of odd letters, form the following ordered slots.

1. Use $t$ letters $T$, followed by $i-j$ copies of $X_1$.
2. Use $u$ odd letters. The first $v$ are $U_{12}$. Pair the other $u-v$ with the next $u-v$ slots, using the determinant tensor $U_{23}\otimes X_1+U_{31}\otimes X_2+U_{12}\otimes X_3$ in each pair.
3. Use $j-\ell-v$ skew pairs of $X_1,X_2$, then $\ell-k+t+v$ alternating triples of $X_1,X_2,X_3$.

This is a highest vector of the specified weight, since each group is a highest vector or a determinant. Permute the slots by the zero-based list and cut into blocks. The first eight blocks are right-nested commutators, with a single letter left unchanged. Feed them into the polarized determinant. Each further block pairs its first letter with the bracket on the remainder by matrix trace. Alternate the odd matrix assignments, with test labels $1,2,3$ referring to $U_{23},U_{31},U_{12}$ respectively. The calculation is multilinear in these assignments, so ordinary matrix brackets apply.

[The determinant routine](octic.cpp) sums the $2^7$ signs of the first seven arguments with the product sign and keeps the last sign positive. Degree eight then selects $2^7$ times the multilinear coefficient. [The replay](three.py) also checks five entries by the full subset formula before collecting brackets. The 36 square evaluation matrices, one per nonempty key, all have nonzero determinant modulo 1009. For $(5,5,5)$ at length ten the three sizes are $4,4,1$ and the determinants are $7,330,918$. These lower bounds exhaust every octic multiplicity. Together with the reflection-even separation of metric products they prove injectivity of (1).

Consequently the quotient complex of (1) has a single dimension at length fifteen in the full shape. The free current comparison has this same relative cohomology. All its representatives at that length have zero Cartan restriction since $-1$ belongs to the Weyl group of $E_8$ and the length is odd.

An [independent count](review/AUDIT.md) by adjoint powers verifies all 544 multiplicities, expands the octic columns into associative words and uses a different prime. The surplus yields a nonzero nilpotent in the invariant coordinate ring of commuting triples, by the degree-fourteen image calculation there.

## From the point to the integrated equation

Use the mapping cone of the free-current inclusion, first for the two factors and then with $B_\eta,B_\mu$ and the exterior resolution of total momentum. The map commutes with translations and the two disk variations. Give each exterior letter weight one and degree $-1$. Filter by the number of primary fields plus the exterior degree. The leading calculation is the point comparison for $Q_0$. The only discrepancy consumes the full shape, hence requires the vacuum in the other gauge factor, no primary and no exterior letter. The two copies are exchanged, leaving one invariant line. Neither a disk variation nor a total derivative can connect this line to another nonzero term. The cone therefore contributes exactly one class in total degree fifteen. Computing the resolution first gives the ordinary integrated quotient, by the [positive-homology weight bound](columns.md#passing-to-the-integrated-equation) of five.

In the current complex contract $P=D_1+D_2$ with $B_\eta$ as in that calculation. The remaining even two-form $R=D_1-D_2$ and odd four-form $M=B_\mu-(\tau/\lambda)B_\eta\wedge P$ have lengths two and three. Their variations are
$$
            \delta R=0,\qquad \delta M=3\tau R\wedge R .
$$
Exchange requires an even number of $R$'s. For a closed $r$-form the transposed jets have shapes $(r),(r,1),(r,1,1)$. The parity of each is the number of boxes minus its length modulo two. Exterior degree $h$ in the translation resolution contributes $\operatorname{Sym}^h E$ after transposition. Alternating the [multiplicities](three.log) in $h$ leaves only

| Fields | Length | Multiplicities at $h=0,\ldots,5$ | Integrated |
|---|---:|---|---:|
| $M^3$ | 9 | $2,1,1,1,0,0$ | 1 |
| $R^2M^2$ | 10 | $6,7,5,2,0,0$ | 2 |
| $R^4M$ | 11 | $7,10,4,0,0,0$ | 1 |

For these symbols write $X,Y,Z$ for the divergence-free vectors dual to the four-forms, with momenta $q_X,q_Y,q_Z$. Momentum conservation and $q_X(X)=q_Y(Y)=q_Z(Z)=0$ make
$$
                 q_Y(X)q_Z(Y)q_X(Z)
$$
alternating. It evaluates to $-1$ for $q_X=e^1,q_Y=e^2$, $X=e_2,Y=e_1,Z=e_1-e_2$ in dual coordinate bases. Write $R_i=p_i\wedge v_i$ on momentum $p_i$. With $X,Y$ the two remaining vectors, the two length-ten symbols are the common factor
$$
              \operatorname{vol}(R_1\wedge R_2\wedge q_X)
$$
times the respective pairings
$$
           p_1(X)p_1(Y)+p_2(X)p_2(Y),\qquad
           p_1(X)p_2(Y)+p_2(X)p_1(Y).
$$
Here $\operatorname{vol}$ extracts the coefficient of the holomorphic volume form. Set $p_1=e^1,p_2=e^2,v_1=e^4,v_2=e^3,q_X=e^5$, $X=e_1$. The choices $Y=e_1-e_5,e_2-e_5$ give the two coordinate rows. Varying one cubic slot replaces its vector by the dual of $R_1\wedge R_2$ and its momentum by $p_1+p_2$. The two other factors then give the product $(p_1+p_2)(X)(p_1+p_2)(Y)$ up to sign, so the image has equal nonzero coefficients.

For the next variation set $p_i=e^i$ for $1\le i\le4$, take
$$
    (v_1,v_2,v_3,v_4)=(e^2,e^3,e^5,e^5),\qquad Y=e_1-e_2 .
$$
The remaining momentum is fixed by conservation. Replace $X$ by the dual of $R_i\wedge R_j$ at momentum $p_i+p_j$ and use the complementary pair for the two explicit two-forms. In lexicographic order the six rows are
$$
              (0,0),(0,1),(0,0),(0,0),(-1,0),(0,0).
$$
The other vector slot gives the same variation by antisymmetry. Omitting common nonzero polarization and disk factors, the two maps therefore give the exact sequence
$$
      0\longrightarrow\mathbb C
       \xrightarrow{(1,1)^t}\mathbb C^2
       \xrightarrow{(-1,1)}\mathbb C\longrightarrow0 .
$$
The integrated current complex is acyclic. The cone calculation gives the stated cohomology.

Run `python3 -IB three.py | cmp - three.log` with NumPy, SymPy and a C++17 compiler.
