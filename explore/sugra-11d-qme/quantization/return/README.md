# Returning through curvature orders five and six

Use the [calibrated action](../fourth.md), with $u=\hbar^2$ and
$\lambda^3=gu/(14\,155\,776\pi^{10})$. The [complete bulk result at determinant order eight](../wall/paths/) gives the following **simultaneous** local equations on full fields.

* The equations through curvature order four hold in full.
* In order five they hold at form counts $w=1,3,5,7$.
* In order six they hold at $w=1,3,5$, including the four-loop contact.

This uses a choice of the eleven-field coefficient $C$. It need not equal a prescribed primitive from the simultaneous Ward construction. The corrections use differentiated vectors and closed two-forms, including their constant modes. We do not require that all the separate constant-form actions annihilate the primitive.

There is just **one more fixed-count equation sufficient for order five**. It has five vector and nine form arguments in the defect. After order five three more fixed-count equations suffice for order six. This count uses the [extension theorem](../wall/extension.md). It does not assume that the eighth wall equation holds.

## Coefficients

Write the input through these orders as
$$
 I+\lambda J+\lambda^2K-uB-\lambda u C
       -\lambda^2 u C^{(5)}-u^2 C^{(6)} .
$$
Here $C^{(5)},C^{(6)}$ denote the fifth and sixth primitives, initially only at the stated form counts. With $Q_g=\{I,-\}$ their equations have right sides
$$
\begin{aligned}
 R_4 &= \mathcal O'_2(I)J-\{J,B\}
          +\frac{g}{28\,311\,552\pi^{10}}\{K,K\},\\
 R_5 &= \mathcal O'_2(I)K+\tfrac12\mathcal O''_2(I)(J,J)
          -\{J,C\}-\{K,B\},\\
 R_6 &= \mathcal O_4(I)-\mathcal O'_2(I)B+\tfrac12\{B,B\}\\
 &\quad+\frac{g}{14\,155\,776\pi^{10}}
       \left(\mathcal O''_2(I)(J,K)+\tfrac16\mathcal O'''_2(I)(J,J,J)
            -\{J,C^{(5)}\}-\{K,C\}\right).
\end{aligned}
$$
Indeed at order six the tree pairs have coefficients
$-\lambda^3u,-\lambda^3u,u^2/2$ for $(J,C^{(5)}),(K,C),(B,B)$.
The two-loop Taylor terms have coefficients $-u^2,u\lambda^3,u\lambda^3/6$
for $B,(J,K),(J,J,J)$. Four loops take only classical inputs. In particular, discarding the mixed two-loop derivative or doubling it changes the equation.

## A common choice of lower coefficients

Set $g=1$ and use the [two gradings and transformations](../wall/branch.md). The auxiliary power $m$ is twice the curvature order. With $h$ the number of vectors, an interaction has $h+w=m+3$, a defect has $h+w=m+4$, and both have determinant order $n=(m+w-1)/2$. A tree adds both indices. A contact at $l$ loops adds $3l$ and $l$ to their respective sums. All input indices are nonnegative and odd loops vanish by real reflection.

Truncate at $m\le12,n\le8$. The [comparison through power six](../wall/branch.md#the-first-six-powers) is complete since an interaction there has $n\le m+1\le7$ and the defect has the same bound by parity. The transformations apply to the entire truncated input. The identity $R'_S R(S)=0$ for the local defect $R$ gives an evolution of the defect linear in the defect under the flow $R'_S G$ of an odd generator $G$. Thus the equations persist in this quotient, including all changes induced by the lower generators at powers ten and twelve. The odd powers one, three and five are now zero. Each even equation through twelve involving odd inputs would require at least two of powers at least seven, of sum at least fourteen. We can discard every remaining odd power here.

Divide the transformed coefficients at powers eight, ten and twelve by the scalar coefficients of $-\lambda u,-\lambda^2u,-u^2$ at the corresponding powers of $t$. The resulting strict equations have the displayed right sides at unit coupling. For a primitive at curvature order $k$ and form count $w$ the equation is
$$
 d_0 C^{(k)}_w=(R_k)_w-d_2 C^{(k)}_{w-2},\qquad C^{(4)}=C,\qquad C^{(k)}_{-1}=0 .
$$
Here $d_0$ preserves form count and $d_2$ replaces a vector by $(F\wedge F)^\sharp/2$. The [fixed-count translation comparison](../wall/branch.md#translation-comparison-at-fixed-count) identifies these equations with ordinary polynomial equations, adding five vector letters. The cut through $n=8$ reaches $w=9,7,5$ at the three powers respectively. At power eight complete $w=11$ by the extension theorem in ordinary vector degree six at principal weight $25$. This is possible because $Q_1 R_4=0$ and the preceding equations hold. The new component has $n=9$ and cannot affect the retained equations. **Keep this choice** of $C$ for the higher equations. A change by an arbitrary fourth-order cocycle could change $R_5$.

## What is still needed

For each fixed $k$, assume all lower orders solved and keep the solutions at the preceding counts. By [local consistency](../scales.md), $Q_1 R_k=0$. At the first missing count the displayed right side for $d_0$ is closed, since
$$
 d_0(R_k)_w=-d_2(R_k)_{w-2},\qquad
 -d_0d_2 C^{(k)}_{w-2}
 =d_2\big((R_k)_{w-2}-d_2 C^{(k)}_{w-4}\big).
$$
Use zero at absent counts. These are the remaining rows, in order within each power.

$$
\begin{array}{c|r|r|r|r|r|l}
 k & P & w & n & h\ \text{in defect} & h+5 & \text{step}\\\hline
 5&35& 9& 9&5&10&\text{test}\\
 5&35&11&10&3& 8&\text{extension}\\
 5&35&13&11&1& 6&\text{extension}\\\hline
 6&45& 7& 9&9&14&\text{test}\\
 6&45& 9&10&7&12&\text{test}\\
 6&45&11&11&5&10&\text{test}\\
 6&45&13&12&3& 8&\text{extension}\\
 6&45&15&13&1& 6&\text{extension}
\end{array}
$$

Indeed $P=5(m-3)$. For $w=m+1$ one has $w=(m-3)+4$ with the required parity and ordinary vector degree eight. For $w=m+3$ only the degree-six bound is needed. The next quadratic substitution has no vector left. Thus a common auxiliary bulk solution through determinant order nine suffices for order five, and through eleven for order six. Within the two-index truncation, the last determinant order in either assertion only needs the five-vector test at the target power, along with the lower powers. Equivalently one can solve the displayed tests directly on the calibrated branch without further wall equations. When a fifth solution extends the one through $w=7$, its new components cannot disturb the retained sixth equations. If lower choices are changed, the tests must be made on the new right sides. Before order five is solved there is no assertion that the entire sixth residual is closed.

The two tests at $n=9$ are independent for fixed choices through $n=8$. In fact, even before solving order five, the only possible contribution from the fifth defect to the sixth Bianchi identity is its tree bracket with $J$. It starts at $n=9+1=10$. Consequently $(R_6)_7-d_2 C^{(6)}_5$ is already $d_0$-closed. The fifth solution at $w=9$ first enters the sixth residual at $w=9$, through the bracket with $J_1$.

### Allowing the earlier primitives to move

There is an exact test even if the particular fifth-order choice through seven forms fails to extend. Keep $C$ and the earlier orders fixed and use ordinary cochains at weight $35$. The test for this choice is the class
$$
 [(R_5)_9-d_2 C^{(5)}_7]\in H^{10}(d_0)_{35,9}
$$
under the translation comparison. It lies in the kernel of $d_2$ to $H^9(d_0)_{35,11}$, since applying $d_2$ gives $-d_0(R_5)_{11}$. One may first take the quotient by
$$
 d_2 H^{11}(d_0)_{35,7}.
$$
Indeed adding a closed seven-form component to the primitive leaves all equations through seven forms unchanged. If the quotient class vanishes, use that change and then solve at nine forms and apply the extension theorem. At order six the contributions of this change first occur in $\{J,C^{(5)}\}$ at $n\ge 1+8=9$, above the simultaneous cut.

To allow **all** fifth-order changes, replace the last image by the image of the connecting map
$$
 H^{18}(Q_1,\ 1\le w\le7)_{35}\ \longrightarrow\ H^{10}(d_0)_{35,9},
 \qquad [Z]\longmapsto [d_2 Z_7].
$$
Use the complex of odd counts modulo the higher counts. This is the exact sequence obtained by adjoining just count nine. Concretely $d_0Z_7=-d_2Z_5$ implies $d_0d_2Z_7=0$, and a change $Z\mapsto Z+Q_1Y$ changes the image by $-d_0d_2Y_7$. Any other simultaneous solution through seven differs by such a truncated cocycle. Thus **vanishing modulo this full image is necessary and sufficient** for fifth-order existence with the specified lower orders, irrespective of any higher wall equation. Changes below count seven may require recomputing the partial sixth-order primitive.

### Testing on the regular part of the rank-two locus

For any fixed choice it suffices to test the nine-form class on the open where the constant form $f$ has rank two or four, deleting from rank two the following loci, with $D,B$ as in the [support calculation](../../curvature-coupling/fourth-order/affine/GLOBAL.md).

1. The rank of $(dD)_0$ is at most two.
2. At rank three, $\det B$ and its derivative along the singular surface both vanish.

In fact deleting the [constant-form origin](../../curvature-coupling/fourth-order/affine/origin.md) loses no class in degree ten, since its support starts in degree fifteen. Each further deletion is injective in degree ten by the support bounds $h_{\rm ordinary}\ge11$ there. On the resulting open the [rank-four calculation](../../curvature-coupling/fourth-order/affine/RANK4.md) applies since $35+5\cdot9=80>0$. The test is therefore exactly a supported class along the remaining rank-two locus. It includes the smooth transverse determinant divisor and all gluing terms. Vanishing just on the invertible chart would be insufficient. This is a reduction of the test, with no assumption that this group vanishes.

## Coupling and full density

For the component of a primitive at order $k$ restore $g$ with exponent $\lfloor k/3\rfloor+(w-1)/2$. To check this for a contact with $b=5l+2$ vertices and $c=6l+1$ edges, write $i$ for the order at a vertex, zero on either classical cubic. Each closed edge takes one vector and one potential. Thus $\sum i=k-3l/2$ and $\sum w_i=w+c$. Reducing all powers of $\lambda^3$ contributes $\lfloor\sum(i\bmod3)/3\rfloor$ extra powers of $g$. The total is
$$
 \left\lfloor\frac{k-3l/2}{3}\right\rfloor+\frac{w+c-b}{2}
 =\left\lfloor\frac k3\right\rfloor+\frac{w-1}{2}.
$$
The same count with $l=0$ covers the bracket. The derivative count on potentials before extraction is $5n+h-w$, with $h=2k+3-w$ on the primitive. At order five it runs from $36$ to $42$ and at order six from $43$ to $50$, increasing by one at each successive odd count.

Use $\rho=1-\nu$, $X=\mu/\rho$, $F=\partial\gamma$ and the [scalar-free lift](../../curvature-coupling/third-order/comparison.md#restoring-the-density-without-a-scalar-potential). In detail,
$$
 Q_g\rho=-D_a(\rho X^a),\qquad
 Q_gX^a=-X^bD_bX^a+\frac{g}{2\rho}(F\wedge F)^{\sharp a},
 \qquad Q_gF=-\mathcal L_XF .
$$
The input modules of differentiated $X$, arbitrary density jets and closed $F$ are preserved modulo total derivatives. An undifferentiated $X$ in the tree differential occurs in the common transport and becomes a divergence upon integration. The higher tree brackets preserve positive jets on uncontracted letters, with $1/\rho$ allowed on the contracted vector derivative.

In a positive-loop contact the [two-letter vertex test](../../curvature-coupling/fourth-order/#strict-reduction-and-translations) excludes the scalar $\beta$. The divergence at its bilinear vertex transfers along the edge to an exact shift of the potential. This also kills internal divergences added in lifting the lower coefficients. All density flags are then external. A surviving potential at a classical three-potential vertex occurs via $F$ by its polarized second variation. At the classical transport vertex a surviving vector is the combination $X$. Setting it constant leaves a bilinear transport, and composition of the two adjacent heat kernels loses the independent time direction by the [positive-loop insertion calculation](../wall/heat.md#relative-tests-in-the-wall-operation). This argument is independent of the number of other insertions and holds also at four loops. Thus strict restriction sets $\nu=D_a X^a=0$ with all their derivatives and gives precisely the prior strict residual.

Lift successively in $k$, using all available odd counts at that power. Extend a strict primitive in these modules, then form $e=Q_g C^{(k)}-R_k$ on the full variables. Work modulo higher $n$ if the power is partial. The Bianchi identity gives $Q_g e=0$ in that quotient because the lower equations hold there. All operations preserve this truncation, even with external density flags. At the smallest field number of the error its differential sends $\nu$ to $D_a X^a$ and is zero on the other letters. For a polarized density slot this is multiplication by its momentum into the positive vector module, injective with transverse cokernel. The [translation resolution](../../curvature-coupling/third-order/comparison.md#restoring-the-density-without-a-scalar-potential) gives the same cohomology after tensoring and dividing out total derivatives in arity at least five. Our first possible errors have arity $12,14,16$. Hence the strict restriction kernel is acyclic for this linear differential. Subtract a kernel primitive at the least arity and iterate, since all other variations raise arity. The linear primitive trades one vector and one derivative for a density and keeps $w,n$ fixed. Transport adds one vector and one derivative, while form substitution removes one vector and adds two potentials and two derivatives. This preserves the counts above when densities are omitted from $h$ and differentiation on them is included.

The resulting local coefficients are formal in density, polynomial at $F=0$ and regular at $g=0$. For any fully solved power the [scale comparison](../scales.md) applies through that power, and through the following odd degree by reflection. Partial form counts alone do not give that conclusion.

Run `python3 replay.py` here for the unrooted coefficients, the odd-power exclusion, both filtrations and the coupling and derivative checks.

## Further results

The [unrooted four-loop formula](four/) includes an exact nonplanar test at all odd form counts. The [common quotient](quotient.md) keeps precisely the simultaneous local range above and gives a finite-scale quantum action on that ring. The [companion breakdown](score.md) records the distinction between these results and a solution on the original ring. Run `bash check.sh` for the complete set of new checks.
