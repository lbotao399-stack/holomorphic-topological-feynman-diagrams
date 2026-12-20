# Explicit direction-rigidity determinant for the common marked numerator

This identifies the pointwise geometric numerator before Wick integration. It is an algebraic determinant identity, not an integrated nonvanishing result, nor a claim of novelty or historical priority.

## Coordinates, exact dimension, and sign

Let \(D=H+T\), \(r=|V|-1\), and assume \((D-1)|E|=Dr-1\). Root a vertex, fix the order of all remaining vertices and the \(D\) anti axes at each, and let \(\Omega=\bigwedge_{i,a}d\xi_{i,a}\) in that order. Write \(p_i\) for the signed coordinate vector of the Euler field, with sign chosen so the exact **numerator** of an oriented ordinary edge is
\[
F_e=\iota_{p_e}\Omega_e,\qquad
p_e=p_i-p_j,\quad
\Omega_e=\bigwedge_{a=1}^{D}d\xi_{e,a},\quad
d\xi_{e,a}=d\xi_{i,a}-d\xi_{j,a}.
\]
For the \(H=T=1\) convention \(F_e=u_e\,d\bar z_e-2\bar z_e\,du_e\), take axes \((d\bar z,du)\) and \(p_i=(-2\bar z_i,-u_i)\). The unsigned geometric Euler has the opposite vector; it represents the same annihilator but changes the sign of the quotient coefficient, so specify the convention. All radial factors and constant normalization are outside these numerator forms.

Choose any pivot axis \(a_e\) with \(p_{e,a_e}\ne0\), with zero-based axis indices. For each \(j\ne a_e\) in increasing order define the row
\[
 R_{e,j}(v) = v_{e,j}-\frac{p_{e,j}}{p_{e,a_e}} v_{e,a_e}.
\]
Its row coefficients on vertices are the rooted incidence row of that edge placed in the indicated columns. A block is exactly the parallel-redrawing condition \(v_i-v_j\parallel p_i-p_j\). Stack the \(D-1\) rows of each edge block in the original oriented edge order, getting a \((Dr-1)\times Dr\) matrix \(R\). Put \(C=\prod_e(-1)^{a_e}p_{e,a_e}\). Direct expansion gives
\[
 \iota_{p_e}\Omega_e=(-1)^{a_e}p_{e,a_e}
   \bigwedge_{j\ne a_e}\left(d\xi_{e,j}-\frac{p_{e,j}}{p_{e,a_e}}d\xi_{e,a_e}\right).
\]
The row gauge has already removed translation by rooting. Let \(p=(p_i)_{i\ne\mathrm{root}}\) and take any linear row \(\ell\) with \(\ell(p)\ne0\) (removing the remaining scale direction). Insert the gauge row **first**. The exact common numerator is
\[
 B=C\,\frac{\det\!\begin{pmatrix}\ell\\R\end{pmatrix}}{\ell(p)}.
\]
To see the sign, put \(\beta=\bigwedge_e F_e\). Each row annihilates the common \(p\), so \(\beta=B\,\iota_p\Omega\) and \(\ell\wedge\beta=B\ell(p)\Omega\). For a coordinate gauge this is the signed maximal minor \(B=(-1)^\mu C\det R_{\widehat\mu}/p_\mu\). The quotient extends polynomially: the cofactor vector is pointwise collinear to the vector of independent linear coordinate functions \(p_\mu\), which have no common factor. In particular the identity does not require generic integrated nonvanishing and is true also at degenerate frameworks by polynomial continuation.

Let \(\det R^{[e]}\) mean replace the chosen reduced block by the full \(D\) edge incidence rows in axis order, and multiply every **other** block by its wedge coefficient \(C_f\) (one factor per block, not per row). Then its marked coefficient is related to \(B\) by the sign \((-1)^{(D-1)\mathrm{index}(e)}\). Compare the full wedge in coordinates splitting off edge \(e\): the ordinary wedge coefficient missing one edge axis comes only from \(F_e\) providing the other \(D-1\) edge axes, and the remaining factors filling the quotient. Moving that ordinary block to the first slot has sign \((-1)^{(D-1)\mathrm{index}(e)}\); moving the full marker has sign \((-1)^{D(D-1)\mathrm{index}(e)}=1\). The two coordinate Jacobians are the same, proving the sign and the equality for every mark. If actual physical marker prefactors use additional heat signs, those multiply the common polynomial outside this identity.

## Precisely the 2D bar-row relation

For \(D=2\) write \(p_e=(x_e,y_e)\). The oriented contraction row is \((-y_e,x_e)\) on the edge displacement columns. The planar bar-and-joint rigidity row is \((x_e,y_e)\) on those columns. Acting on every vertex tangent by the fixed determinant-one column rotation \(J(v_x,v_y)=(v_y,-v_x)\) converts the latter to the former. In this map the uniform dilation tangent \(p\) becomes the infinitesimal rotational tangent \(Jp\); translations were removed before either test. The equality is over the rational function field in framework coordinates (characteristic zero), and hence over \(\mathbb C\) for \(p_i=(-2\bar z_i,-u_i)\). It does not assume that the physical \(p_i\) form a real Euclidean framework. In \(D>2\) use the parallel/direction rows above, not a bar-and-joint equivalence.

## Cold exact checks and weighted sample

The sibling Python replay (stdlib only) constructs every ordinary block, every gauge-coordinate maximal minor, and every legal marked determinant independently using exact rational elimination. Its output:
- Bare diamond, edges \(01,02,03,12,13\), root 3, signed \(p=((2,1),(6,4),(-2,5),(0,0))\): \(B=-56\), all five marks and six gauge coordinates agree; the planar bar column-rotation equality is checked row by row.
- A \(D=3\) four-cycle, root 3: \(B=-3\), all four marks and seven nonzero gauge-coordinate choices agree.
- Genuine five-core \(H\), root 6, signed \(p=((2,2),(6,-1),(-2,4),(4,1),(10,-3),(-6,6),(0,0))\): \(B=-120960\), all eleven marks and twelve nonzero gauges agree. Normal on 03 is \(-1/\sqrt2\) in the stated physical \(F\) convention, so the pointwise scalar-weighted numerator is \(60480\sqrt2\), with identical ordered marker value.

The separate common-pointwise-marker replay (SymPy for Gaussian inversion) is an independent weighted Wick check, not used above: at all-one conductances the two C probes give signed common \(W=(6974531,48370367)/36252565459\) for all eleven markers, also exactly equal at two nonuniform rational samples. The pivot/gauge identity itself has no Wick step.
