# Vanishing of the full rank-one restriction to the two cubic charts

Use the supported relative cohomology at principal weight twenty and ordinary degree fifteen as in the [rank-one image calculation](one-image.md). Let $X$ be the open where the three derivatives of $Q_3$ are independent. Put $U=\{\Delta\ne0\}$, $V=\{I_4\ne0\}$ and $S=U\cup V$. Then
$$
                         H^{15}(X)\longrightarrow H^{15}(S)
                         \quad\text{is zero}.
 \tag{1}
$$
In particular, the [overlap classes](one-overlap.md) on $S$ cannot occur as restrictions from $X$, even without any length or exterior projection.

## The higher exterior counts

In the [common partial reduction](one-image.md#keeping-the-translations-and-the-shears) let $s$ count exterior letters, including resolution degree, in degree $d$. Let $C_{\rm hi}$ be the subcomplex $s-d\ge-6$. This is a subcomplex because each differential raises $s$ by at least one, and it commutes with restriction. In the degrees computing $H^{15}$ its quotient is the minimal exterior projection. We will show
$$
                           H^{15}(C_{\rm hi}(S))=0 .
 \tag{2}
$$

We detail why the chart calculations can be used inside this subcomplex. Work first on the affine opens $U,V,U\cap V$. The coefficient bundles of splittings admit algebraic sections, equivariantly for the reductive frame group. With such sections the additional fibre de Rham pairs are ordinary coordinates and their differential. Their contraction lowers both exterior count and degree by one. Equivalently one may compute on the associated graded by $s-d$, where the leading differential is the one-ghost action, its two-ghost bracket and the resolution differential. Changes of vector frame are linear in exterior variables there, including the terms from differentiating the change of scalar coordinates. Thus using the split calculation gives the same comparison on each graded term and on the subcomplex. Fibre resolutions have bounded form degree at the finite orders in question. On these affine opens no further sheaf resolution degree is needed after taking sections. In a Čech comparison the resolution differential likewise raises both degrees by one.

The three shear directions moving the quadratic coefficients of $z$ in the cubic are independent on $X$. Pair their coordinates with their actual differentials, whose linear shear block is invertible. In the partial reduction they have exterior orders zero and one. The change and its inverse preserve the filtration by $s-d$, since the additional terms in each differential have exterior order at least one. The pair contraction preserves $s-d$ as above. The three translations along $y$ pair with supported quadratic potentials on the length-preserving step. In one pair the leading differential on inverse powers is differentiation times the translation letter, leaving exactly the translation letter on the simple pole. Its inverse on the image removes one exterior factor and one degree. Thus one still counts the three fixed exterior letters in $s$. Any additional ordinary pairs between potentials and vector letters in a linear calculation have the same change of the two degrees. These comparisons can also be made at each signed length before passing to the next length. The non-pure wedge pairs have already been removed in the common partial reduction.

For $s=d-6+4j$ with $j\ge0$, the [weight equations (2)](one-image.md#the-quotient-of-the-complex) give $C=6+5j$. No other count in this subcomplex is possible. The three translation letters cost $-3$, so the remaining cost budget is $9+5j$.

## Smooth cubics

On $U$ or $U\cap V$ use the signed-length filtration outside the cubic base and take the [linear calculation](one-cubic.md#linear-calculation-at-the-weighted-form). The remaining possible vector letters at the exceptional locus are the duals of $Y_p=R_*^p\partial_z$ for $p\ge0$, each available once, of costs $3p-1$. Away from that locus the list only shortens. The normal-column description in [equation (3)](one-cubic.md#degrees-of-the-exceptional-complex) uses these same letters. None of its scalar terms has negative cost after taking out the simple residues.

At $d=14$ at least $5+4j$ letters are required after the three translations, and at $d=15$ at least $6+4j$. Already the five cheapest cost
$$
                   -1+2+5+8+11=25>9 .
$$
Each further four cost more than the additional five. The linear page on these affine opens therefore vanishes in both degrees, and so does the cohomology of $C_{\rm hi}$ by the finite length filtration.

## The nonzero-quartic open

On $V$ use the [triangle completion and affine gluing](one-quartic.md). In the completion take signed length also in the cubic deviations from the triangle. The only possible count in degree fifteen in $C_{\rm hi}$ leaves six letters after the three translations. Indeed the [triangle weights](triangle.md#the-weights) after the additional vertical translation are $C=10$, $K'=10$ with five more letters. For nine more letters the minimum cost is twenty against fifteen, and larger counts also fail. The vertical translation is forced by the regular multiplier in [the pole equation](triangle.md#the-translation-and-the-preserving-pole-equation). Its inverse on the image lowers $s,d$ together. The preceding linear pair contractions therefore apply to the high subcomplex, and the next incoming calculation has five residual letters in degree fourteen, still in $C_{\rm hi}$. Its [rank is 1226 out of 1226](triangle.md#ranks). The homogeneous length argument there, followed by completeness, gives degree-fifteen vanishing in the completion of $C_{\rm hi}$.

For clarity, the [descent argument](one-quartic.md#degree-fourteen-primitives-with-bounded-loss) applies without any marked-slot correction in this subcomplex. In the affine model after the shear pairs, its terms are finite invariant modules over the same noetherian base, with the exterior count selecting homogeneous summands. The signed-length graded terms are torsion-free for $t=\Delta/I_4^3$ and the preserving differential is linear over base invariants. At every length its degree-fifteen cohomology after inverting $t$ is zero by the smooth calculation. Hence choose localized degree-fourteen primitives of finitely many module generators of the degree-fifteen preserving cycles. The denominators are uniformly bounded. For a full cycle in $t^n C_{\rm hi}^{15}$ subtract the differential of the corresponding lift at the first length. The product rule lowers the $t$ order by at most one further unit. Iterating over the finite lengths gives a primitive in $t^{n-b}C_{\rm hi}^{14}$ in the localization for a fixed $b$ independent of $n$.

The completion topology and the termwise [gluing sequence (5)](one-quartic.md#gluing) are unchanged for these modules. A localized formal degree-fourteen cocycle can thus be approximated by a localized algebraic cochain to order $N>b+1$ and corrected to a cocycle by subtracting a regular degree-fourteen primitive of its differential. The remaining difference is a regular formal cocycle. This gives the required surjectivity in degree fourteen and proves $H^{15}(C_{\rm hi}(V))=0$.

## Restriction

Mayer–Vietoris gives (2) from degree-fifteen vanishing on the two charts and degree-fourteen vanishing on their intersection. Consequently $H^{15}(S)$ injects into the cohomology of its minimal exterior quotient. The [all-length calculation](one-many.md) gives zero on the composite from $H^{15}(X)$ to this quotient, proving (1).

Inside the first-jet rank-one support, restriction to $S$ factors through $X$. By the exact sequence for supports, any degree-fifteen class on that rank-one stratum therefore comes from additional support on $\Delta=I_4=0$ on the cubic incidence. This is a statement about the stratum. It neither eliminates this remaining support nor identifies a class of the full problem with a specified lift to the stratum.
