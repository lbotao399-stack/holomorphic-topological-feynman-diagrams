# Lifting the heat solution with all closed descendants

Use the jets of the [BCOV fields](https://arxiv.org/pdf/1505.06703#page=31) on flat $\mathbb C^5$ with the closed divergence kernel, the free differential $t\partial_\Omega$ and the [one-disk coupling](onedisk.md). The open field is the full odd matrix ghost, including its undifferentiated component. Here $t$ is the gravitational descendant parameter. Take the holomorphic integrated equation with the same full-wedge heat contacts as in the [primary calculation](recursion.md).

**Every** solution of that primary equation with the stated gradings and first disks lifts to these jets, with any compatible one-disk extension as above. In particular the [eight-gauge correction](README.md#local-primitives) is unchanged. The assertion concerns local interactions, allowing all higher closed and open–closed terms. It does not prescribe an entire classical action or identify a finite-scale effective theory with a chosen renormalization scheme.

## Grading and restriction

For the field of polyvector rank $5-r$ at level $\ell\ge0$ let $B_{r,\ell}$ denote its contraction with the given volume form. Its weight before derivatives is $r$ and its contribution to length is $r-1-2\ell$. The first disk has $6-r+2\ell$ open fields and $5-r$ derivatives. In the [left derivative convention](onedisk.md) the leading integrated differential is
$$
 \begin{aligned}
 (Q_0+\delta+Q_{\rm free})c&=-c^2,\\
 (Q_0+\delta+Q_{\rm free}) B_{r,0}
   &=\kappa_r\operatorname{tr}((dc)^r)\quad(1\le r\le5),\\
 (Q_0+\delta+Q_{\rm free}) B_{r,\ell}
   &=-d B_{r-1,\ell-1}\quad(1\le r\le5,\ \ell\ge1),\\
 (Q_0+\delta+Q_{\rm free})B_{0,\ell}&=0 .
 \end{aligned}
$$
The constants $\kappa_r$ are exactly the [first-disk variation coefficients](modules.md#the-primary-fields). The extra divergence on an unconstrained level-zero input of the disk gives zero against the kernel by $\partial_\Omega^2=0$. The formulas preserve weight, raise length by one, and square to zero by closedness of the open currents.

Restriction sets all positive levels to zero and imposes $dB_{r,0}=0$. This is a map of complexes. In every heat graph an internal closed line uses only level zero at both ends, with zero divergence on either end. Hence restriction commutes with the full graph equation. The free variation acts compatibly on the contacts by the product rule, since its only nonzero input variations involve positive levels, which cannot be contracted. The [order count and integrated identity](recursion.md#order-of-a-contact) persist. Complete in field arity. At fixed order and specified external levels there are only finitely many contributing terms, since every internal level is zero and the total number of edges is bounded.

## Cohomology before balancing

Allow undifferentiated open letters temporarily on **both** sides of restriction. For one trace, $Q_0$ gives the [positive currents](modules.md#the-single-trace-before-integration) and one weight-zero generator $\operatorname{tr}(c^{2j+1})$ at each odd length. The single-trace and linear closed terms form one complex. On the full side separate its closed terms by the integer $r-\ell$, preserved by the free variation.

* For $r-\ell=s>0$ the terms are the free modules in exterior degrees $5,4,\ldots,s$ of the five-variable Koszul resolution. The momentum acts on the **linear coefficient module**, so substituting an exterior derivative in the field is Koszul contraction on coefficients. This complex has just the last quotient, the $s$th syzygy. The disk map sends this quotient isomorphically to the length-$s$ positive open current module. This follows from the symbol $p_1\wedge\cdots\wedge p_s=P\wedge p_2\wedge\cdots\wedge p_s$ for total momentum $P$.
* For $r-\ell\le0$ this is the whole Koszul complex. Its only class is the constant top-polyvector coefficient $B_{0,\ell-r}$ of weight zero.

On the primary side, the positive current modules are paired directly with the constrained linear coefficients. The only remaining closed coefficient is $B_{0,0}$, of weight zero. Thus for either complex the cohomology before balancing is concentrated in weight zero. For products at fixed number $h+m$ of traces and closed fields, one may first order these factors and symmetrize last. In any positive weight distribution choose a factor of positive weight. Its complex is acyclic and splits over the coefficient field. Contracting that factor gives a contraction of the tensor product at the specified weights. This also works with the arity completion. At fixed factor weights and lengths the spaces are finite-dimensional. A homotopy changing one factor length by one reads just one component of the product over all length distributions. No infinite sum inside a coefficient occurs.

## Integrating and fixing the primary restriction

Resolve the quotient by total momentum using its Koszul complex in exterior degrees $0\le i\le5$. Give a Koszul letter weight one and subtract its exterior degree from the cochain length. Both differentials then have length change one and weight change zero, with the usual tensor sign. Taking the field differential first, cohomology can occur only at total weights $0,\ldots,5$.

For the reverse order of calculation every unconstrained momentum factor is free over its own ring. This includes an unrestricted open word before cyclic projection, even if no derivative acts on it. Any such factor makes the tensor free over total momentum, and cyclic projection preserves acyclicity in positive Koszul degrees. On the primary side only products made entirely of constrained closed fields require a further test. Let $R$ be the sum of their form degrees $r$. The successive Koszul shifts of [the module calculation](modules.md#freeness-of-the-quotient) identify their homology at $i>0$ with exterior degree $i+R$ of the residue field, of total weight $i+R\le5$. This includes the constant top polyvector with shift zero. The finite exterior complex commutes with the products over length distributions. Thus for weight **greater than five** the only row in this order of calculation is the ordinary integrated quotient. Both filtrations converge because the exterior degree is bounded. Consequently both integrated complexes are acyclic at these weights.

Restriction of the integrated complexes is surjective, by right exactness of coinvariants. Its kernel is therefore acyclic at weight greater than five. All arguments preserve $h+m$ and length. Taking the required determinant component is exact by finite-weight reductivity, componentwise in the completion.

At string order one use the [linear disk identity](onedisk.md) and the measured annulus. At each order $n\ge2$ lift the prescribed primary vertex arbitrarily to the full jet complex. The remaining contact has zero restriction. It is closed by the integrated identity, of weight $5n\ge10$. The kernel calculation gives a primitive with zero primary restriction. Subtract it and repeat. This is a relative lifting argument at each order, independent of any choice of contraction commuting with the total momentum on unconstrained descendants.

This calculation uses the cyclic cancellation of [Costello–Li, Section 6](https://arxiv.org/pdf/1505.06703#page=56). What is fixed in this lifting procedure is the solution **on restriction**, including the numerical gauge terms and their closed-field sewing. The actual unrestricted higher vertices are not asserted to be unique polynomials.
