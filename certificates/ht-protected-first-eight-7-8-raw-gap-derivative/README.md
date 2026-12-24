# Even-return single-return family: increasing 7–8 raw-source gap

For the protected shared-parameter family specified below, this exact finite certificate proves
$$
\frac{d}{ds}\bigl(U_7(s)-U_8(s)\bigr)>\frac{1}{19000s^2},\qquad 128\le s\le240.
$$
This is a statement about the difference of the **raw crossing sources**, not the difference of gauge coordinates, an integrated amplitude, the sign of either individual source derivative, or any other adjacent gap. Physical graph counts are positive integers; a real $s$ labels the analytic branch of the explicit moment polynomial, not a graph with a noninteger count. A separate prior, nonpackaged derivative bound on $s\ge240$ can be joined to this finite result. It is not provided or replayed here, and the older crossing-order theorem is not a substitute for a differential bound.

## Protected inputs and normalization

The [public scalar source certificate](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/8dacc18b6e4cbec79656008f7b13aa2cd4356022/certificates/ht-even-return-shared-exterior-threshold-drift/README.md) specifies the single-return family, the one common perturbed exterior/source across all counts, and the unchanged numerical source convention. The normalized degree-seven triangular polynomial uses the published $10^{28}r^{-7}Q(r,rz,0)$ convention. The 36 primitive variables and their affine coefficient maps are supplied by the aligned input. Use all aligned intervals except that $O5$ uses its tighter archived interval from the exterior input. The other 35 intervals are the aligned subintervals of the archived bounds. Each of the 36 triangular monomial coefficients independently receives an additive error in $[-10^{-9},10^{-9}]$, but each actual coefficient and primitive tuple is shared across all counts, high and early alike. The proof is uniform in this exact protected algebraic box. The earlier physical transfer gives a sufficient raw coordinate radius $10^{-1089}$ for the eleven nongauge held widths and nine zero-sum old-vertex charge coordinates in the archived family; this certificate neither enlarges that radius nor claims all abstract coefficient tuples are physically realizable.

For reciprocal count $v$, write $C_k(v)=\sum_{j=0}^{7-k}(c_{kj}+e_{kj})v^j$, where the affine $c_{kj}$ and independent signed $e_{kj}$ follow the preceding convention. For inverse gauge $y=1/g$, the heated height equation is
$$
 H(v,h,y)=\sum_{k=0}^7 C_k(v)
   \sum_{\substack{0\le b\le k\\b\text{ even}}}
      \binom{k}{b}h^{k-b}y^b\mu_b(v)=0.
$$
The moments are $\mu_0=1$, $\mu_2=v/6$, $\mu_4=v^2/12-v^3/60$, and $\mu_6=5v^3/72-v^4/24+v^5/126$. At the verified physical descending upper root $h(v,y)$, the original unshifted raw source is $\Xi(v,y)=(h(v,y)-y)/v$. At fixed high $t=1/s$, vary early reciprocal count $u\in[1/8,1/7]$ on the verified branch solving $\Xi(t,y)=\Xi(u,y)$. Denote their common value by $U(t,u)$, so $U_r(s)=U(1/s,1/r)$ for $r=7,8$. All derivatives hold the actual common primitive and coefficient-error tuple fixed.

## Proof outline

The checker encloses the labeled high and early upper height roots and verifies opposite crossing signs at the two gauge faces. It also verifies negativity of the early upper-tail height derivatives and membership in the high tilted chart. Its scalar mean-value contractor uses the exact identity $Q_y=-uD$ for $Q=u(h(t,y)-y)-t(h(u,y)-y)$, where $D=(1-\partial_y h(t,y))-t(1-\partial_y h(u,y))/u$. The two height remainders remain independent interval directions; only genuine shared variables are correlated. The mixed derivative identity $N=D^3\partial_t\partial_u U$ is evaluated on the true-root enclosure. Subtracting fixed rational linear combinations of the two height equations and the crossing equation is valid because all three residuals vanish on that locus. The proof requires $0<D<1$ and gives
$$
 N\le-\frac{14871437192588744451273588}{2^{92}}<-\frac{56}{19000}.
$$
Hence $\partial_t\partial_uU<-56/19000$. Integrating over the interval of length $1/56$ and using $dt/ds=-1/s^2$ gives the derivative inequality. Same physical labels and strict implicit signs glue the root charts. No floating-point sign is used: floating-point computations propose rational affine predictors only, and all accepted predicates use outward dyadic BigInt arithmetic.

## Exact cover and replay scope

The cover is a 4 × 4 partition of the full A6/A7 intervals into closed quarters; the remaining primitives are unrestricted. Every rectangle has eight closed high‑t slabs and eight closed early‑u bands. A nonpassing coarse enclosure triggers all four exact closed A5 quarters, with no sign inferred from the coarse nonpass. There are 1,024 base cells, 453 accepted coarse cells, 571 four-way refinements, 2,737 accepted active cells, 3,308 objective evaluations including coarse nonpasses, and 3,584 exact recentered early‑u seam checks. The lower bound for $D$, upper bound for $D$, and lower bound for the auxiliary positive $R$ have respective directed numerators 4662964630982025653880192209, 4822204993036083068778897327, 2842133733862453310156087376 over 2⁹². The worst rectangle is zero-indexed (1,3), slab 7.

The full sixteen-rectangle atlas was checked in the author run. An independent cold check reran the controlling slab (1,3), slab 7, and matched its exact bound: 28 objective evaluations, 23 accepted active cells, 28 exact recentered seams, split mask `11111000`. This was not an independent replay of all sixteen rectangles.

Use Node.js 18 or newer, with no dependencies beyond its standard library. Run:

```sh
node checker.cjs OLD.json ALIGNED.json
node checker.cjs OLD.json ALIGNED.json 1 3 all
```

The first command replays the controlling slab. The second replays all eight slabs of the controlling rectangle. Select any rectangle with zero-based arguments `i j all`. The checker asserts the exact expected counts and determinant maximum for the given rectangle. The finite cover is independently reproducible by invoking all sixteen pairs; any interval nonpass, digest difference, or resource cap is not a successful replay.

### Rectangle-level receipt

| A6/A7 quarters | Objectives | Coarse accepted | Refined base cells | Active cells | Exact seams | Largest accepted N numerator over 2⁹² |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| (0,0) | 204 | 29 | 35 | 169 | 224 | -36908904195048869938244563 |
| (0,1) | 200 | 30 | 34 | 166 | 224 | -83183830890719127297313581 |
| (0,2) | 196 | 31 | 33 | 163 | 224 | -128455515738632921186329064 |
| (0,3) | 196 | 31 | 33 | 163 | 224 | -216713439823289823980660934 |
| (1,0) | 208 | 28 | 36 | 172 | 224 | -230736970445309900809568700 |
| (1,1) | 208 | 28 | 36 | 172 | 224 | -315637784077469968645489204 |
| (1,2) | 204 | 29 | 35 | 169 | 224 | -51032841086806756347018592 |
| (1,3) | 196 | 31 | 33 | 163 | 224 | -14871437192588744451273588 |
| (2,0) | 212 | 27 | 37 | 175 | 224 | -72012442394225936580697081 |
| (2,1) | 208 | 28 | 36 | 172 | 224 | -117085571597690450758349371 |
| (2,2) | 208 | 28 | 36 | 172 | 224 | -198267185996878153537776154 |
| (2,3) | 208 | 28 | 36 | 172 | 224 | -270838191892592647968712934 |
| (3,0) | 220 | 25 | 39 | 181 | 224 | -304099533765922102122196789 |
| (3,1) | 220 | 25 | 39 | 181 | 224 | -408317990511108124116750751 |
| (3,2) | 212 | 27 | 37 | 175 | 224 | -18454488176982232084883980 |
| (3,3) | 208 | 28 | 36 | 172 | 224 | -64576698723210455555962664 |

## Immutable input provenance

Copy the following public GitHub blob bytes unchanged, **including their final LF**, to the indicated names. They are the complete input data, and contain only the published mathematical certificate material.

| Local name | Immutable public source | SHA-256 |
| --- | --- | --- |
| `OLD.json` | [Exterior scalar input](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/8dacc18b6e4cbec79656008f7b13aa2cd4356022/certificates/ht-even-return-shared-exterior-threshold-drift/axis_exterior_portable.json), Git blob `b82c3d4b7b70dcbfc5640c86f50ec54e6acca73d`, 8346 bytes | `9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04` |
| `ALIGNED.json` | [Aligned affine input](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/8dacc18b6e4cbec79656008f7b13aa2cd4356022/certificates/ht-first-eight-s128/high-entry/affine_inputs.json), Git blob `59c19c718af3fa3465609ab1a33187229ffe72a5`, 6775 bytes | `02822b98d1db0d10f38b2fb90013332943bc82a1099b000534e529a751d43bef` |

The physical normalization and perturbation transfer are prerequisites from the exterior scalar source certificate; the replay does not repeat the physical integrations.
