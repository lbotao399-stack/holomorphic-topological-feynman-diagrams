# Proposed portable packet: sharp shifted upper curvature at count two

For the fixed physical even-return count r=2 (t=1/2) and exactly the common exterior/error box in the pinned JSON, the strictly positive upper branch satisfies C=g^3 xi_gg/(2r)<-1 at every finite above-onset gauge g. The simple first onset has a strict one-sided normalized limit below -1, and the sharp infinite-gauge limit is C→-1 from below. The clipped zero continuation is not included. No other new count or input box is asserted.

## Method and joins

Use y=1/g, p=y/h, w=1/h+2/15, and U=F/h^7. Existing exact high-gauge physical-root proofs cover 0<y≤4; the shifted tests prove the stronger inequality on that root. On 0<y≤1 the first checker proves K>6/125 and J=K_u/t>−11/250, hence 3K+2ty²J>1/10. The next y cells [1,3/2], [3/2,2] match the same F root by strictly signed shared tube overlap; the remaining six y cells complete y=2 to 4 by reusing the archived boxes or nesting within the original bisection brackets. The p=3/8 anchor verifies y<4 by a strict U sign on the same root, and the archived axis bounds identify the physical unique-positive phase. The first compact chart p=[3/8,1/2] and second p=[1/2,11/16] use identical broad height tube [17/2,43/4]. At p=11/16 the next broad tube [31/4,19/2] overlaps it positively. At p=13/16 that tube is contained in the last [15/2,19/2]. On each closed seam U is literally the same polynomial in w with identical t,p and shared exterior/error variables, and strictly positive U_w on the adjoining overlapping broad tubes gives strict monotonicity on their union, hence identical roots. Each narrowed tube is strictly signed and nested in the corresponding broad tube, so does not change that root. Each retained cell checks F_h<0 and the strict shifted ratio. The algebraic numerator is S=3ld²+2tp²(md²−2bld+c l²); C+1=tp S/(-d)³ with tp and -d positive. Exact sign comparisons use rationals, not decimal display.

For the compact charts U_w=-h^(-5)(F_h+pF_y)>0 at the root; dy/dp=hF_h/(F_h+pF_y)>0. With p<1 the source is positive, so this continued branch cannot meet its first positive-source entry before p=1. The last strict guard rechecks onset y in (15901/2048,66319/8192) at p=1; F_h+F_y<0 there selects the same downward entry by the physical phase theorem. This joins all finite upper-branch gauges and includes the closed one-sided normalized onset limit. At infinity the archived sharpness expansion gives C=-1-3K_0/(rg)+O(g^-3) with K_0>0 (at fixed exterior); it establishes the supremum, not an extra point of finite equality.

## Portability and replay

Run Python 3.8+ standard library only with assertions enabled, e.g. python3 -E -B; -E ignores ambient Python flags and -B blocks bytecode. One positional JSON for the first three standalone checks; indexed others take JSON, j and stage. Stop immediately on any nonzero exit or absent required marker. Use fresh logs and resource caps 30s + 1s grace / 768 MiB per shifted phase; standalone older same-root checks may use the already approved 120s, 768 MiB caps. No external worker data or downloads; all scripts and JSON must be siblings. The runner (not yet executed cold) can schedule:

1. upper_branch_gauge_curvature_early.py JSON and early_upper_interior_gauge_curvature.py JSON (archived same-root; no cell argument).
2. r2_shifted_first_archived_gauge_slab_candidate.py JSON only. Exact marker: PASS exact r=2 y in (0,1]: 3K+2ty^2 J > 1/10 (or rely on zero exit and pinned assertion if printing another exact equivalent fraction).
3. r2_shifted_second_archived_gauge_slab_candidate.py JSON j=0..1 guards then shifted. Guard marker 'next archived r2 slab tube and diagonal guards passed j'; shifted requires zero exit after exact upper<0 assertion.
4. r2_shifted_remaining_archived_high_gauge_candidate.py JSON j=0..5 guards then shifted. Guard marker 'archived same-root high-gauge guards passed j'; shifted requires zero exit after exact upper<0 assertion.
5. r2_shifted_compact_y4_overlap_tightened_candidate.py JSON j=0..3 guards then cubic.
6. r2_shifted_compact_middle_tightened_candidate.py JSON j=0..5 guards then cubic.
7. r2_shifted_compact_inner_bridge_20261222.py JSON j=0..3 guards then cubic.
8. r2_shifted_final_onset_20261222.py JSON j=0..5 guards then cubic.

For steps 5–8 require exact line 'exact combined endpoints, U_x, G guards passed j' and independently exact line 'strict sign of C+1: negative'. A strict positive can exit zero but cannot satisfy the theorem; a straddle fails cubic. Last index of step 8 includes the p=1 bracket guard. Totals: two archived checks, one standalone shifted bound, and 28 guarded shifted-sign cells (8 high-gauge + 20 compact). Imported helper modules: finite_gauge_portable.py and second_entry_onset_portable.py each import axis_exterior_portable.py; core Python stdlib is fractions, math, pathlib, json, hashlib, sys, functools, collections.

## Exact SHA-256 manifest for inputs
```
9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04  axis_exterior_portable.json
772e5ddac291fa12ce92b2ff0a06d02a24802bd9a79851e18b44ef6a72e35acb  axis_exterior_portable.py
b88a2ea9b5038a954518803e3ac0a2fc1c4f83679e0c24912e94ad3c1ce765dd  finite_gauge_portable.py
47c3dc9684851a9b4e8706f04493ab5bb41880f346f78d85db58f3732cd03d10  second_entry_onset_portable.py
153b02e6e2ea85724101e95665bb477309b316232959adad640028b450888c0e  upper_branch_gauge_curvature_early.py
b167d6c7cb6b315a1369718e29ca8890762a52f2a7d85afae5845785ffbc9a4e  early_upper_interior_gauge_curvature.py
178b8f0e6e76d5e0ecfde3884b2f86e2b1c5da4ffe25a71198e6ee406a57e5d2  r2_shifted_first_archived_gauge_slab_candidate.py
9097af22ee6bc820b0cbe6182d931a2ed6d80bcef811b60b47b7cdc5ff220a8e  r2_shifted_second_archived_gauge_slab_candidate.py
25294fe29614ae3ff1a1d876530e1fecb73aaa57bab36d565aa38c7fcc143fb8  r2_shifted_remaining_archived_high_gauge_candidate.py
dd9cd7c6de9fefb152504749fe173f4d42df432a4e75eb4d23fa901a417665e2  r2_shifted_compact_y4_overlap_tightened_candidate.py
4b3009cb92f7c6bdb3e5e27dbc19a39937e841e2da521aa097bcd34509b9834c  r2_shifted_compact_middle_tightened_candidate.py
249936ffcc4d1a9f0fa88550ed6ab61e389363b3a424df073f9c211ead8a6fb3  r2_shifted_compact_inner_bridge_20261222.py
db88b73571df50f5d5375e7124f9750574dc7bd2c0f33b0c442582dcaab67a28  r2_shifted_final_onset_20261222.py
```

The archived physical phase and large-gauge relations are the same as in R2_FIXED_DIMENSIONLESS_CURVATURE.md and LARGE_GAUGE_CURVATURE_SHARPNESS.md. Worker did static manifest preparation only; no cold replay or publication.

