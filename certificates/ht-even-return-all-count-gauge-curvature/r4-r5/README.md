# Complete normalized upper-branch gauge curvature at fixed counts four and five

On the same pinned shared primitive input and independent error box, at each fixed physical count r=4 or r=5, the upper-source physical branch satisfies

    C = g^3 xi_gg/(2r) < -1

at every finite upper-branch g above its simple first entry. It is also strict as a one-sided physical limit at entry. At infinite gauge C tends to -1, so the strict finite-gauge bound is sharp. This does not cover r=6 through 31 and does not assert concavity of a zero-clipped branch or positivity of a noninteger graph.

Use t=1/r, y=1/g, p=y/h, w=1/h+t/4+1/120, and the same physical upper-root equation U=F/h^7. The seven closed p tubes cover [0,1], with strict overlap in w at each endpoint. Each broad tube has opposite endpoint signs and U_w>0. At a common p face the monotonic sign holds on the union of the two overlapping tubes for the exact same shared coefficients; the roots therefore agree. The initial tube contains the same high-gauge upper entry (p=0), and the closed endpoint p=1 is the simple finite first onset. The r=4 end check explicitly revalidates the earlier onset bracket on that same U. Narrowing uses only outward strict endpoint tests inside the broad range. These are fixed t checks, not an interpolation in count. The [count-three packet](../r3/README.md) proves the analogous physical reconstruction and shifted relation.

In each tube the program treats s=p^2 as the rational box coordinate after asserting every input p exponent is even. It forms exact root-conditioned affine bounds on the same signed cubic, without a borrowed slope inequality at small or large p. With the common negative denominator d, quotient q=l/d is enclosed outward on each retained root box, and the shifted test is the quadratic 3l+2ts(m−2bq+cq^2). Its three Bernstein controls are computed in the same affine variables and all have strict negative upper endpoint. This is a sufficient bound for the shifted cubic sign even when dependencies in q are dropped outward. The physical normalization is C+1=tp S/(-d)^3, so the auxiliary sign is strict at p=0 but the physical limit there is C=-1.

Run both stages per count with Python 3, e.g.

    python3 -B check.py axis_exterior_portable.json 4 guards
    python3 -B check.py axis_exterior_portable.json 4 cubic

and replace 4 by 5 for the other fixed count. The two stages at each count were independently cold replayed and matched the complete receipts byte for byte. All 56 closed s tiles at each fixed count check the root guards and shifted signs; no physical statement is drawn from intermediate t values.
