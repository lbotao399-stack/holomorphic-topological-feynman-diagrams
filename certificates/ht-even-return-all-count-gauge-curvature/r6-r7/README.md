# Strict normalized physical upper-source curvature at counts six and seven

At each fixed physical r=6,7 and for the same pinned shared exterior/input/error box, every finite gauge on the positive physical upper branch satisfies C=g^3 xi_gg/(2r)<-1. The one-sided first-entry limit is also strictly below -1; the infinite-gauge limit is -1. These are not assertions about zero-clipped curves, intermediate noninteger counts, or r>=8.

The method is the [same-root shifted test](../r4-r5/README.md), now with the exact respective t=1/6,1/7 and updated broad overlapping width tubes. The independent included onset guard checks both diagonal bracket signs at y=41329/8192 and y=45049/8192, with corresponding reciprocal w endpoints at fixed t. This ties the last physical tube to the same first-entry root. At each common p seam the exact same U is strictly increasing in w throughout the union of the two overlapping tubes. It therefore has only one common root there. At p=0 the shifted auxiliary sign is strict but the finite-gauge statement is not asserted at infinite g.

Each of the 56 closed p^2 cells per count recomputes the actual U endpoint signs, U_w and geometric positivity, narrows an outward root tube, and checks the quadratic Bernstein enclosure of the true signed cubic on all retained boxes. It does not inherit a p sign from a different count or assume an enclosure survives a wider box. 

Run `python3 -B check.py axis_exterior_portable.json 6 guards` and `python3 -B check.py axis_exterior_portable.json 6 cubic`, then repeat at count 7. The complete four cold guards/cubic outputs exactly match the pinned receipts byte for byte.
