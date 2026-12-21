# Moderate-to-high crossing barrier

For every pair of integers 40≤r≤399 and s≥max(400,4r), the fixed-exterior physical upper positive-source branches cross exactly once and transversely on their common domain in g∈(.2,.5). This does not cover 40≤r≤399 with s below that cutoff. It uses one moderate interval and one high certified bound, not a search over pairs.

Write t=1/r, y=1/g, w=xi/r, h=w+y, and z=z_H for the limiting upper pure zero. The earlier all-count phase identifies the unique upper positive branch in y∈[2,5]. The existing count-400 chart gives the high slope partial_y xi_s<−.97s and high root at y=2 satisfying xi_s(2)>s(3.63151−2/25−2). The earlier all-r fixed-critical size theorem gives xi_r(z)>A>10.5400.

The new moderate exact Bernstein controls on unsplit t∈[1/399,1/40] give P_r(.005)>0 and G_r(4,2)=H(1/r,6,2)<0. The former puts the lower pure sign change below .005, so the reflected score proof yields −2r<partial_y xi_r<0 whenever the positive upper branch has w>.005. At y=z it does; it cannot hit .005 as y decreases to 2 by the slope sign, or as y increases to z+4/r because the total possible raw drop is <8, while 10.5400−8>399·.005. Thus the moderate branch stays positive and the slope bound holds throughout [2,z+4/r]. The upper raw source at y=2 is <4r.

The new high axis barrier is y_H(s)<z+16/s. To prove it, substitute the exact root identity for A7 and clear with z^7 in H(t,z+16t,z+16t), whose constant in t vanishes identically. After dividing by t, exact Bernstein on t∈[0,1/400] and 32 rational z cells proves strict negativity, with exact upper control below −269544527 in this normalization. The high branch has no second high-axis entry in this gauge range by the existing physical phase. As s≥4r, the high entry lies strictly inside the moderate positive interval [2,z+4/r].

At y=2, the high source exceeds 1.55151s≥6.20604r>4r and therefore exceeds the moderate source. At the high entry, the high root is on the axis and the moderate root is strictly positive. The difference xi_s−xi_r is strictly decreasing throughout their common positive gauge interval because −.97s+2r<0. This gives exactly one transverse crossing. The pure divider is substantive: lower test dividers .001, .002 and .003 are not positive on the whole moderate interval, so a smaller divider cannot be silently substituted in the continuation argument.

Replay: PYTHONDONTWRITEBYTECODE=1 python3 check.py | cmp witness.log -
Portable standard-library code uses the same pinned affine primitive JSON as the count-400 certificate. No raw grid, quadrature, or moment build.
