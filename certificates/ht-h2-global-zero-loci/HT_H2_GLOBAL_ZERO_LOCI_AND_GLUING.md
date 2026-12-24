# Real zero loci and the branch obstruction on the imaginary H2 ray

Let A,E>0, t=E/(A+E), h=1-t, a=iA and b=-i(A+E)/(1+iA). On the real split cube write
```
U = abxy + axz + byz,
V = U(1-x,1-y,1-z).
```
With c=A(A+E)/(1+A²)>0, Re U=c y(x-z). On x=z=q, U=i q[Aq-(A+E)y]. At y=0, U=axz. Hence the entire U-zero locus consists of the three coordinate edges issuing from (0,0,0) and the segment (q,hq,q), 0<=q<=1. The entire V-zero locus is the simultaneous complement of these edges and the segment (q,t+hq,q). Their only intersections are (0,t,0) and (1,h,1). In particular the two interior segments are disjoint.

The interior of each segment is a simple real codimension-two zero of its star. For U, Re U controls x-z because y>0 and then the imaginary derivative with respect to y is nonzero at q>0. On the three open U coordinate edges the linear normal forms, apart from nonzero factors given by the edge coordinate, are ab x+b z, ab y+a z, and a x+b y. In each case the two complex coefficients are real-linearly independent for A,E>0. Reflection gives the corresponding V statements. The two joint intersections require both stars at once; the local radial and angular calculation treats those separately.

## Branch obstruction and sufficient gluing hypothesis

On the complement, continuation of the signed half-integer star powers has monodromy
```
(-1)^(wind U + wind V).
```
A small transverse meridian about a point of the interior U segment has wind U equal to plus or minus one and wind V zero. There is therefore no single-valued scalar transported determination of the two star factors on the full complement. One must specify a compatible slit system, or work in the branch local system (or double cover) and specify the pairing. A branch reset that changes the kernel off the zero locus cannot be reconciled by counterterms supported on the zeros.

A sufficient condition for gluing local finite parts is a common tagged branch and a common regulator germ on every overlap, with equality of the local regulated densities on a common domain of absolute convergence and meromorphic continuation to the evaluation point. There their continuations agree by uniqueness, and partition-of-unity assembly is independent of the partition. Equality only off the divisor after taking finite parts does not suffice; supported discrepancies must be checked separately. The global symmetric regulator |UV|^lambda is not the same as the local |V|^lambda at the V joint ray: it contributes the extra factor r^lambda |U/r|^lambda in that chart and changes the diagonal radial pole direction. The reflected chart has the exchanged issue. This result therefore does not supply a globally normalized scalar amplitude.

## What is required at (0,0,0)

At the vertex U is exactly homogeneous of degree two and V has nonzero value -iE. With X=r omega in the inward spherical octant, U=r² U(omega), and the U angular zero directions are exactly the three coordinate axes and the normalized interior ray proportional to (1,h,1). The three axis directions are angular corners with quadrant charts, not full normal disks; the fourth has a full simple normal chart. Their angular normal derivatives are invertible, by the open-locus calculation above, and there is no angular movement of these zeros with r. Complement reflection gives the other vertex.

For ordinary absolute integration one sufficient certificate would be a joint bound for the actual numerator: radial order m>8 and angular order k>7/2 at each of these four directions after factoring out r^m. The corresponding measures are r^(m-9) dr and distance^(k-11/2) d²normal. These are sufficient conditions, not claims about the actual vertex numerator. Without such angular vanishing one needs normal continuations with transported slit and quadrant boundary control, including compatibility where those charts meet the cube faces. If the radial numerator order is insufficient, its radial Taylor coefficients and possible mixed regulator terms must be computed before taking a finite part; |U|^lambda contributes r^(2lambda) here. A claimed analytic cancellation must be shown for the actual projected signed coefficient, not just for unsigned majorants. At the other boundary endpoints one must also verify the one-sided normal charts and compatibility. None of this follows from the joint-edge chart alone.
