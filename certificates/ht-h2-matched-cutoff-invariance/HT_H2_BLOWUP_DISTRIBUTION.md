# Local H2 extension on the real oriented blow-up

Blow up the joint edge in the three real transverse coordinates and work in a localized chart with boundary coordinate r>=0 and exact complex angular coordinate Z=V/r. Fix the transported slit and branch. Off the exceptional face and the angular zero, the lifted density is r^(-3) Z^(-11/2) B(r,Z) dr d²Z with B smooth. Here the word "lifted" describes the ordinary pullback and change of density away from both singular strata.

A distinguished extension for this branch and regulator is the constant Laurent coefficient at lambda=0 of

    r_+^(lambda-3) |Z|^lambda Z^(-11/2) B(r,Z) dr d²Z.

This is locally integrable for Re lambda>7/2. Separate radial and normal Taylor subtractions give its meromorphic continuation: the angular factor is regular at zero and the radial factor has at most a simple pole there. The construction uses the intrinsic regulator |V|^lambda=r^lambda |Z|^lambda, so positive changes of boundary defining function with the compensating normal-coordinate change leave the diagonal prescription unchanged for the same density and cutoff. Localize properly before using pushforward by blow-down.

## Supported ambiguities if the finite-part prescription is dropped

In the complex normal coordinate the fixed-branch homogeneous extension has degree -11/2. It is unique among homogeneous extensions: derivatives of the point mass in two real dimensions have integer homogeneous degrees -2-k and cannot supply a correction of degree -11/2. Without homogeneity, the normal scaling-degree bound 11/2 allows supported derivatives through order three.

Suppose two lifted extensions already agree away from the exceptional face, including on the angular stratum there, and both have radial scaling degree at most three. Their difference is supported on r=0 and is a sum of normal derivatives of its point mass through order two, with distributional angular coefficients. Those coefficients are not determined by the radial bound alone and can themselves be supported at the intersection Z=0 unless stronger angular restrictions are imposed. Under localized blow-down the radial terms yield Cartesian derivatives through order two along the transverse joint edge: the radial order-j derivative of a pulled-back smooth Cartesian test samples only its transverse degree-j jet. The specified diagonal Laurent prescription selects one extension rather than declaring the supported terms absent in every prescription.

This does not assert the distributional pullback of an independently extended distribution from the original split cube. Blow-down degenerates at the exceptional face, and such a pullback would require its own wavefront-set transversality check (the input wavefront set must avoid the normal set of the map); no such check is made here. The result also supplies no gluing across a fresh branch reset or identification with a physical contour.
